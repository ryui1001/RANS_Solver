// ============================================================================
// ① 役割 (Role):
//    Spalart-Allmaras (SA / SA-neg) 乱流モデルの GPU 渦粘性・生成破壊項・
//    内面/周期面/境界面対流拡散流束カーネルと起動ラッパを実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - detail::launch_sa_eddy_visc()
//    - detail::launch_sa_residual()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3, §5
// ============================================================================
#include "cuda_turb_common.cuh"

namespace rans::cuda::detail {
namespace {

__global__ void k_sa_eddy_visc(int nc, double cp_over_prt,
                               const double* __restrict__ prim,
                               const double* __restrict__ mu_mol,
                               const double* __restrict__ phi,
                               double* __restrict__ mu_t,
                               double* __restrict__ kappa_t) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double rho = d_max(prim[0 * nc + c], kTiny);
  const double nu = mu_mol[c] / rho;
  const double nh = phi[c];
  const double chi = nh / d_max(nu, kTiny);
  const double mt = rho * d_max(nh, 0.0) * sa_fv1(chi);
  mu_t[c] = mt;
  kappa_t[c] = cp_over_prt * mt;
}


__global__ void k_sa_sources(int nc, bool use_ft2, bool sa_neg,
                             const double* __restrict__ prim,
                             const double* __restrict__ mu_mol,
                             const double* __restrict__ grad_visc,
                             const double* __restrict__ wall_dist,
                             const double* __restrict__ phi,
                             const double* __restrict__ grad_phi,
                             double* __restrict__ src_out,
                             double* __restrict__ lam_out) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double rho = d_max(prim[0 * nc + c], kTiny);
  const double nu = mu_mol[c] / rho;
  const double d = d_max(wall_dist[c], kTiny);
  const double d2 = d * d;
  const double gu[3] = {grad_visc[0 * nc + c], grad_visc[1 * nc + c], grad_visc[2 * nc + c]};
  const double gv[3] = {grad_visc[3 * nc + c], grad_visc[4 * nc + c], grad_visc[5 * nc + c]};
  const double gw[3] = {grad_visc[6 * nc + c], grad_visc[7 * nc + c], grad_visc[8 * nc + c]};
  const double omega = vorticity_mag_3d(gu, gv, gw);

  const double nh = phi[c];
  const double gx = grad_phi[0 * nc + c];
  const double gy = grad_phi[1 * nc + c];
  const double gz = grad_phi[2 * nc + c];
  const double grad_sq = gx * gx + gy * gy + gz * gz;

  if (sa_neg && nh < 0.0) {
    const double cb1_eff = use_ft2 ? kSaCb1 * (1.0 - kSaCt3) : kSaCb1;
    src_out[c] = cb1_eff * omega * nh + (kSaCb2 / kSaSigma) * grad_sq;
    lam_out[c] = -kSaCw1 * nh / d2;
    return;
  }

  const double nh_pos = sa_neg ? nh : d_max(nh, 0.0);
  const double chi = nh_pos / d_max(nu, kTiny);
  const double fv1 = sa_fv1(chi);
  const double fv2 = 1.0 - chi / (1.0 + chi * fv1);
  const double ft2 = use_ft2 ? kSaCt3 * exp(-kSaCt4 * chi * chi) : 0.0;

  const double k2d2 = kSaKappa * kSaKappa * d2;
  const double s_hat_raw = omega + nh_pos * fv2 / k2d2;
  const double s_hat = use_ft2 ? s_hat_raw : d_max(s_hat_raw, 0.3 * omega);
  const double active = d_min(1.0, d_max(0.0, s_hat / kTiny));
  const double r = d_min(10.0, nh_pos / (d_max(s_hat, kTiny) * k2d2)) * active;
  const double r3 = r * r * r;
  const double g = r + kSaCw2 * (r3 * r3 - r);
  const double g3 = g * g * g;
  const double cw3_6 = 64.0;
  const double fw = g * pow((1.0 + cw3_6) / (g3 * g3 + cw3_6), 1.0 / 6.0);

  const double nh_over_d = nh_pos / d;
  src_out[c] = kSaCb1 * (1.0 - ft2) * s_hat * nh_pos +
               (kSaCb1 / (kSaKappa * kSaKappa)) * ft2 * nh_over_d * nh_over_d +
               (kSaCb2 / kSaSigma) * grad_sq;
  lam_out[c] = kSaCw1 * fw * nh_pos / d2;
}

// SST cell sources & diffusivities

__global__ void k_sa_interior_faces(int n_int, int nc, bool sa_neg,
                                    const int* __restrict__ f_owner,
                                    const int* __restrict__ f_nb,
                                    const double* __restrict__ f_nx,
                                    const double* __restrict__ f_ny,
                                    const double* __restrict__ f_nz,
                                    const double* __restrict__ f_area,
                                    const double* __restrict__ f_fx,
                                    const double* __restrict__ f_fy,
                                    const double* __restrict__ f_fz,
                                    const double* __restrict__ f_do,
                                    const double* __restrict__ f_dn,
                                    const double* __restrict__ prim,
                                    const double* __restrict__ mu_mol,
                                    const double* __restrict__ phi,
                                    int mrf_en, double ox, double oy, double oz,
                                    double r0x, double r0y, double r0z,
                                    double* __restrict__ face_flux) {
  const int f = blockIdx.x * blockDim.x + threadIdx.x;
  if (f >= n_int) return;
  const int o = f_owner[f];
  const int n = f_nb[f];

  double uf = 0.5 * (prim[1 * nc + o] + prim[1 * nc + n]);
  double vf = 0.5 * (prim[2 * nc + o] + prim[2 * nc + n]);
  double wf = 0.5 * (prim[3 * nc + o] + prim[3 * nc + n]);
  if (mrf_en) {
    double vgx, vgy, vgz;
    mrf_vel_t(ox, oy, oz, r0x, r0y, r0z, f_fx[f], f_fy[f], f_fz[f], vgx, vgy, vgz);
    uf -= vgx;
    vf -= vgy;
    wf -= vgz;
  }
  const double area = f_area[f];
  const double mdot = (uf * f_nx[f] + vf * f_ny[f] + wf * f_nz[f]) * area;

  const double rho_o = d_max(prim[0 * nc + o], kTiny);
  const double rho_n = d_max(prim[0 * nc + n], kTiny);
  const double nu_f = 0.5 * (mu_mol[o] / rho_o + mu_mol[n] / rho_n);
  const double phi_o = phi[o];
  const double phi_n = phi[n];
  const double nh_f = 0.5 * (phi_o + phi_n);
  const double fn_f = sa_neg ? sa_fn(nh_f / d_max(nu_f, kTiny)) : 1.0;
  const double dist = d_max(f_do[f] + f_dn[f], 1.0e-30);
  const double diff = ((nu_f + fn_f * nh_f) / kSaSigma) * (area / dist);

  const double conv_o = d_max(mdot, 0.0);
  const double conv_e = d_min(mdot, 0.0);
  face_flux[f] = (conv_o + diff) * phi_o + (conv_e - diff) * phi_n;
}

__global__ void k_sa_periodic_faces(int n_per, int nc, bool sa_neg,
                                    const int* __restrict__ per_fa,
                                    const int* __restrict__ per_fb,
                                    const int* __restrict__ per_ca,
                                    const int* __restrict__ per_cb,
                                    const double* __restrict__ per_rot,
                                    const int* __restrict__ per_is_rot,
                                    const double* __restrict__ f_nx,
                                    const double* __restrict__ f_ny,
                                    const double* __restrict__ f_nz,
                                    const double* __restrict__ f_area,
                                    const double* __restrict__ f_fx,
                                    const double* __restrict__ f_fy,
                                    const double* __restrict__ f_fz,
                                    const double* __restrict__ f_do,
                                    const double* __restrict__ prim,
                                    const double* __restrict__ mu_mol,
                                    const double* __restrict__ phi,
                                    int mrf_en, double ox, double oy, double oz,
                                    double r0x, double r0y, double r0z,
                                    double* __restrict__ face_flux) {
  const int p = blockIdx.x * blockDim.x + threadIdx.x;
  if (p >= n_per) return;
  const int fa = per_fa[p];
  const int fb = per_fb[p];
  const int ca = per_ca[p];
  const int cb = per_cb[p];
  if (ca == cb) {
    face_flux[fa] = 0.0;
    face_flux[fb] = 0.0;
    return;
  }
  double ub = prim[1 * nc + cb];
  double vb = prim[2 * nc + cb];
  double wb = prim[3 * nc + cb];
  if (per_is_rot[p]) {
    const double* R = &per_rot[9 * p];
    const double ux = R[0] * ub + R[3] * vb + R[6] * wb;
    const double uy = R[1] * ub + R[4] * vb + R[7] * wb;
    const double uz = R[2] * ub + R[5] * vb + R[8] * wb;
    ub = ux;
    vb = uy;
    wb = uz;
  }
  double uf = 0.5 * (prim[1 * nc + ca] + ub);
  double vf = 0.5 * (prim[2 * nc + ca] + vb);
  double wf = 0.5 * (prim[3 * nc + ca] + wb);
  if (mrf_en) {
    double vgx, vgy, vgz;
    mrf_vel_t(ox, oy, oz, r0x, r0y, r0z, f_fx[fa], f_fy[fa], f_fz[fa], vgx, vgy, vgz);
    uf -= vgx;
    vf -= vgy;
    wf -= vgz;
  }
  const double area = f_area[fa];
  const double mdot = (uf * f_nx[fa] + vf * f_ny[fa] + wf * f_nz[fa]) * area;

  const double rho_a = d_max(prim[0 * nc + ca], kTiny);
  const double rho_b = d_max(prim[0 * nc + cb], kTiny);
  const double nu_f = 0.5 * (mu_mol[ca] / rho_a + mu_mol[cb] / rho_b);
  const double phi_a = phi[ca];
  const double phi_b = phi[cb];
  const double nh_f = 0.5 * (phi_a + phi_b);
  const double fn_f = sa_neg ? sa_fn(nh_f / d_max(nu_f, kTiny)) : 1.0;
  const double dist = d_max(f_do[fa] + f_do[fb], 1.0e-30);
  const double diff = ((nu_f + fn_f * nh_f) / kSaSigma) * (area / dist);

  const double flux = (d_max(mdot, 0.0) + diff) * phi_a + (d_min(mdot, 0.0) - diff) * phi_b;
  face_flux[fa] = flux;
  face_flux[fb] = -flux;
}

__global__ void k_sa_boundary_faces(int n_bf, int nc, bool sa_neg,
                                    const int* __restrict__ bf_face,
                                    const int* __restrict__ bf_t0_kind,
                                    const double* __restrict__ bf_t0_param,
                                    const int* __restrict__ bf_t0_has_bc,
                                    const int* __restrict__ f_owner,
                                    const double* __restrict__ f_nx,
                                    const double* __restrict__ f_ny,
                                    const double* __restrict__ f_nz,
                                    const double* __restrict__ f_area,
                                    const double* __restrict__ f_fx,
                                    const double* __restrict__ f_fy,
                                    const double* __restrict__ f_fz,
                                    const double* __restrict__ f_do,
                                    const double* __restrict__ cx,
                                    const double* __restrict__ cy,
                                    const double* __restrict__ cz,
                                    const double* __restrict__ prim,
                                    const double* __restrict__ mu_mol,
                                    const double* __restrict__ grad_visc,
                                    const double* __restrict__ wall_dist,
                                    const double* __restrict__ phi,
                                    int mrf_en, double ox, double oy, double oz,
                                    double r0x, double r0y, double r0z,
                                    double* __restrict__ face_flux) {
  const int b = blockIdx.x * blockDim.x + threadIdx.x;
  if (b >= n_bf) return;
  const int f = bf_face[b];
  const int o = f_owner[f];

  const double dx = f_fx[f] - cx[o];
  const double dy = f_fy[f] - cy[o];
  const double dz = f_fz[f] - cz[o];
  double uf = prim[1 * nc + o] + grad_visc[0 * nc + o] * dx +
              grad_visc[1 * nc + o] * dy + grad_visc[2 * nc + o] * dz;
  double vf = prim[2 * nc + o] + grad_visc[3 * nc + o] * dx +
              grad_visc[4 * nc + o] * dy + grad_visc[5 * nc + o] * dz;
  double wf = prim[3 * nc + o] + grad_visc[6 * nc + o] * dx +
              grad_visc[7 * nc + o] * dy + grad_visc[8 * nc + o] * dz;
  if (mrf_en) {
    double vgx, vgy, vgz;
    mrf_vel_t(ox, oy, oz, r0x, r0y, r0z, f_fx[f], f_fy[f], f_fz[f], vgx, vgy, vgz);
    uf -= vgx;
    vf -= vgy;
    wf -= vgz;
  }
  const double area = f_area[f];
  const double mdot = (uf * f_nx[f] + vf * f_ny[f] + wf * f_nz[f]) * area;

  const double rho_o = d_max(prim[0 * nc + o], kTiny);
  const double nu_o = mu_mol[o] / rho_o;
  const double phi_o = phi[o];
  const double h = static_cast<double>(bf_t0_has_bc[b]);
  const double face_ext =
      eval_turb_bc_value(bf_t0_kind[b], bf_t0_param[b], phi_o, nu_o, wall_dist[o]);

  const double fn_f = sa_neg ? sa_fn(face_ext / d_max(nu_o, kTiny)) : 1.0;
  const double dist = d_max(f_do[f], 1.0e-30);
  const double coef = ((nu_o + fn_f * face_ext) / kSaSigma) * (area / dist);
  const double diff = h * coef;
  const double conv_o = d_max(mdot, 0.0) + (1.0 - h) * d_min(mdot, 0.0);
  const double conv_e = h * d_min(mdot, 0.0);

  face_flux[f] = (conv_o + diff) * phi_o + (conv_e - diff) * face_ext;
}

// ============================================================================
// SST Face Flux Kernels (matches ScalarTransport::assemble_multi_face_flux)
// ============================================================================

}  // namespace

void launch_sa_eddy_visc(const DeviceMesh& dmesh, double cp_over_prt,
                         const double* d_prim, const double* d_mu_mol, const double* d_phi,
                         double* d_mu_t, double* d_kappa_t) {
  const int nc = dmesh.n_cells;
  const int blk = 256;
  k_sa_eddy_visc<<<(nc + blk - 1) / blk, blk>>>(nc, cp_over_prt, d_prim, d_mu_mol, d_phi, d_mu_t,
                                                d_kappa_t);
}

void launch_sa_residual(const DeviceMesh& dmesh, const TurbTransportConfig& cfg,
                        const double* d_prim, const double* d_mu_mol, const double* d_grad_visc,
                        const double* d_phi, const double* d_grad_phi,
                        double* d_src, double* d_lam, double* d_face_flux) {
  const int nc = dmesh.n_cells, n_int = dmesh.n_interior_faces;
  const int n_per = dmesh.n_periodic_pairs, n_bf = dmesh.n_bnd_faces_desc;
  const int blk = 256;
  const int mrf_en = cfg.mrf.enabled() ? 1 : 0;
  const double ox = cfg.mrf.omega[0], oy = cfg.mrf.omega[1], oz = cfg.mrf.omega[2];
  const double r0x = cfg.mrf.origin[0], r0y = cfg.mrf.origin[1], r0z = cfg.mrf.origin[2];

  k_sa_sources<<<(nc + blk - 1) / blk, blk>>>(nc, cfg.sa_use_ft2, cfg.sa_neg, d_prim, d_mu_mol,
                                              d_grad_visc, dmesh.d_wall_dist, d_phi, d_grad_phi,
                                              d_src, d_lam);
  if (n_int > 0) {
    k_sa_interior_faces<<<(n_int + blk - 1) / blk, blk>>>(
        n_int, nc, cfg.sa_neg, dmesh.d_face_owner, dmesh.d_face_neighbour,
        dmesh.d_face_nx, dmesh.d_face_ny, dmesh.d_face_nz, dmesh.d_face_area,
        dmesh.d_face_fx, dmesh.d_face_fy, dmesh.d_face_fz,
        dmesh.d_face_d_owner, dmesh.d_face_d_neighbour, d_prim, d_mu_mol, d_phi,
        mrf_en, ox, oy, oz, r0x, r0y, r0z, d_face_flux);
  }
  if (n_per > 0) {
    k_sa_periodic_faces<<<(n_per + blk - 1) / blk, blk>>>(
        n_per, nc, cfg.sa_neg, dmesh.d_per_face_a, dmesh.d_per_face_b,
        dmesh.d_per_cell_a, dmesh.d_per_cell_b, dmesh.d_per_rot, dmesh.d_per_is_rot,
        dmesh.d_face_nx, dmesh.d_face_ny, dmesh.d_face_nz, dmesh.d_face_area,
        dmesh.d_face_fx, dmesh.d_face_fy, dmesh.d_face_fz, dmesh.d_face_d_owner,
        d_prim, d_mu_mol, d_phi, mrf_en, ox, oy, oz, r0x, r0y, r0z, d_face_flux);
  }
  if (n_bf > 0) {
    k_sa_boundary_faces<<<(n_bf + blk - 1) / blk, blk>>>(
        n_bf, nc, cfg.sa_neg, dmesh.d_bf_face, dmesh.d_bf_turb0_kind,
        dmesh.d_bf_turb0_param, dmesh.d_bf_turb0_has_bc, dmesh.d_face_owner,
        dmesh.d_face_nx, dmesh.d_face_ny, dmesh.d_face_nz, dmesh.d_face_area,
        dmesh.d_face_fx, dmesh.d_face_fy, dmesh.d_face_fz, dmesh.d_face_d_owner,
        dmesh.d_cell_cx, dmesh.d_cell_cy, dmesh.d_cell_cz, d_prim, d_mu_mol, d_grad_visc,
        dmesh.d_wall_dist, d_phi, mrf_en, ox, oy, oz, r0x, r0y, r0z, d_face_flux);
  }
}

}  // namespace rans::cuda::detail
