// ============================================================================
// ① 役割 (Role):
//    Menter k-ω SST（k-ω / k-ln(ω)）乱流モデルの GPU 渦粘性・生成破壊項・
//    内面/周期面/境界面対流拡散流束カーネルと起動ラッパを実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - detail::launch_sst_eddy_visc()
//    - detail::launch_sst_residual()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3, §5
// ============================================================================
#include "cuda_turb_common.cuh"

namespace rans::cuda::detail {
namespace {

__global__ void k_sst_eddy_visc(int nc, double cp_over_prt, bool use_log_omega,
                                const double* __restrict__ prim,
                                const double* __restrict__ mu_mol,
                                const double* __restrict__ grad_visc,
                                const double* __restrict__ wall_dist,
                                const double* __restrict__ phi,
                                double* __restrict__ mu_t,
                                double* __restrict__ kappa_t) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double rho = d_max(prim[0 * nc + c], kTiny);
  const double nu = mu_mol[c] / rho;
  const double d = wall_dist[c];
  const double gu[3] = {grad_visc[0 * nc + c], grad_visc[1 * nc + c], grad_visc[2 * nc + c]};
  const double gv[3] = {grad_visc[3 * nc + c], grad_visc[4 * nc + c], grad_visc[5 * nc + c]};
  const double gw[3] = {grad_visc[6 * nc + c], grad_visc[7 * nc + c], grad_visc[8 * nc + c]};
  const double vort = vorticity_mag_3d(gu, gv, gw);
  const double k = phi[0 * nc + c];
  const double phi1 = phi[1 * nc + c];
  const double w = use_log_omega ? exp(d_clamp(phi1, kSstMinLogOmega, kSstMaxLogOmega)) : phi1;
  const double f2 = sst_f2(k, w, d, nu);
  const double mt = sst_eddy_visc(rho, k, w, vort, f2);
  mu_t[c] = mt;
  kappa_t[c] = cp_over_prt * mt;
}

// Compute Householder-QR WLSQ gradient of a scalar field f (length nc) -> grad (3*nc, SoA).

__global__ void k_sst_sources(int nc, bool use_log_omega,
                              const double* __restrict__ prim,
                              const double* __restrict__ mu_mol,
                              const double* __restrict__ grad_visc,
                              const double* __restrict__ wall_dist,
                              const double* __restrict__ phi,
                              const double* __restrict__ grad_phi,
                              double* __restrict__ src_out,
                              double* __restrict__ lam_out,
                              double* __restrict__ diff_out) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double rho = d_max(prim[0 * nc + c], kTiny);
  const double mu = mu_mol[c];
  const double nu = mu / rho;
  const double d = d_max(wall_dist[c], kTiny);
  const double gu[3] = {grad_visc[0 * nc + c], grad_visc[1 * nc + c], grad_visc[2 * nc + c]};
  const double gv[3] = {grad_visc[3 * nc + c], grad_visc[4 * nc + c], grad_visc[5 * nc + c]};
  const double gw[3] = {grad_visc[6 * nc + c], grad_visc[7 * nc + c], grad_visc[8 * nc + c]};
  const double vort = vorticity_mag_3d(gu, gv, gw);

  const double k = d_max(phi[0 * nc + c], 0.0);
  const double phi1 = phi[1 * nc + c];
  const double tilde_w = use_log_omega ? d_clamp(phi1, kSstMinLogOmega, kSstMaxLogOmega) : 0.0;
  const double w = use_log_omega ? exp(tilde_w) : d_max(phi1, kSstMinOmega);

  const double g0x = grad_phi[0 * nc + c];
  const double g0y = grad_phi[1 * nc + c];
  const double g0z = grad_phi[2 * nc + c];
  const double g1x = grad_phi[3 * nc + c];
  const double g1y = grad_phi[4 * nc + c];
  const double g1z = grad_phi[5 * nc + c];
  const double g0_dot_g1 = g0x * g1x + g0y * g1y + g0z * g1z;
  const double g1_sq = g1x * g1x + g1y * g1y + g1z * g1z;

  const double grad_k_dot_grad_w = use_log_omega ? (w * g0_dot_g1) : g0_dot_g1;
  const double f1 = sst_f1(k, w, d, nu, rho, grad_k_dot_grad_w);
  const double f2 = sst_f2(k, w, d, nu);

  const double sigma_k = f1 * kSstSigmaK1 + (1.0 - f1) * kSstSigmaK2;
  const double sigma_w = f1 * kSstSigmaW1 + (1.0 - f1) * kSstSigmaW2;
  const double beta = f1 * kSstBeta1 + (1.0 - f1) * kSstBeta2;
  const double gamma_sst = f1 * kSstGamma1 + (1.0 - f1) * kSstGamma2;

  const double mt = sst_eddy_visc(rho, k, w, vort, f2);
  const double diff_w = mu + sigma_w * mt;
  diff_out[0 * nc + c] = mu + sigma_k * mt;
  diff_out[1 * nc + c] = diff_w;

  const double strain_term = d_max(0.0, strain_inv_3d(gu, gv, gw));
  const double p_raw = mt * strain_term;
  const double p_cap = kSstProdLimit * kSstBetaStar * rho * w * k;
  const double p_lim = d_min(p_raw, p_cap);

  src_out[0 * nc + c] = p_lim;
  lam_out[0 * nc + c] = kSstBetaStar * rho * w;

  const double p_omega_cap = p_cap / d_max(mt, kTiny);
  const double p_omega = gamma_sst * rho * d_min(strain_term, p_omega_cap);

  if (use_log_omega) {
    const double cd_tilde = 2.0 * (1.0 - f1) * rho * kSstSigmaW2 * g0_dot_g1 / w;
    const double beta_rho_w = beta * rho * w;
    src_out[1 * nc + c] =
        diff_w * g1_sq + p_omega / w + cd_tilde + beta_rho_w * (tilde_w - 1.0);
    lam_out[1 * nc + c] = beta_rho_w;
  } else {
    const double cd = 2.0 * (1.0 - f1) * rho * kSstSigmaW2 * g0_dot_g1 / w;
    const double cd_pos = d_max(cd, 0.0);
    const double cd_neg = d_min(cd, 0.0);
    src_out[1 * nc + c] = p_omega + cd_pos;
    lam_out[1 * nc + c] = beta * rho * w + (-cd_neg) / w;
  }
}

// ============================================================================
// SA Face Flux Kernels (matches ScalarTransport::assemble_scalar_face_flux)
// ============================================================================

__global__ void k_sst_interior_faces(int n_int, int nc, int nf,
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
                                     const double* __restrict__ phi,
                                     const double* __restrict__ diff_cell,
                                     int mrf_en, double ox, double oy, double oz,
                                     double r0x, double r0y, double r0z,
                                     double* __restrict__ face_flux) {
  const int f = blockIdx.x * blockDim.x + threadIdx.x;
  if (f >= n_int) return;
  const int o = f_owner[f];
  const int n = f_nb[f];

  const double rho_f = 0.5 * (prim[0 * nc + o] + prim[0 * nc + n]);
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
  const double mdot = rho_f * (uf * f_nx[f] + vf * f_ny[f] + wf * f_nz[f]) * area;
  const double inv_dist = area / d_max(f_do[f] + f_dn[f], 1.0e-30);
  const double conv_o = d_max(mdot, 0.0);
  const double conv_e = d_min(mdot, 0.0);

  for (int s = 0; s < 2; ++s) {
    const double df = 0.5 * (diff_cell[s * nc + o] + diff_cell[s * nc + n]);
    const double diff = df * inv_dist;
    const double phi_o = phi[s * nc + o];
    const double phi_n = phi[s * nc + n];
    face_flux[s * nf + f] = (conv_o + diff) * phi_o + (conv_e - diff) * phi_n;
  }
}

__global__ void k_sst_periodic_faces(int n_per, int nc, int nf,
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
                                     const double* __restrict__ phi,
                                     const double* __restrict__ diff_cell,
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
    face_flux[0 * nf + fa] = 0.0;
    face_flux[0 * nf + fb] = 0.0;
    face_flux[1 * nf + fa] = 0.0;
    face_flux[1 * nf + fb] = 0.0;
    return;
  }
  const double rho_f = 0.5 * (prim[0 * nc + ca] + prim[0 * nc + cb]);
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
  const double mdot = rho_f * (uf * f_nx[fa] + vf * f_ny[fa] + wf * f_nz[fa]) * area;
  const double inv_dist = area / d_max(f_do[fa] + f_do[fb], 1.0e-30);
  const double conv_o = d_max(mdot, 0.0);
  const double conv_e = d_min(mdot, 0.0);

  for (int s = 0; s < 2; ++s) {
    const double df = 0.5 * (diff_cell[s * nc + ca] + diff_cell[s * nc + cb]);
    const double diff = df * inv_dist;
    const double flux = (conv_o + diff) * phi[s * nc + ca] + (conv_e - diff) * phi[s * nc + cb];
    face_flux[s * nf + fa] = flux;
    face_flux[s * nf + fb] = -flux;
  }
}

__global__ void k_sst_boundary_faces(int n_bf, int nc, int nf,
                                     const int* __restrict__ bf_face,
                                     const int* __restrict__ bf_t0_kind,
                                     const double* __restrict__ bf_t0_param,
                                     const int* __restrict__ bf_t0_has_bc,
                                     const int* __restrict__ bf_t1_kind,
                                     const double* __restrict__ bf_t1_param,
                                     const int* __restrict__ bf_t1_has_bc,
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
                                     const double* __restrict__ grad_rho,
                                     const double* __restrict__ wall_dist,
                                     const double* __restrict__ phi,
                                     const double* __restrict__ diff_cell,
                                     const double* __restrict__ grad_diff,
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
  const double rho_f = d_max(prim[0 * nc + o] + grad_rho[0 * nc + o] * dx +
                                 grad_rho[1 * nc + o] * dy + grad_rho[2 * nc + o] * dz,
                             1.0e-12);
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
  const double mdot = rho_f * (uf * f_nx[f] + vf * f_ny[f] + wf * f_nz[f]) * area;
  const double inv_dist = area / d_max(f_do[f], 1.0e-30);
  const double rho_o = d_max(prim[0 * nc + o], kTiny);
  const double nu_o = mu_mol[o] / rho_o;
  const double dw_o = wall_dist[o];

  const int kinds[2] = {bf_t0_kind[b], bf_t1_kind[b]};
  const double params[2] = {bf_t0_param[b], bf_t1_param[b]};
  const int has_bcs[2] = {bf_t0_has_bc[b], bf_t1_has_bc[b]};

  for (int s = 0; s < 2; ++s) {
    const double phi_o = phi[s * nc + o];
    const double h = static_cast<double>(has_bcs[s]);
    const double face_ext = eval_turb_bc_value(kinds[s], params[s], phi_o, nu_o, dw_o);
    const double df_bnd = d_max(diff_cell[s * nc + o] + grad_diff[(3 * s + 0) * nc + o] * dx +
                                    grad_diff[(3 * s + 1) * nc + o] * dy +
                                    grad_diff[(3 * s + 2) * nc + o] * dz,
                                1.0e-30);
    const double diff = h * df_bnd * inv_dist;
    const double conv_o = d_max(mdot, 0.0) + (1.0 - h) * d_min(mdot, 0.0);
    const double conv_e = h * d_min(mdot, 0.0);
    face_flux[s * nf + f] = (conv_o + diff) * phi_o + (conv_e - diff) * face_ext;
  }
}

// Race-free deterministic cell gather + source/sink assembly

}  // namespace

void launch_sst_eddy_visc(const DeviceMesh& dmesh, const TurbTransportConfig& cfg,
                          double cp_over_prt, const double* d_prim, const double* d_mu_mol,
                          const double* d_grad_visc, const double* d_phi,
                          double* d_mu_t, double* d_kappa_t) {
  const int nc = dmesh.n_cells;
  const int blk = 256;
  k_sst_eddy_visc<<<(nc + blk - 1) / blk, blk>>>(nc, cp_over_prt, cfg.sst_use_log_omega, d_prim,
                                                 d_mu_mol, d_grad_visc, dmesh.d_wall_dist, d_phi,
                                                 d_mu_t, d_kappa_t);
}

void launch_sst_residual(const DeviceMesh& dmesh, const TurbTransportConfig& cfg,
                         const double* d_prim, const double* d_mu_mol, const double* d_grad_visc,
                         const double* d_phi, const double* d_grad_phi,
                         double* d_src, double* d_lam, double* d_diff,
                         double* d_grad_rho, double* d_grad_diff, double* d_face_flux) {
  const int nc = dmesh.n_cells, nf = dmesh.n_faces;
  const int n_int = dmesh.n_interior_faces, n_per = dmesh.n_periodic_pairs;
  const int n_bf = dmesh.n_bnd_faces_desc;
  const int blk = 256;
  const int mrf_en = cfg.mrf.enabled() ? 1 : 0;
  const double ox = cfg.mrf.omega[0], oy = cfg.mrf.omega[1], oz = cfg.mrf.omega[2];
  const double r0x = cfg.mrf.origin[0], r0y = cfg.mrf.origin[1], r0z = cfg.mrf.origin[2];

  k_sst_sources<<<(nc + blk - 1) / blk, blk>>>(nc, cfg.sst_use_log_omega, d_prim, d_mu_mol,
                                               d_grad_visc, dmesh.d_wall_dist, d_phi, d_grad_phi,
                                               d_src, d_lam, d_diff);
  launch_scalar_grad(dmesh, d_prim, d_grad_rho);
  launch_scalar_grad(dmesh, d_diff, d_grad_diff);
  launch_scalar_grad(dmesh, d_diff + nc, d_grad_diff + 3 * nc);

  if (n_int > 0) {
    k_sst_interior_faces<<<(n_int + blk - 1) / blk, blk>>>(
        n_int, nc, nf, dmesh.d_face_owner, dmesh.d_face_neighbour,
        dmesh.d_face_nx, dmesh.d_face_ny, dmesh.d_face_nz, dmesh.d_face_area,
        dmesh.d_face_fx, dmesh.d_face_fy, dmesh.d_face_fz,
        dmesh.d_face_d_owner, dmesh.d_face_d_neighbour, d_prim, d_phi, d_diff,
        mrf_en, ox, oy, oz, r0x, r0y, r0z, d_face_flux);
  }
  if (n_per > 0) {
    k_sst_periodic_faces<<<(n_per + blk - 1) / blk, blk>>>(
        n_per, nc, nf, dmesh.d_per_face_a, dmesh.d_per_face_b,
        dmesh.d_per_cell_a, dmesh.d_per_cell_b, dmesh.d_per_rot, dmesh.d_per_is_rot,
        dmesh.d_face_nx, dmesh.d_face_ny, dmesh.d_face_nz, dmesh.d_face_area,
        dmesh.d_face_fx, dmesh.d_face_fy, dmesh.d_face_fz, dmesh.d_face_d_owner,
        d_prim, d_phi, d_diff, mrf_en, ox, oy, oz, r0x, r0y, r0z, d_face_flux);
  }
  if (n_bf > 0) {
    k_sst_boundary_faces<<<(n_bf + blk - 1) / blk, blk>>>(
        n_bf, nc, nf, dmesh.d_bf_face, dmesh.d_bf_turb0_kind, dmesh.d_bf_turb0_param,
        dmesh.d_bf_turb0_has_bc, dmesh.d_bf_turb1_kind, dmesh.d_bf_turb1_param,
        dmesh.d_bf_turb1_has_bc, dmesh.d_face_owner, dmesh.d_face_nx, dmesh.d_face_ny,
        dmesh.d_face_nz, dmesh.d_face_area, dmesh.d_face_fx, dmesh.d_face_fy,
        dmesh.d_face_fz, dmesh.d_face_d_owner, dmesh.d_cell_cx, dmesh.d_cell_cy,
        dmesh.d_cell_cz, d_prim, d_mu_mol, d_grad_visc, d_grad_rho, dmesh.d_wall_dist,
        d_phi, d_diff, d_grad_diff, mrf_en, ox, oy, oz, r0x, r0y, r0z, d_face_flux);
  }
}

}  // namespace rans::cuda::detail
