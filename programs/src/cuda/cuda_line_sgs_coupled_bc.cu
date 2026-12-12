// ============================================================================
// ① 役割 (Role):
//    CudaLineSgsPreconditioner の連成 NV=6/7 境界・周期ヤコビアン対角カーネルを実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::cuda::detail::launch_line_sgs_coupled_bc()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include "cuda_line_sgs_coupled_helpers.cuh"

namespace rans::cuda::detail {
namespace {

template <int NV>
__global__ void k_add_coupled_bnd_d(
    int n_bf, int nc, int turb_kind, bool sa_neg, bool sst_use_log_omega,
    double gamma, double R, int flux_kind, bool enable_visc, double diag_mult,
    bool mrf_on, double ox, double oy, double oz, double r0x, double r0y, double r0z,
    const int* __restrict__ bf_face, const int* __restrict__ bf_kind,
    const double* __restrict__ bf_p, const double* __restrict__ bf_T,
    const double* __restrict__ bf_u, const double* __restrict__ bf_v,
    const double* __restrict__ bf_w, const double* __restrict__ bf_mrf_scale,
    const int* __restrict__ bf_t0_kind, const double* __restrict__ bf_t0_param,
    const int* __restrict__ bf_t0_has_bc,
    const int* __restrict__ bf_t1_kind, const double* __restrict__ bf_t1_param,
    const int* __restrict__ bf_t1_has_bc,
    const int* __restrict__ f_own, const double* __restrict__ f_nx,
    const double* __restrict__ f_ny, const double* __restrict__ f_nz,
    const double* __restrict__ f_area, const double* __restrict__ f_fx,
    const double* __restrict__ f_fy, const double* __restrict__ f_fz,
    const double* __restrict__ f_do,
    const double* __restrict__ wall_dist, const double* __restrict__ prim,
    const double* __restrict__ mu_mol, const double* __restrict__ mu_eff,
    const double* __restrict__ kappa_eff, const double* __restrict__ grad_visc,
    const double* __restrict__ phi, double* __restrict__ d_diag) {
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n_bf) return;
  constexpr int NS = NV - 5;
  constexpr int NN = NV * NV;
  const double cp_over_prt = (gamma * R / (gamma - 1.0)) / 0.90;
  const int fi = bf_face[k];
  const int own = f_own[fi];
  const int kind = bf_kind[k];
  const double rho = prim[0 * nc + own], u = prim[1 * nc + own], v = prim[2 * nc + own],
               w = prim[3 * nc + own], p = prim[4 * nc + own], T = prim[5 * nc + own],
               a = prim[6 * nc + own];
  const double mu = mu_eff[own], ka = kappa_eff[own], muc_mol = mu_mol[own];
  const double nx = f_nx[fi], ny = f_ny[fi], nz = f_nz[fi], area = f_area[fi], d1 = f_do[fi];
  double vgx, vgy, vgz;
  mrf_vel_j(mrf_on, ox, oy, oz, r0x, r0y, r0z, f_fx[fi], f_fy[fi], f_fz[fi], vgx, vgy, vgz);
  const double inv_d1 = 1.0 / fmax(d1, 1.0e-30);
  double U[5];
  prim_to_cons_j(rho, u, v, w, p, gamma, U);

  const double ms = bf_mrf_scale[k];
  double f0[5];
  bnd_flux_1st_j(gamma, R, flux_kind, enable_visc, kind, U, nx, ny, nz, area, vgx, vgy, vgz,
                 d1, mu, ka, bf_p[k], bf_T[k], bf_u[k], bf_v[k], bf_w[k], ms, f0);
  for (int j = 0; j < 5; ++j) {
    const double h = fd_step_j(j, U, rho, a, p);
    const double inv_h = diag_mult / h;
    double Up[5];
    for (int m = 0; m < 5; ++m) Up[m] = U[m];
    Up[j] += h;
    double fp[5];
    bnd_flux_1st_j(gamma, R, flux_kind, enable_visc, kind, Up, nx, ny, nz, area, vgx, vgy, vgz,
                   d1, mu, ka, bf_p[k], bf_T[k], bf_u[k], bf_v[k], bf_w[k], ms, fp);
    for (int i = 0; i < 5; ++i) {
      atomicAdd(&d_diag[NN * own + i * NV + j], (fp[i] - f0[i]) * inv_h);
    }
  }

  double phic[2] = {0.0, 0.0};
  for (int s = 0; s < NS; ++s) phic[s] = phi[s * nc + own];
  const double dc = fmax(wall_dist[own], 1.0e-30);
  double vort_c = 0.0;
  if (turb_kind == 2) {
    const double gu[3] = {grad_visc[0 * nc + own], grad_visc[1 * nc + own], grad_visc[2 * nc + own]};
    const double gv[3] = {grad_visc[3 * nc + own], grad_visc[4 * nc + own], grad_visc[5 * nc + own]};
    const double gw[3] = {grad_visc[6 * nc + own], grad_visc[7 * nc + own], grad_visc[8 * nc + own]};
    const double wx = gw[1] - gv[2], wy = gu[2] - gw[0], wz = gv[0] - gu[1];
    vort_c = sqrt(wx * wx + wy * wy + wz * wz);
  }
  if (enable_visc && (kind == 0 || kind == 1)) {
    double dmut[2], dkap[2];
    compute_dmut_dphi_j(turb_kind, sst_use_log_omega, gamma, R, cp_over_prt, rho, muc_mol, dc,
                        vort_c, phic, dmut, dkap);
    const double uw = bf_u[k] + ms * vgx, vw = bf_v[k] + ms * vgy, ww = bf_w[k] + ms * vgz;
    const double du = (uw - u) * inv_d1, dv = (vw - v) * inv_d1,
                 dw = (ww - w) * inv_d1, dT = (kind == 1) ? ((bf_T[k] - T) * inv_d1) : 0.0;
    for (int s = 0; s < NS; ++s) {
      if (dmut[s] == 0.0 && dkap[s] == 0.0) continue;
      double df[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
      thin_layer_visc_sub_j(nx, ny, nz, area, du, dv, dw, dT, uw, vw, ww,
                            dmut[s], dkap[s], df);
      for (int i = 0; i < 5; ++i) {
        atomicAdd(&d_diag[NN * own + i * NV + (5 + s)], diag_mult * df[i]);
      }
    }
  }

  // Turbulence boundary Jacobian diagonal contributions
  const double un = u * nx + v * ny + w * nz;
  const double mdot_sa = un * area;
  const double nu_o = muc_mol / fmax(rho, 1.0e-15);
  for (int s = 0; s < NS; ++s) {
    const int has_bc = (s == 0) ? bf_t0_has_bc[k] : bf_t1_has_bc[k];
    if (!has_bc) continue;
    double add = 0.0;
    if (turb_kind == 1) {
      const double nh = fmax(phic[0], 0.0);
      add = (fmax(mdot_sa, 0.0) + ((nu_o + nh) / (2.0 / 3.0)) * (area * inv_d1));
    } else {
      const double mt = sst_mut_j(sst_use_log_omega, rho, nu_o, dc, phic[0], phic[1], vort_c);
      const double diff_s = muc_mol + ((s == 0) ? 0.925 : 0.678) * mt;
      add = fmax(rho * mdot_sa, 0.0) + diff_s * (area * inv_d1);
    }
    atomicAdd(&d_diag[NN * own + (5 + s) * NV + (5 + s)], diag_mult * add);
  }
}

template <int NV>
__global__ void k_add_coupled_periodic_d(
    int n_per, int nc, int turb_kind, bool sa_neg, bool sst_use_log_omega,
    double gamma, double R, int flux_kind, bool enable_visc, double diag_mult,
    bool mrf_on, double ox, double oy, double oz, double r0x, double r0y, double r0z,
    const int* __restrict__ per_fa, const int* __restrict__ per_fb,
    const int* __restrict__ per_ca, const int* __restrict__ per_cb,
    const double* __restrict__ per_rot, const int* __restrict__ per_is_rot,
    const double* __restrict__ f_nx, const double* __restrict__ f_ny,
    const double* __restrict__ f_nz, const double* __restrict__ f_area,
    const double* __restrict__ f_fx, const double* __restrict__ f_fy,
    const double* __restrict__ f_fz,
    const double* __restrict__ f_do, const double* __restrict__ wall_dist,
    const double* __restrict__ prim, const double* __restrict__ mu_mol,
    const double* __restrict__ mu_eff, const double* __restrict__ kappa_eff,
    const double* __restrict__ grad_visc, const double* __restrict__ phi,
    double* __restrict__ d_diag) {
  const int p = blockIdx.x * blockDim.x + threadIdx.x;
  if (p >= n_per) return;
  constexpr int NS = NV - 5;
  constexpr int NN = NV * NV;
  const int fa = per_fa[p], fb = per_fb[p];
  const int ca = per_ca[p], cb = per_cb[p];
  const bool is_rot = (per_is_rot[p] != 0);
  const double* Rm = &per_rot[9 * p];
  const double ra = prim[0 * nc + ca], pa = prim[4 * nc + ca], aa = prim[6 * nc + ca];
  const double rb = prim[0 * nc + cb], pb = prim[4 * nc + cb], ab = prim[6 * nc + cb];
  double Ua[5], Ub[5], Ub_a[5], Ua_b[5];
  prim_to_cons_j(ra, prim[1 * nc + ca], prim[2 * nc + ca], prim[3 * nc + ca], pa, gamma, Ua);
  prim_to_cons_j(rb, prim[1 * nc + cb], prim[2 * nc + cb], prim[3 * nc + cb], pb, gamma, Ub);
  for (int m = 0; m < 5; ++m) { Ub_a[m] = Ub[m]; Ua_b[m] = Ua[m]; }
  if (is_rot) {
    Ub_a[1] = Rm[0] * Ub[1] + Rm[3] * Ub[2] + Rm[6] * Ub[3];
    Ub_a[2] = Rm[1] * Ub[1] + Rm[4] * Ub[2] + Rm[7] * Ub[3];
    Ub_a[3] = Rm[2] * Ub[1] + Rm[5] * Ub[2] + Rm[8] * Ub[3];
    Ua_b[1] = Rm[0] * Ua[1] + Rm[1] * Ua[2] + Rm[2] * Ua[3];
    Ua_b[2] = Rm[3] * Ua[1] + Rm[4] * Ua[2] + Rm[5] * Ua[3];
    Ua_b[3] = Rm[6] * Ua[1] + Rm[7] * Ua[2] + Rm[8] * Ua[3];
  }
  const double nxa = f_nx[fa], nya = f_ny[fa], nza = f_nz[fa], area = f_area[fa];
  const double nxb = f_nx[fb], nyb = f_ny[fb], nzb = f_nz[fb];
  double vgax, vgay, vgaz, vgbx, vgby, vgbz;
  mrf_vel_j(mrf_on, ox, oy, oz, r0x, r0y, r0z, f_fx[fa], f_fy[fa], f_fz[fa], vgax, vgay, vgaz);
  mrf_vel_j(mrf_on, ox, oy, oz, r0x, r0y, r0z, f_fx[fb], f_fy[fb], f_fz[fb], vgbx, vgby, vgbz);
  const double inv_d = 1.0 / fmax(f_do[fa] + f_do[fb], 1.0e-30);
  const double muf = 0.5 * (mu_eff[ca] + mu_eff[cb]);
  const double kaf = 0.5 * (kappa_eff[ca] + kappa_eff[cb]);
  double Da[25], Db[25];
  interior_jac_col_d(gamma, R, flux_kind, enable_visc, false, Ua, Ub_a, ra, aa, pa, nxa, nya, nza,
                     area, vgax, vgay, vgaz, inv_d, muf, kaf, diag_mult, Da, false);
  interior_jac_col_d(gamma, R, flux_kind, enable_visc, false, Ub, Ua_b, rb, ab, pb, nxb, nyb, nzb,
                     area, vgbx, vgby, vgbz, inv_d, muf, kaf, diag_mult, Db, false);
  for (int i = 0; i < 5; ++i) {
    for (int j = 0; j < 5; ++j) {
      atomicAdd(&d_diag[NN * ca + i * NV + j], Da[i * 5 + j]);
      atomicAdd(&d_diag[NN * cb + i * NV + j], Db[i * 5 + j]);
    }
  }
  double phia[2] = {0.0, 0.0}, phib[2] = {0.0, 0.0};
  for (int s = 0; s < NS; ++s) {
    phia[s] = phi[s * nc + ca];
    phib[s] = phi[s * nc + cb];
  }
  const double da_w = fmax(wall_dist[ca], 1.0e-30), db_w = fmax(wall_dist[cb], 1.0e-30);
  double fa0[2], fb0[2];
  turb_face_flux_j(turb_kind, sa_neg, sst_use_log_omega, gamma, R, Ua, Ub_a, phia, phib, mu_mol[ca],
                   mu_mol[cb], da_w, db_w, 0.0, 0.0, nxa, nya, nza, area, inv_d, fa0);
  turb_face_flux_j(turb_kind, sa_neg, sst_use_log_omega, gamma, R, Ub, Ua_b, phib, phia, mu_mol[cb],
                   mu_mol[ca], db_w, da_w, 0.0, 0.0, nxb, nyb, nzb, area, inv_d, fb0);
  for (int js = 0; js < NS; ++js) {
    const double ha = 1.0e-7 * fmax(fabs(phia[js]), 1.0e-6);
    const double hb = 1.0e-7 * fmax(fabs(phib[js]), 1.0e-6);
    double ppa[2] = {phia[0], phia[1]}, ppb[2] = {phib[0], phib[1]};
    ppa[js] += ha;
    ppb[js] += hb;
    double fap[2], fbp[2];
    turb_face_flux_j(turb_kind, sa_neg, sst_use_log_omega, gamma, R, Ua, Ub_a, ppa, phib, mu_mol[ca],
                     mu_mol[cb], da_w, db_w, 0.0, 0.0, nxa, nya, nza, area, inv_d, fap);
    turb_face_flux_j(turb_kind, sa_neg, sst_use_log_omega, gamma, R, Ub, Ua_b, ppb, phia, mu_mol[cb],
                     mu_mol[ca], db_w, da_w, 0.0, 0.0, nxb, nyb, nzb, area, inv_d, fbp);
    for (int s = 0; s < NS; ++s) {
      atomicAdd(&d_diag[NN * ca + (5 + s) * NV + (5 + js)], diag_mult * (fap[s] - fa0[s]) / ha);
      atomicAdd(&d_diag[NN * cb + (5 + s) * NV + (5 + js)], diag_mult * (fbp[s] - fb0[s]) / hb);
    }
  }
}

}  // namespace

void launch_line_sgs_coupled_bc(
    int nv, const DeviceMesh& dmesh, int turb_kind, bool sa_neg, bool sst_use_log_omega,
    double gamma, double R, const LineSgsConfig& cfg, const double* d_prim,
    const double* d_mu_mol, const double* d_mu_eff, const double* d_kappa_eff,
    const double* d_grad_visc, const double* d_phi, int flux_kind, bool enable_visc,
    RotatingFrame mrf, double* d_diag) {
  const int nc = dmesh.n_cells;
  const bool mrf_on = mrf.enabled();
  const double ox = mrf.omega[0], oy = mrf.omega[1], oz = mrf.omega[2];
  const double r0x = mrf.origin[0], r0y = mrf.origin[1], r0z = mrf.origin[2];
  auto dispatch = [&]<int NV>() {
    if (dmesh.n_bnd_faces_desc > 0) {
      k_add_coupled_bnd_d<NV><<<grid_for(dmesh.n_bnd_faces_desc), kBlock>>>(
          dmesh.n_bnd_faces_desc, nc, turb_kind, sa_neg, sst_use_log_omega, gamma, R, flux_kind,
          enable_visc, cfg.diag_mult, mrf_on, ox, oy, oz, r0x, r0y, r0z,
          dmesh.d_bf_face, dmesh.d_bf_kind, dmesh.d_bf_p,
          dmesh.d_bf_T, dmesh.d_bf_u, dmesh.d_bf_v, dmesh.d_bf_w, dmesh.d_bf_mrf_scale,
          dmesh.d_bf_turb0_kind,
          dmesh.d_bf_turb0_param, dmesh.d_bf_turb0_has_bc, dmesh.d_bf_turb1_kind,
          dmesh.d_bf_turb1_param, dmesh.d_bf_turb1_has_bc, dmesh.d_face_owner, dmesh.d_face_nx,
          dmesh.d_face_ny, dmesh.d_face_nz, dmesh.d_face_area, dmesh.d_face_fx,
          dmesh.d_face_fy, dmesh.d_face_fz, dmesh.d_face_d_owner,
          dmesh.d_wall_dist, d_prim, d_mu_mol, d_mu_eff, d_kappa_eff, d_grad_visc, d_phi, d_diag);
    }
    if (dmesh.n_periodic_pairs > 0) {
      k_add_coupled_periodic_d<NV><<<grid_for(dmesh.n_periodic_pairs), kBlock>>>(
          dmesh.n_periodic_pairs, nc, turb_kind, sa_neg, sst_use_log_omega, gamma, R, flux_kind,
          enable_visc, cfg.diag_mult, mrf_on, ox, oy, oz, r0x, r0y, r0z,
          dmesh.d_per_face_a, dmesh.d_per_face_b,
          dmesh.d_per_cell_a, dmesh.d_per_cell_b,
          dmesh.d_per_rot, dmesh.d_per_is_rot, dmesh.d_face_nx, dmesh.d_face_ny,
          dmesh.d_face_nz, dmesh.d_face_area, dmesh.d_face_fx, dmesh.d_face_fy,
          dmesh.d_face_fz, dmesh.d_face_d_owner, dmesh.d_wall_dist, d_prim,
          d_mu_mol, d_mu_eff, d_kappa_eff, d_grad_visc, d_phi, d_diag);
    }
  };
  if (nv == 6) dispatch.template operator()<6>();
  else dispatch.template operator()<7>();
}

}  // namespace rans::cuda::detail
