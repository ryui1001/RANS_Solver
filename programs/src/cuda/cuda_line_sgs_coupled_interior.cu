// ============================================================================
// ① 役割 (Role):
//    CudaLineSgsPreconditioner の連成 NV=6/7 内部セルブロック組立カーネルを実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::cuda::detail::launch_line_sgs_coupled_interior()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include "cuda_line_sgs_coupled_helpers.cuh"

namespace rans::cuda::detail {
namespace {

template <int NV>
__global__ void k_build_coupled_blocks_d(
    int nc, int turb_kind, bool sa_neg, bool sa_use_ft2, bool sst_use_log_omega,
    double gamma, double R, int flux_kind, bool enable_visc, double diag_mult, double ptc_diag,
    double phys_diag, bool mrf_on, double ox, double oy, double oz,
    double r0x, double r0y, double r0z,
    const int* __restrict__ cf_ptr, const int* __restrict__ cf_face,
    const double* __restrict__ cf_sign, const int* __restrict__ f_own,
    const int* __restrict__ f_nb, const double* __restrict__ f_nx,
    const double* __restrict__ f_ny, const double* __restrict__ f_nz,
    const double* __restrict__ f_area, const double* __restrict__ f_fx,
    const double* __restrict__ f_fy, const double* __restrict__ f_fz,
    const double* __restrict__ f_do,
    const double* __restrict__ f_dn, const double* __restrict__ cell_vol,
    const double* __restrict__ wall_dist, const double* __restrict__ prim,
    const double* __restrict__ mu_mol, const double* __restrict__ mu_eff,
    const double* __restrict__ kappa_eff, const double* __restrict__ grad_visc,
    const double* __restrict__ phi, const double* __restrict__ turb_grad_phi,
    const double* __restrict__ dt,
    const int* __restrict__ ym_f, const int* __restrict__ ym_nb, const double* __restrict__ ym_s,
    const int* __restrict__ yp_f, const int* __restrict__ yp_nb, const double* __restrict__ yp_s,
    const int* __restrict__ off_ptr, const int* __restrict__ off_f,
    const int* __restrict__ off_nb, const double* __restrict__ off_s,
    double* __restrict__ d_diag, double* __restrict__ d_Ly,
    double* __restrict__ d_Uy, double* __restrict__ d_off_blk) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  constexpr int NS = NV - 5;
  constexpr int NN = NV * NV;
  const double cp_over_prt = (gamma * R / (gamma - 1.0)) / 0.90;

  const double rc = prim[0 * nc + c];
  const double uc = prim[1 * nc + c];
  const double vc = prim[2 * nc + c];
  const double wc = prim[3 * nc + c];
  const double pc = prim[4 * nc + c];
  const double Tc = prim[5 * nc + c];
  const double ac = prim[6 * nc + c];
  const double muc_mol = mu_mol[c];
  const double muc = mu_eff[c];
  const double kac = kappa_eff[c];
  const double dc = fmax(wall_dist[c], 1.0e-30);
  double Uc[5];
  prim_to_cons_j(rc, uc, vc, wc, pc, gamma, Uc);
  double phic[2] = {0.0, 0.0};
  for (int s = 0; s < NS; ++s) phic[s] = phi[s * nc + c];

  const double gu[3] = {grad_visc[0 * nc + c], grad_visc[1 * nc + c], grad_visc[2 * nc + c]};
  const double gv[3] = {grad_visc[3 * nc + c], grad_visc[4 * nc + c], grad_visc[5 * nc + c]};
  const double gw[3] = {grad_visc[6 * nc + c], grad_visc[7 * nc + c], grad_visc[8 * nc + c]};
  const double wx = gw[1] - gv[2], wy = gu[2] - gw[0], wz = gv[0] - gu[1];
  const double vort_c = sqrt(wx * wx + wy * wy + wz * wz);
  const double div = gu[0] + gv[1] + gw[2];
  const double sxy = gu[1] + gv[0], sxz = gu[2] + gw[0], syz = gv[2] + gw[1];
  const double strain_c = fmax(0.0, 2.0 * (gu[0] * gu[0] + gv[1] * gv[1] + gw[2] * gw[2]) +
                                        sxy * sxy + sxz * sxz + syz * syz - (2.0 / 3.0) * div * div);
  double dmut_c[2], dkap_c[2];
  compute_dmut_dphi_j(turb_kind, sst_use_log_omega, gamma, R, cp_over_prt, rc, muc_mol, dc,
                      vort_c, phic, dmut_c, dkap_c);

  double D[NN];
  for (int q = 0; q < NN; ++q) D[q] = 0.0;
  const double ptc_c = ptc_diag * cell_vol[c] / fmax(dt[c], 1.0e-30);
  const double phys_c = phys_diag * cell_vol[c];
  for (int i = 0; i < 5; ++i) D[i * NV + i] = ptc_c + phys_c;
  if (mrf_on) {
    const double vol = cell_vol[c];
    D[1 * NV + 2] -= vol * oz;
    D[1 * NV + 3] += vol * oy;
    D[2 * NV + 1] += vol * oz;
    D[2 * NV + 3] -= vol * ox;
    D[3 * NV + 1] -= vol * oy;
    D[3 * NV + 2] += vol * ox;
  }
  for (int s = 0; s < NS; ++s) {
    if (turb_kind == 2) {
      D[(5 + s) * NV + (5 + s)] = ptc_c + phys_c * rc;
      D[(5 + s) * NV + 0] += phys_c * phic[s];
    } else {
      D[(5 + s) * NV + (5 + s)] = ptc_c + phys_c;
    }
  }

  // Cell-local turbulence source Jacobian (FD over U[0..4] and phi[0..NS-1])
  {
    double g0[3] = {turb_grad_phi[0 * nc + c], turb_grad_phi[1 * nc + c], turb_grad_phi[2 * nc + c]};
    double g1[3] = {0.0, 0.0, 0.0};
    if (NS > 1) {
      g1[0] = turb_grad_phi[3 * nc + c];
      g1[1] = turb_grad_phi[4 * nc + c];
      g1[2] = turb_grad_phi[5 * nc + c];
    }
    double r0_s[2];
    turb_cell_source_j(turb_kind, sa_neg, sa_use_ft2, sst_use_log_omega, gamma, R, cell_vol[c],
                       muc_mol, dc, vort_c, strain_c, Uc, phic, g0, g1, r0_s);
    for (int j = 0; j < 5; ++j) {
      const double h = fd_step_j(j, Uc, rc, ac, pc);
      double Up[5];
      for (int m = 0; m < 5; ++m) Up[m] = Uc[m];
      Up[j] += h;
      double rp_s[2];
      turb_cell_source_j(turb_kind, sa_neg, sa_use_ft2, sst_use_log_omega, gamma, R, cell_vol[c],
                         muc_mol, dc, vort_c, strain_c, Up, phic, g0, g1, rp_s);
      for (int s = 0; s < NS; ++s) {
        D[(5 + s) * NV + j] += diag_mult * (rp_s[s] - r0_s[s]) / h;
      }
    }
    for (int js = 0; js < NS; ++js) {
      const double h = 1.0e-7 * fmax(fabs(phic[js]), 1.0e-6);
      double pp[2] = {phic[0], phic[1]};
      pp[js] += h;
      double rp_s[2];
      turb_cell_source_j(turb_kind, sa_neg, sa_use_ft2, sst_use_log_omega, gamma, R, cell_vol[c],
                         muc_mol, dc, vort_c, strain_c, Uc, pp, g0, g1, rp_s);
      for (int s = 0; s < NS; ++s) {
        const double val = (rp_s[s] - r0_s[s]) / h;
        if (s == js) {
          D[(5 + s) * NV + (5 + js)] += diag_mult * fmax(val, 0.0);
        } else {
          D[(5 + s) * NV + (5 + js)] += diag_mult * val;
        }
      }
    }
  }

  // Interior face contributions to diagonal block D
  const int pb = cf_ptr[c], pe = cf_ptr[c + 1];
  for (int p = pb; p < pe; ++p) {
    const int fi = cf_face[p];
    const int a = f_own[fi], b = f_nb[fi];
    if (b < 0) continue;
    const int other = (a == c) ? b : a;
    const double sgn = cf_sign[p];
    const double nx = sgn * f_nx[fi], ny = sgn * f_ny[fi], nz = sgn * f_nz[fi];
    const double area = f_area[fi];
    double vgx, vgy, vgz;
    mrf_vel_j(mrf_on, ox, oy, oz, r0x, r0y, r0z, f_fx[fi], f_fy[fi], f_fz[fi], vgx, vgy, vgz);
    const double inv_d = 1.0 / fmax(f_do[fi] + f_dn[fi], 1.0e-30);
    const double muf = 0.5 * (muc + mu_eff[other]);
    const double kaf = 0.5 * (kac + kappa_eff[other]);
    const double rb = prim[0 * nc + other], ub_v = prim[1 * nc + other],
                 vb_v = prim[2 * nc + other], wb_v = prim[3 * nc + other],
                 pb_v = prim[4 * nc + other], Tb_v = prim[5 * nc + other];
    double Ub[5];
    prim_to_cons_j(rb, ub_v, vb_v, wb_v, pb_v, gamma, Ub);
    double D5[25];
    interior_jac_col_d(gamma, R, flux_kind, enable_visc, false, Uc, Ub, rc, ac, pc, nx, ny, nz,
                       area, vgx, vgy, vgz, inv_d, muf, kaf, diag_mult, D5, false);
    for (int i = 0; i < 5; ++i) {
      for (int j = 0; j < 5; ++j) D[i * NV + j] += D5[i * 5 + j];
    }
    if (enable_visc) {
      const double du = (ub_v - uc) * inv_d, dv = (vb_v - vc) * inv_d, dw = (wb_v - wc) * inv_d,
                   dT = (Tb_v - Tc) * inv_d;
      const double uf = 0.5 * (uc + ub_v), vf = 0.5 * (vc + vb_v), wf = 0.5 * (wc + wb_v);
      for (int s = 0; s < NS; ++s) {
        if (dmut_c[s] == 0.0 && dkap_c[s] == 0.0) continue;
        double df[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
        thin_layer_visc_sub_j(nx, ny, nz, area, du, dv, dw, dT, uf, vf, wf, 0.5 * dmut_c[s],
                              0.5 * dkap_c[s], df);
        for (int i = 0; i < 5; ++i) D[i * NV + (5 + s)] += diag_mult * df[i];
      }
    }
    // Turbulence face flux wrt cell c (U[0..4] and phi[0..NS-1])
    double phib[2] = {0.0, 0.0};
    for (int s = 0; s < NS; ++s) phib[s] = phi[s * nc + other];
    const double db_w = fmax(wall_dist[other], 1.0e-30);
    double vort_b = 0.0;
    if (turb_kind == 2) {
      const double gub[3] = {grad_visc[0 * nc + other], grad_visc[1 * nc + other],
                             grad_visc[2 * nc + other]};
      const double gvb[3] = {grad_visc[3 * nc + other], grad_visc[4 * nc + other],
                             grad_visc[5 * nc + other]};
      const double gwb[3] = {grad_visc[6 * nc + other], grad_visc[7 * nc + other],
                             grad_visc[8 * nc + other]};
      const double wxb = gwb[1] - gvb[2], wyb = gub[2] - gwb[0], wzb = gvb[0] - gub[1];
      vort_b = sqrt(wxb * wxb + wyb * wyb + wzb * wzb);
    }
    double f0_t[2];
    turb_face_flux_j(turb_kind, sa_neg, sst_use_log_omega, gamma, R, Uc, Ub, phic, phib, muc_mol,
                     mu_mol[other], dc, db_w, vort_c, vort_b, nx, ny, nz, area, inv_d, f0_t);
    for (int j = 0; j < 5; ++j) {
      const double h = fd_step_j(j, Uc, rc, ac, pc);
      double Up[5];
      for (int m = 0; m < 5; ++m) Up[m] = Uc[m];
      Up[j] += h;
      double fp_t[2];
      turb_face_flux_j(turb_kind, sa_neg, sst_use_log_omega, gamma, R, Up, Ub, phic, phib, muc_mol,
                       mu_mol[other], dc, db_w, vort_c, vort_b, nx, ny, nz, area, inv_d, fp_t);
      for (int s = 0; s < NS; ++s) {
        D[(5 + s) * NV + j] += diag_mult * (fp_t[s] - f0_t[s]) / h;
      }
    }
    for (int js = 0; js < NS; ++js) {
      const double h = 1.0e-7 * fmax(fabs(phic[js]), 1.0e-6);
      double pp[2] = {phic[0], phic[1]};
      pp[js] += h;
      double fp_t[2];
      turb_face_flux_j(turb_kind, sa_neg, sst_use_log_omega, gamma, R, Uc, Ub, pp, phib, muc_mol,
                       mu_mol[other], dc, db_w, vort_c, vort_b, nx, ny, nz, area, inv_d, fp_t);
      for (int s = 0; s < NS; ++s) {
        D[(5 + s) * NV + (5 + js)] += diag_mult * (fp_t[s] - f0_t[s]) / h;
      }
    }
  }
  for (int q = 0; q < NN; ++q) d_diag[NN * c + q] = D[q];

  auto build_edge_blk = [&](int fi, int nb, double sgn, double out_blk[NN]) {
    for (int q = 0; q < NN; ++q) out_blk[q] = 0.0;
    if (fi < 0 || nb < 0) return;
    const double nx = sgn * f_nx[fi], ny = sgn * f_ny[fi], nz = sgn * f_nz[fi];
    const double area = f_area[fi];
    double vgx, vgy, vgz;
    mrf_vel_j(mrf_on, ox, oy, oz, r0x, r0y, r0z, f_fx[fi], f_fy[fi], f_fz[fi], vgx, vgy, vgz);
    const double d_tot = (f_nb[fi] >= 0) ? (f_do[fi] + f_dn[fi]) : (2.0 * f_do[fi]);
    const double inv_d = 1.0 / fmax(d_tot, 1.0e-30);
    const double muf = 0.5 * (muc + mu_eff[nb]);
    const double kaf = 0.5 * (kac + kappa_eff[nb]);
    const double rb = prim[0 * nc + nb], ub_v = prim[1 * nc + nb], vb_v = prim[2 * nc + nb],
                 wb_v = prim[3 * nc + nb], pb_v = prim[4 * nc + nb], Tb_v = prim[5 * nc + nb],
                 ab_v = prim[6 * nc + nb];
    double Ub[5];
    prim_to_cons_j(rb, ub_v, vb_v, wb_v, pb_v, gamma, Ub);
    double T5[25];
    interior_jac_col_d(gamma, R, flux_kind, enable_visc, true, Uc, Ub, rb, ab_v, pb_v, nx, ny, nz,
                       area, vgx, vgy, vgz, inv_d, muf, kaf, 1.0, T5, false);
    for (int i = 0; i < 5; ++i) {
      for (int j = 0; j < 5; ++j) out_blk[i * NV + j] = T5[i * 5 + j];
    }
    const double db_w = fmax(wall_dist[nb], 1.0e-30);
    double phib[2] = {0.0, 0.0};
    for (int s = 0; s < NS; ++s) phib[s] = phi[s * nc + nb];
    double vort_b = 0.0;
    if (turb_kind == 2) {
      const double gub[3] = {grad_visc[0 * nc + nb], grad_visc[1 * nc + nb], grad_visc[2 * nc + nb]};
      const double gvb[3] = {grad_visc[3 * nc + nb], grad_visc[4 * nc + nb], grad_visc[5 * nc + nb]};
      const double gwb[3] = {grad_visc[6 * nc + nb], grad_visc[7 * nc + nb], grad_visc[8 * nc + nb]};
      const double wxb = gwb[1] - gvb[2], wyb = gub[2] - gwb[0], wzb = gvb[0] - gub[1];
      vort_b = sqrt(wxb * wxb + wyb * wyb + wzb * wzb);
    }
    if (enable_visc) {
      double dmut_b[2], dkap_b[2];
      compute_dmut_dphi_j(turb_kind, sst_use_log_omega, gamma, R, cp_over_prt, rb, mu_mol[nb], db_w,
                          vort_b, phib, dmut_b, dkap_b);
      const double du = (ub_v - uc) * inv_d, dv = (vb_v - vc) * inv_d, dw = (wb_v - wc) * inv_d,
                   dT = (Tb_v - Tc) * inv_d;
      const double uf = 0.5 * (uc + ub_v), vf = 0.5 * (vc + vb_v), wf = 0.5 * (wc + wb_v);
      for (int s = 0; s < NS; ++s) {
        if (dmut_b[s] == 0.0 && dkap_b[s] == 0.0) continue;
        double df[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
        thin_layer_visc_sub_j(nx, ny, nz, area, du, dv, dw, dT, uf, vf, wf, 0.5 * dmut_b[s],
                              0.5 * dkap_b[s], df);
        for (int i = 0; i < 5; ++i) out_blk[i * NV + (5 + s)] = df[i];
      }
    }
    double f0_t[2];
    turb_face_flux_j(turb_kind, sa_neg, sst_use_log_omega, gamma, R, Uc, Ub, phic, phib, muc_mol,
                     mu_mol[nb], dc, db_w, vort_c, vort_b, nx, ny, nz, area, inv_d, f0_t);
    for (int j = 0; j < 5; ++j) {
      const double h = fd_step_j(j, Ub, rb, ab_v, pb_v);
      double Up[5];
      for (int m = 0; m < 5; ++m) Up[m] = Ub[m];
      Up[j] += h;
      double fp_t[2];
      turb_face_flux_j(turb_kind, sa_neg, sst_use_log_omega, gamma, R, Uc, Up, phic, phib, muc_mol,
                       mu_mol[nb], dc, db_w, vort_c, vort_b, nx, ny, nz, area, inv_d, fp_t);
      for (int s = 0; s < NS; ++s) out_blk[(5 + s) * NV + j] = (fp_t[s] - f0_t[s]) / h;
    }
    for (int js = 0; js < NS; ++js) {
      const double h = 1.0e-7 * fmax(fabs(phib[js]), 1.0e-6);
      double pp[2] = {phib[0], phib[1]};
      pp[js] += h;
      double fp_t[2];
      turb_face_flux_j(turb_kind, sa_neg, sst_use_log_omega, gamma, R, Uc, Ub, phic, pp, muc_mol,
                       mu_mol[nb], dc, db_w, vort_c, vort_b, nx, ny, nz, area, inv_d, fp_t);
      for (int s = 0; s < NS; ++s) out_blk[(5 + s) * NV + (5 + js)] = (fp_t[s] - f0_t[s]) / h;
    }
  };

  double Ly[NN], Uy[NN];
  build_edge_blk(ym_f[c], ym_nb[c], ym_s[c], Ly);
  build_edge_blk(yp_f[c], yp_nb[c], yp_s[c], Uy);
  for (int q = 0; q < NN; ++q) {
    d_Ly[NN * c + q] = Ly[q];
    d_Uy[NN * c + q] = Uy[q];
  }
  for (int p = off_ptr[c]; p < off_ptr[c + 1]; ++p) {
    double T[NN];
    build_edge_blk(off_f[p], off_nb[p], off_s[p], T);
    for (int q = 0; q < NN; ++q) d_off_blk[NN * p + q] = T[q];
  }
}


}  // namespace

void launch_line_sgs_coupled_interior(
    int nv, const DeviceMesh& dmesh, int turb_kind, bool sa_neg, bool sa_use_ft2,
    bool sst_use_log_omega, double gamma, double R, const LineSgsConfig& cfg,
    const double* d_prim, const double* d_mu_mol, const double* d_mu_eff,
    const double* d_kappa_eff, const double* d_grad_visc, const double* d_phi,
    const double* d_turb_grad_phi, const double* d_dt, double ptc_diag, int flux_kind,
    bool enable_visc, double phys_diag, RotatingFrame mrf,
    double* d_diag, double* d_L_y, double* d_U, double* d_off_blk) {
  const int nc = dmesh.n_cells;
  const bool mrf_on = mrf.enabled();
  const double ox = mrf.omega[0], oy = mrf.omega[1], oz = mrf.omega[2];
  const double r0x = mrf.origin[0], r0y = mrf.origin[1], r0z = mrf.origin[2];
  auto dispatch = [&]<int NV>() {
    k_build_coupled_blocks_d<NV><<<grid_for(nc), kBlock>>>(
        nc, turb_kind, sa_neg, sa_use_ft2, sst_use_log_omega, gamma, R, flux_kind, enable_visc,
        cfg.diag_mult, ptc_diag, phys_diag, mrf_on, ox, oy, oz, r0x, r0y, r0z,
        dmesh.d_cf_ptr, dmesh.d_cf_face, dmesh.d_cf_sign,
        dmesh.d_face_owner, dmesh.d_face_neighbour, dmesh.d_face_nx, dmesh.d_face_ny,
        dmesh.d_face_nz, dmesh.d_face_area, dmesh.d_face_fx, dmesh.d_face_fy, dmesh.d_face_fz,
        dmesh.d_face_d_owner, dmesh.d_face_d_neighbour,
        dmesh.d_cell_vol, dmesh.d_wall_dist, d_prim, d_mu_mol, d_mu_eff, d_kappa_eff,
        d_grad_visc, d_phi, d_turb_grad_phi, d_dt, dmesh.d_y_minus_face, dmesh.d_y_minus_nb,
        dmesh.d_y_minus_sign, dmesh.d_y_plus_face, dmesh.d_y_plus_nb, dmesh.d_y_plus_sign,
        dmesh.d_off_ptr, dmesh.d_off_face, dmesh.d_off_nb, dmesh.d_off_sign, d_diag, d_L_y,
        d_U, d_off_blk);
  };
  if (nv == 6) dispatch.template operator()<6>();
  else dispatch.template operator()<7>();
}

}  // namespace rans::cuda::detail
