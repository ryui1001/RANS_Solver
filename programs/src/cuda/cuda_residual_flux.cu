// ============================================================================
// ① 役割 (Role):
//    GPU 残差評価器の内面・周期面（並進/回転）非粘性＋粘性流束カーネルを実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - detail::launch_residual_interior_periodic()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include "cuda_residual_common.cuh"

namespace rans::cuda::detail {
namespace {

__global__ void k_interior_faces(int nf_int, int nc, int nf_tot, double gamma, double cv,
                                 int flux_kind, bool first_order, double kappa, bool enable_visc,
                                 bool mrf_on, double ox, double oy, double oz,
                                 double r0x, double r0y, double r0z,
                                 const int* __restrict__ f_own, const int* __restrict__ f_nb,
                                 const double* __restrict__ f_nx, const double* __restrict__ f_ny,
                                 const double* __restrict__ f_nz, const double* __restrict__ f_area,
                                 const double* __restrict__ f_fx, const double* __restrict__ f_fy,
                                 const double* __restrict__ f_fz,
                                 const double* __restrict__ f_do, const double* __restrict__ f_dn,
                                 const double* __restrict__ cx, const double* __restrict__ cy,
                                 const double* __restrict__ cz,
                                 const double* __restrict__ prim,
                                 const double* __restrict__ grad_muscl,
                                 const double* __restrict__ phi,
                                 const double* __restrict__ grad_visc,
                                 const double* __restrict__ mu_eff,
                                 const double* __restrict__ kappa_eff,
                                 double* __restrict__ face_flux,
                                 double* __restrict__ face_sr) {
  const int fi = blockIdx.x * blockDim.x + threadIdx.x;
  if (fi >= nf_int) return;
  const int a = f_own[fi];
  const int b = f_nb[fi];
  const double nx = f_nx[fi], ny = f_ny[fi], nz = f_nz[fi], area = f_area[fi];

  double wL[5], wR[5];
  if (first_order) {
    for (int m = 0; m < 5; ++m) {
      wL[m] = prim[m * nc + a];
      wR[m] = prim[m * nc + b];
    }
  } else {
    const double omk = 1.0 - kappa;
    const double hk = 0.5 * kappa;
    const double rLx = f_fx[fi] - cx[a], rLy = f_fy[fi] - cy[a], rLz = f_fz[fi] - cz[a];
    const double rRx = f_fx[fi] - cx[b], rRy = f_fy[fi] - cy[b], rRz = f_fz[fi] - cz[b];
    for (int m = 0; m < 5; ++m) {
      const double qa = prim[m * nc + a];
      const double qb = prim[m * nc + b];
      const double gL = grad_muscl[(3 * m + 0) * nc + a] * rLx +
                        grad_muscl[(3 * m + 1) * nc + a] * rLy +
                        grad_muscl[(3 * m + 2) * nc + a] * rLz;
      const double gR = grad_muscl[(3 * m + 0) * nc + b] * rRx +
                        grad_muscl[(3 * m + 1) * nc + b] * rRy +
                        grad_muscl[(3 * m + 2) * nc + b] * rRz;
      wL[m] = qa + phi[m * nc + a] * (omk * gL + hk * (qb - qa));
      wR[m] = qb + phi[m * nc + b] * (omk * gR + hk * (qa - qb));
    }
  }

  double vgx, vgy, vgz;
  mrf_vel_d(mrf_on, ox, oy, oz, r0x, r0y, r0z, f_fx[fi], f_fy[fi], f_fz[fi], vgx, vgy, vgz);
  double finv[5], sr = 0.0;
  slau_flux_d(gamma, flux_kind, wL[0], wL[1], wL[2], wL[3], wL[4],
              wR[0], wR[1], wR[2], wR[3], wR[4], nx, ny, nz, area, vgx, vgy, vgz, finv, sr);

  if (enable_visc) {
    const double ex = cx[b] - cx[a], ey = cy[b] - cy[a], ez = cz[b] - cz[a];
    double gu[3], gv[3], gw[3], gT[3];
    alpha_damping_grad_d(grad_visc[0 * nc + a], grad_visc[1 * nc + a], grad_visc[2 * nc + a],
                         grad_visc[0 * nc + b], grad_visc[1 * nc + b], grad_visc[2 * nc + b],
                         prim[1 * nc + a], prim[1 * nc + b], ex, ey, ez, nx, ny, nz, gu[0], gu[1], gu[2]);
    alpha_damping_grad_d(grad_visc[3 * nc + a], grad_visc[4 * nc + a], grad_visc[5 * nc + a],
                         grad_visc[3 * nc + b], grad_visc[4 * nc + b], grad_visc[5 * nc + b],
                         prim[2 * nc + a], prim[2 * nc + b], ex, ey, ez, nx, ny, nz, gv[0], gv[1], gv[2]);
    alpha_damping_grad_d(grad_visc[6 * nc + a], grad_visc[7 * nc + a], grad_visc[8 * nc + a],
                         grad_visc[6 * nc + b], grad_visc[7 * nc + b], grad_visc[8 * nc + b],
                         prim[3 * nc + a], prim[3 * nc + b], ex, ey, ez, nx, ny, nz, gw[0], gw[1], gw[2]);
    alpha_damping_grad_d(grad_visc[9 * nc + a], grad_visc[10 * nc + a], grad_visc[11 * nc + a],
                         grad_visc[9 * nc + b], grad_visc[10 * nc + b], grad_visc[11 * nc + b],
                         prim[5 * nc + a], prim[5 * nc + b], ex, ey, ez, nx, ny, nz, gT[0], gT[1], gT[2]);
    const double uf = 0.5 * (prim[1 * nc + a] + prim[1 * nc + b]);
    const double vf = 0.5 * (prim[2 * nc + a] + prim[2 * nc + b]);
    const double wf = 0.5 * (prim[3 * nc + a] + prim[3 * nc + b]);
    const double muf = 0.5 * (mu_eff[a] + mu_eff[b]);
    const double kaf = 0.5 * (kappa_eff[a] + kappa_eff[b]);
    double fv[5];
    viscous_flux_d(nx, ny, nz, area, gu, gv, gw, gT, uf, vf, wf, muf, kaf, fv);
    for (int m = 0; m < 5; ++m) finv[m] -= fv[m];
    const double rhof = 0.5 * (prim[0 * nc + a] + prim[0 * nc + b]);
    const double nueff = fmax((4.0 / 3.0) * muf / rhof, kaf / (rhof * cv));
    sr += 2.0 * nueff * area / (f_do[fi] + f_dn[fi]);
  }

  for (int m = 0; m < 5; ++m) face_flux[m * nf_tot + fi] = finv[m];
  face_sr[fi] = sr;
}

__global__ void k_periodic_faces(int n_per, int nc, int nf_tot, double gamma, double cv,
                                 int flux_kind, bool first_order, double kappa, bool enable_visc,
                                 bool mrf_on, double ox, double oy, double oz,
                                 double r0x, double r0y, double r0z,
                                 const int* __restrict__ p_fa, const int* __restrict__ p_fb,
                                 const int* __restrict__ p_ca, const int* __restrict__ p_cb,
                                 const double* __restrict__ p_rot,
                                 const int* __restrict__ p_is_rot,
                                 const double* __restrict__ f_nx, const double* __restrict__ f_ny,
                                 const double* __restrict__ f_nz, const double* __restrict__ f_area,
                                 const double* __restrict__ f_fx, const double* __restrict__ f_fy,
                                 const double* __restrict__ f_fz, const double* __restrict__ f_do,
                                 const double* __restrict__ cx, const double* __restrict__ cy,
                                 const double* __restrict__ cz,
                                 const double* __restrict__ prim,
                                 const double* __restrict__ grad_muscl,
                                 const double* __restrict__ phi,
                                 const double* __restrict__ grad_visc,
                                 const double* __restrict__ mu_eff,
                                 const double* __restrict__ kappa_eff,
                                 double* __restrict__ face_flux,
                                 double* __restrict__ face_sr) {
  const int pi = blockIdx.x * blockDim.x + threadIdx.x;
  if (pi >= n_per) return;
  const int fa = p_fa[pi], fb = p_fb[pi], a = p_ca[pi], b = p_cb[pi];
  const bool is_rot = (p_is_rot[pi] != 0);
  const double* R = &p_rot[9 * pi];
  const double nx = f_nx[fa], ny = f_ny[fa], nz = f_nz[fa], area = f_area[fa];

  const double ua = prim[1 * nc + a], va = prim[2 * nc + a], wa = prim[3 * nc + a];
  const double ub = prim[1 * nc + b], vb = prim[2 * nc + b], wb = prim[3 * nc + b];
  double ub_a = ub, vb_a = vb, wb_a = wb;
  double ua_b = ua, va_b = va, wa_b = wa;
  if (is_rot) {
    ub_a = R[0] * ub + R[3] * vb + R[6] * wb;
    vb_a = R[1] * ub + R[4] * vb + R[7] * wb;
    wb_a = R[2] * ub + R[5] * vb + R[8] * wb;
    ua_b = R[0] * ua + R[1] * va + R[2] * wa;
    va_b = R[3] * ua + R[4] * va + R[5] * wa;
    wa_b = R[6] * ua + R[7] * va + R[8] * wa;
  }

  double wL[5], wR[5];
  if (first_order) {
    wL[0] = prim[0 * nc + a]; wL[1] = ua;   wL[2] = va;   wL[3] = wa;   wL[4] = prim[4 * nc + a];
    wR[0] = prim[0 * nc + b]; wR[1] = ub_a; wR[2] = vb_a; wR[3] = wb_a; wR[4] = prim[4 * nc + b];
  } else {
    const double omk = 1.0 - kappa, hk = 0.5 * kappa;
    const double rLx = f_fx[fa] - cx[a], rLy = f_fy[fa] - cy[a], rLz = f_fz[fa] - cz[a];
    const double rRx = f_fx[fb] - cx[b], rRy = f_fy[fb] - cy[b], rRz = f_fz[fb] - cz[b];
    const double qa_v[5] = {prim[0 * nc + a], ua, va, wa, prim[4 * nc + a]};
    const double qb_v[5] = {prim[0 * nc + b], ub, vb, wb, prim[4 * nc + b]};
    const double qb_at_a[5] = {qb_v[0], ub_a, vb_a, wb_a, qb_v[4]};
    const double qa_at_b[5] = {qa_v[0], ua_b, va_b, wa_b, qa_v[4]};
    for (int m = 0; m < 5; ++m) {
      const double gL = grad_muscl[(3 * m + 0) * nc + a] * rLx +
                        grad_muscl[(3 * m + 1) * nc + a] * rLy +
                        grad_muscl[(3 * m + 2) * nc + a] * rLz;
      const double gR = grad_muscl[(3 * m + 0) * nc + b] * rRx +
                        grad_muscl[(3 * m + 1) * nc + b] * rRy +
                        grad_muscl[(3 * m + 2) * nc + b] * rRz;
      wL[m] = qa_v[m] + phi[m * nc + a] * (omk * gL + hk * (qb_at_a[m] - qa_v[m]));
      wR[m] = qb_v[m] + phi[m * nc + b] * (omk * gR + hk * (qa_at_b[m] - qb_v[m]));
    }
    if (is_rot) {
      const double u0 = wR[1], v0 = wR[2], w0 = wR[3];
      wR[1] = R[0] * u0 + R[3] * v0 + R[6] * w0;
      wR[2] = R[1] * u0 + R[4] * v0 + R[7] * w0;
      wR[3] = R[2] * u0 + R[5] * v0 + R[8] * w0;
    }
  }
  double vgx, vgy, vgz;
  mrf_vel_d(mrf_on, ox, oy, oz, r0x, r0y, r0z, f_fx[fa], f_fy[fa], f_fz[fa], vgx, vgy, vgz);
  double finv[5], sr = 0.0;
  slau_flux_d(gamma, flux_kind, wL[0], wL[1], wL[2], wL[3], wL[4],
              wR[0], wR[1], wR[2], wR[3], wR[4], nx, ny, nz, area, vgx, vgy, vgz, finv, sr);
  if (enable_visc && a != b) {
    const double rbx = cx[b] - f_fx[fb], rby = cy[b] - f_fy[fb], rbz = cz[b] - f_fz[fb];
    double rbx_a = rbx, rby_a = rby, rbz_a = rbz;
    double gub[3] = {grad_visc[0 * nc + b], grad_visc[1 * nc + b], grad_visc[2 * nc + b]};
    double gvb[3] = {grad_visc[3 * nc + b], grad_visc[4 * nc + b], grad_visc[5 * nc + b]};
    double gwb[3] = {grad_visc[6 * nc + b], grad_visc[7 * nc + b], grad_visc[8 * nc + b]};
    double gTb[3] = {grad_visc[9 * nc + b], grad_visc[10 * nc + b], grad_visc[11 * nc + b]};
    if (is_rot) {
      rbx_a = R[0] * rbx + R[3] * rby + R[6] * rbz;
      rby_a = R[1] * rbx + R[4] * rby + R[7] * rbz;
      rbz_a = R[2] * rbx + R[5] * rby + R[8] * rbz;
      const double gT0 = gTb[0], gT1 = gTb[1], gT2 = gTb[2];
      gTb[0] = R[0] * gT0 + R[3] * gT1 + R[6] * gT2;
      gTb[1] = R[1] * gT0 + R[4] * gT1 + R[7] * gT2;
      gTb[2] = R[2] * gT0 + R[5] * gT1 + R[8] * gT2;
      const double Gb[3][3] = {{gub[0], gub[1], gub[2]},
                               {gvb[0], gvb[1], gvb[2]},
                               {gwb[0], gwb[1], gwb[2]}};
      double T[3][3];
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          T[i][j] = Gb[i][0] * R[0 * 3 + j] + Gb[i][1] * R[1 * 3 + j] + Gb[i][2] * R[2 * 3 + j];
      for (int j = 0; j < 3; ++j) {
        gub[j] = R[0] * T[0][j] + R[3] * T[1][j] + R[6] * T[2][j];
        gvb[j] = R[1] * T[0][j] + R[4] * T[1][j] + R[7] * T[2][j];
        gwb[j] = R[2] * T[0][j] + R[5] * T[1][j] + R[8] * T[2][j];
      }
    }
    const double ex = (f_fx[fa] - cx[a]) + rbx_a;
    const double ey = (f_fy[fa] - cy[a]) + rby_a;
    const double ez = (f_fz[fa] - cz[a]) + rbz_a;
    double gu[3], gv[3], gw[3], gT[3];
    alpha_damping_grad_d(grad_visc[0 * nc + a], grad_visc[1 * nc + a], grad_visc[2 * nc + a],
                         gub[0], gub[1], gub[2],
                         ua, ub_a, ex, ey, ez, nx, ny, nz, gu[0], gu[1], gu[2]);
    alpha_damping_grad_d(grad_visc[3 * nc + a], grad_visc[4 * nc + a], grad_visc[5 * nc + a],
                         gvb[0], gvb[1], gvb[2],
                         va, vb_a, ex, ey, ez, nx, ny, nz, gv[0], gv[1], gv[2]);
    alpha_damping_grad_d(grad_visc[6 * nc + a], grad_visc[7 * nc + a], grad_visc[8 * nc + a],
                         gwb[0], gwb[1], gwb[2],
                         wa, wb_a, ex, ey, ez, nx, ny, nz, gw[0], gw[1], gw[2]);
    alpha_damping_grad_d(grad_visc[9 * nc + a], grad_visc[10 * nc + a], grad_visc[11 * nc + a],
                         gTb[0], gTb[1], gTb[2],
                         prim[5 * nc + a], prim[5 * nc + b], ex, ey, ez, nx, ny, nz, gT[0], gT[1], gT[2]);
    const double uf = 0.5 * (ua + ub_a);
    const double vf = 0.5 * (va + vb_a);
    const double wf = 0.5 * (wa + wb_a);
    const double muf = 0.5 * (mu_eff[a] + mu_eff[b]);
    const double kaf = 0.5 * (kappa_eff[a] + kappa_eff[b]);
    double fv[5];
    viscous_flux_d(nx, ny, nz, area, gu, gv, gw, gT, uf, vf, wf, muf, kaf, fv);
    for (int m = 0; m < 5; ++m) finv[m] -= fv[m];
    const double rhof = 0.5 * (prim[0 * nc + a] + prim[0 * nc + b]);
    const double nueff = fmax((4.0 / 3.0) * muf / rhof, kaf / (rhof * cv));
    sr += 2.0 * nueff * area / (f_do[fa] + f_do[fb]);
  }
  for (int m = 0; m < 5; ++m) face_flux[m * nf_tot + fa] = finv[m];
  face_flux[0 * nf_tot + fb] = -finv[0];
  if (is_rot) {
    face_flux[1 * nf_tot + fb] = -(R[0] * finv[1] + R[1] * finv[2] + R[2] * finv[3]);
    face_flux[2 * nf_tot + fb] = -(R[3] * finv[1] + R[4] * finv[2] + R[5] * finv[3]);
    face_flux[3 * nf_tot + fb] = -(R[6] * finv[1] + R[7] * finv[2] + R[8] * finv[3]);
  } else {
    face_flux[1 * nf_tot + fb] = -finv[1];
    face_flux[2 * nf_tot + fb] = -finv[2];
    face_flux[3 * nf_tot + fb] = -finv[3];
  }
  face_flux[4 * nf_tot + fb] = -finv[4];
  face_sr[fa] = sr;
  face_sr[fb] = sr;
}


}  // namespace

void launch_residual_interior_periodic(const DeviceMesh& dm, const ResidualConfig& cfg,
                                       const double* d_prim, const double* d_mu_eff,
                                       const double* d_kappa_eff, const double* d_grad_muscl,
                                       const double* d_grad_visc, const double* d_phi,
                                       double* d_face_flux, double* d_face_sr) {
  const int nc = dm.n_cells, nf = dm.n_faces;
  const double cv = cfg.R / (cfg.gamma - 1.0);
  const bool mrf_on = cfg.mrf.enabled();
  const double ox = cfg.mrf.omega[0], oy = cfg.mrf.omega[1], oz = cfg.mrf.omega[2];
  const double r0x = cfg.mrf.origin[0], r0y = cfg.mrf.origin[1], r0z = cfg.mrf.origin[2];

  if (dm.n_interior_faces > 0) {
    k_interior_faces<<<res_grid(dm.n_interior_faces), kResBlock>>>(
        dm.n_interior_faces, nc, nf, cfg.gamma, cv, static_cast<int>(cfg.flux), cfg.first_order,
        cfg.muscl_kappa, cfg.enable_viscous, mrf_on, ox, oy, oz, r0x, r0y, r0z,
        dm.d_face_owner, dm.d_face_neighbour, dm.d_face_nx, dm.d_face_ny, dm.d_face_nz,
        dm.d_face_area, dm.d_face_fx, dm.d_face_fy, dm.d_face_fz, dm.d_face_d_owner,
        dm.d_face_d_neighbour, dm.d_cell_cx, dm.d_cell_cy, dm.d_cell_cz,
        d_prim, d_grad_muscl, d_phi, d_grad_visc, d_mu_eff, d_kappa_eff, d_face_flux, d_face_sr);
  }
  if (dm.n_periodic_pairs > 0) {
    k_periodic_faces<<<res_grid(dm.n_periodic_pairs), kResBlock>>>(
        dm.n_periodic_pairs, nc, nf, cfg.gamma, cv, static_cast<int>(cfg.flux), cfg.first_order,
        cfg.muscl_kappa, cfg.enable_viscous, mrf_on, ox, oy, oz, r0x, r0y, r0z,
        dm.d_per_face_a, dm.d_per_face_b, dm.d_per_cell_a, dm.d_per_cell_b,
        dm.d_per_rot, dm.d_per_is_rot,
        dm.d_face_nx, dm.d_face_ny, dm.d_face_nz, dm.d_face_area, dm.d_face_fx, dm.d_face_fy,
        dm.d_face_fz, dm.d_face_d_owner, dm.d_cell_cx, dm.d_cell_cy, dm.d_cell_cz,
        d_prim, d_grad_muscl, d_phi, d_grad_visc, d_mu_eff, d_kappa_eff, d_face_flux, d_face_sr);
  }
}

}  // namespace rans::cuda::detail
