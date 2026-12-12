// ============================================================================
// ① 役割 (Role):
//    CudaLineSgsPreconditioner の 5x5 平均流ブロック組立・境界/周期対角・
//    Block-Thomas LU 分解およびマルチカラー前後進スイープの CUDA カーネルを実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::cuda::detail::launch_line_sgs_mean_build()
//    - rans::cuda::detail::launch_line_sgs_factorize()
//    - rans::cuda::detail::launch_line_sgs_apply()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include "cuda_line_sgs_common.cuh"

namespace rans::cuda::detail {
namespace {

__global__ void k_build_blocks_d(int nc, double gamma, double R, int flux_kind, bool enable_visc,
                                 double diag_mult, double ptc_diag, double phys_diag,
                                 bool mrf_on, double ox, double oy, double oz,
                                 double r0x, double r0y, double r0z,
                                 const int* __restrict__ cf_ptr, const int* __restrict__ cf_face,
                                 const double* __restrict__ cf_sign,
                                 const int* __restrict__ f_own, const int* __restrict__ f_nb,
                                 const double* __restrict__ f_nx, const double* __restrict__ f_ny,
                                 const double* __restrict__ f_nz, const double* __restrict__ f_area,
                                 const double* __restrict__ f_fx, const double* __restrict__ f_fy,
                                 const double* __restrict__ f_fz,
                                 const double* __restrict__ f_do, const double* __restrict__ f_dn,
                                 const double* __restrict__ cell_vol,
                                 const double* __restrict__ prim,
                                 const double* __restrict__ mu_eff,
                                 const double* __restrict__ kappa_eff,
                                 const double* __restrict__ dt,
                                 const int* __restrict__ ym_f, const int* __restrict__ ym_nb,
                                 const double* __restrict__ ym_s,
                                 const int* __restrict__ yp_f, const int* __restrict__ yp_nb,
                                 const double* __restrict__ yp_s,
                                 const int* __restrict__ off_ptr, const int* __restrict__ off_f,
                                 const int* __restrict__ off_nb, const double* __restrict__ off_s,
                                 double* __restrict__ d_diag, double* __restrict__ d_Ly,
                                 double* __restrict__ d_Uy, double* __restrict__ d_off_blk) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double rc = prim[0 * nc + c];
  const double uc = prim[1 * nc + c];
  const double vc = prim[2 * nc + c];
  const double wc = prim[3 * nc + c];
  const double pc = prim[4 * nc + c];
  const double ac = prim[6 * nc + c];
  const double muc = mu_eff[c];
  const double kac = kappa_eff[c];
  double Uc[5];
  prim_to_cons_j(rc, uc, vc, wc, pc, gamma, Uc);

  double D[25];
  for (int q = 0; q < 25; ++q) D[q] = 0.0;
  const double ptc_c =
      ptc_diag * cell_vol[c] / fmax(dt[c], 1.0e-30) + phys_diag * cell_vol[c];
  for (int i = 0; i < 5; ++i) D[i * 5 + i] = ptc_c;
  if (mrf_on) {
    // Exact Jacobian of +V_c * (omega x m) w.r.t. m = (U1, U2, U3): V_c * [omega]_x
    const double vol = cell_vol[c];
    D[1 * 5 + 2] -= vol * oz;
    D[1 * 5 + 3] += vol * oy;
    D[2 * 5 + 1] += vol * oz;
    D[2 * 5 + 3] -= vol * ox;
    D[3 * 5 + 1] -= vol * oy;
    D[3 * 5 + 2] += vol * ox;
  }

  const int pb = cf_ptr[c], pe = cf_ptr[c + 1];
  for (int p = pb; p < pe; ++p) {
    const int fi = cf_face[p];
    const int a = f_own[fi], b = f_nb[fi];
    if (b < 0) continue;  // Boundary and periodic faces handled in dedicated kernels
    const int other = (a == c) ? b : a;
    const double s = cf_sign[p];
    const double nx = s * f_nx[fi], ny = s * f_ny[fi], nz = s * f_nz[fi];
    const double area = f_area[fi];
    double vgx, vgy, vgz;
    mrf_vel_j(mrf_on, ox, oy, oz, r0x, r0y, r0z, f_fx[fi], f_fy[fi], f_fz[fi], vgx, vgy, vgz);
    const double inv_d = 1.0 / fmax(f_do[fi] + f_dn[fi], 1.0e-30);
    const double muf = 0.5 * (muc + mu_eff[other]);
    const double kaf = 0.5 * (kac + kappa_eff[other]);
    double Ub[5];
    prim_to_cons_j(prim[0 * nc + other], prim[1 * nc + other], prim[2 * nc + other],
                   prim[3 * nc + other], prim[4 * nc + other], gamma, Ub);
    interior_jac_col_d(gamma, R, flux_kind, enable_visc, /*wrt_right=*/false, Uc, Ub, rc, ac, pc,
                       nx, ny, nz, area, vgx, vgy, vgz, inv_d, muf, kaf, diag_mult, D,
                       /*accumulate=*/true);
  }
  for (int q = 0; q < 25; ++q) d_diag[25 * c + q] = D[q];

  auto build_edge_blk = [&](int fi, int nb, double sgn, double out_blk[25]) {
    if (fi < 0 || nb < 0) {
      for (int q = 0; q < 25; ++q) out_blk[q] = 0.0;
      return;
    }
    const double nx = sgn * f_nx[fi], ny = sgn * f_ny[fi], nz = sgn * f_nz[fi];
    const double area = f_area[fi];
    double vgx, vgy, vgz;
    mrf_vel_j(mrf_on, ox, oy, oz, r0x, r0y, r0z, f_fx[fi], f_fy[fi], f_fz[fi], vgx, vgy, vgz);
    const double d_tot = (f_nb[fi] >= 0) ? (f_do[fi] + f_dn[fi]) : (2.0 * f_do[fi]);
    const double inv_d = 1.0 / fmax(d_tot, 1.0e-30);
    const double muf = 0.5 * (muc + mu_eff[nb]);
    const double kaf = 0.5 * (kac + kappa_eff[nb]);
    const double rb = prim[0 * nc + nb];
    const double pb_v = prim[4 * nc + nb];
    const double ab = prim[6 * nc + nb];
    double Ub[5];
    prim_to_cons_j(rb, prim[1 * nc + nb], prim[2 * nc + nb], prim[3 * nc + nb], pb_v, gamma, Ub);
    interior_jac_col_d(gamma, R, flux_kind, enable_visc, /*wrt_right=*/true, Uc, Ub, rb, ab, pb_v,
                       nx, ny, nz, area, vgx, vgy, vgz, inv_d, muf, kaf, 1.0, out_blk,
                       /*accumulate=*/false);
  };

  double Ly[25], Uy[25];
  build_edge_blk(ym_f[c], ym_nb[c], ym_s[c], Ly);
  build_edge_blk(yp_f[c], yp_nb[c], yp_s[c], Uy);
  for (int q = 0; q < 25; ++q) {
    d_Ly[25 * c + q] = Ly[q];
    d_Uy[25 * c + q] = Uy[q];
  }

  for (int p = off_ptr[c]; p < off_ptr[c + 1]; ++p) {
    double T[25];
    build_edge_blk(off_f[p], off_nb[p], off_s[p], T);
    for (int q = 0; q < 25; ++q) d_off_blk[25 * p + q] = T[q];
  }
}

__global__ void k_add_bnd_jacobian_d(int n_bf, int nc, double gamma, double R, int flux_kind,
                                     bool enable_visc, double diag_mult,
                                     bool mrf_on, double ox, double oy, double oz,
                                     double r0x, double r0y, double r0z,
                                     const int* __restrict__ bf_face,
                                     const int* __restrict__ bf_kind,
                                     const double* __restrict__ bf_p,
                                     const double* __restrict__ bf_T,
                                     const double* __restrict__ bf_u,
                                     const double* __restrict__ bf_v,
                                     const double* __restrict__ bf_w,
                                     const double* __restrict__ bf_mrf_scale,
                                     const int* __restrict__ f_own,
                                     const double* __restrict__ f_nx,
                                     const double* __restrict__ f_ny,
                                     const double* __restrict__ f_nz,
                                     const double* __restrict__ f_area,
                                     const double* __restrict__ f_fx,
                                     const double* __restrict__ f_fy,
                                     const double* __restrict__ f_fz,
                                     const double* __restrict__ f_do,
                                     const double* __restrict__ prim,
                                     const double* __restrict__ mu_eff,
                                     const double* __restrict__ kappa_eff,
                                     double* __restrict__ d_diag) {
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n_bf) return;
  const int fi = bf_face[k];
  const int own = f_own[fi];
  const double rc = prim[0 * nc + own];
  const double uc = prim[1 * nc + own];
  const double vc = prim[2 * nc + own];
  const double wc = prim[3 * nc + own];
  const double pc = prim[4 * nc + own];
  const double ac = prim[6 * nc + own];
  double Uc[5];
  prim_to_cons_j(rc, uc, vc, wc, pc, gamma, Uc);

  const int kind = bf_kind[k];
  const double nx = f_nx[fi], ny = f_ny[fi], nz = f_nz[fi], area = f_area[fi], d1 = f_do[fi];
  double vgx, vgy, vgz;
  mrf_vel_j(mrf_on, ox, oy, oz, r0x, r0y, r0z, f_fx[fi], f_fy[fi], f_fz[fi], vgx, vgy, vgz);
  const double mu = mu_eff[own], ka = kappa_eff[own];
  const double ms = bf_mrf_scale[k];
  double f0[5];
  bnd_flux_1st_j(gamma, R, flux_kind, enable_visc, kind, Uc, nx, ny, nz, area, vgx, vgy, vgz,
                 d1, mu, ka, bf_p[k], bf_T[k], bf_u[k], bf_v[k], bf_w[k], ms, f0);
  for (int j = 0; j < 5; ++j) {
    const double h = fd_step_j(j, Uc, rc, ac, pc);
    const double inv_h = diag_mult / h;
    double Up[5];
    for (int m = 0; m < 5; ++m) Up[m] = Uc[m];
    Up[j] += h;
    double fp[5];
    bnd_flux_1st_j(gamma, R, flux_kind, enable_visc, kind, Up, nx, ny, nz, area, vgx, vgy, vgz,
                   d1, mu, ka, bf_p[k], bf_T[k], bf_u[k], bf_v[k], bf_w[k], ms, fp);
    for (int i = 0; i < 5; ++i) {
      atomicAdd(&d_diag[25 * own + i * 5 + j], (fp[i] - f0[i]) * inv_h);
    }
  }
}

__global__ void k_add_periodic_diag_d(int n_per, int nc, double gamma, double R, int flux_kind,
                                      bool enable_visc, double diag_mult,
                                      bool mrf_on, double ox, double oy, double oz,
                                      double r0x, double r0y, double r0z,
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
                                      const double* __restrict__ mu_eff,
                                      const double* __restrict__ kappa_eff,
                                      double* __restrict__ d_diag) {
  const int p = blockIdx.x * blockDim.x + threadIdx.x;
  if (p >= n_per) return;
  const int fa = per_fa[p], fb = per_fb[p];
  const int ca = per_ca[p], cb = per_cb[p];
  const bool is_rot = (per_is_rot[p] != 0);
  const double* Rm = &per_rot[9 * p];
  const double ra = prim[0 * nc + ca], pa = prim[4 * nc + ca], aa = prim[6 * nc + ca];
  const double rb = prim[0 * nc + cb], pb = prim[4 * nc + cb], ab = prim[6 * nc + cb];
  const double ua = prim[1 * nc + ca], va = prim[2 * nc + ca], wa = prim[3 * nc + ca];
  const double ub = prim[1 * nc + cb], vb = prim[2 * nc + cb], wb = prim[3 * nc + cb];
  double Ua[5], Ub[5], Ub_a[5], Ua_b[5];
  prim_to_cons_j(ra, ua, va, wa, pa, gamma, Ua);
  prim_to_cons_j(rb, ub, vb, wb, pb, gamma, Ub);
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
  interior_jac_col_d(gamma, R, flux_kind, enable_visc, /*wrt_right=*/false, Ua, Ub_a, ra, aa, pa,
                     nxa, nya, nza, area, vgax, vgay, vgaz, inv_d, muf, kaf, diag_mult, Da,
                     /*accumulate=*/false);
  interior_jac_col_d(gamma, R, flux_kind, enable_visc, /*wrt_right=*/false, Ub, Ua_b, rb, ab, pb,
                     nxb, nyb, nzb, area, vgbx, vgby, vgbz, inv_d, muf, kaf, diag_mult, Db,
                     /*accumulate=*/false);
  for (int q = 0; q < 25; ++q) {
    atomicAdd(&d_diag[25 * ca + q], Da[q]);
    atomicAdd(&d_diag[25 * cb + q], Db[q]);
  }
}

template <int NV>
__global__ void k_factorize_lines_d(int n_lines, const int* __restrict__ line_ptr,
                                    const int* __restrict__ line_cells,
                                    const double* __restrict__ d_diag,
                                    const double* __restrict__ d_Ly,
                                    const double* __restrict__ d_Uy,
                                    double* __restrict__ d_B_inv,
                                    double* __restrict__ d_K) {
  const int l = blockIdx.x * blockDim.x + threadIdx.x;
  if (l >= n_lines) return;
  const int beg = line_ptr[l];
  const int end = line_ptr[l + 1];
  if (beg >= end) return;
  constexpr int NN = NV * NV;

  double prev_inv[NN];
  {
    const int c0 = line_cells[beg];
    double D0[NN];
    for (int q = 0; q < NN; ++q) D0[q] = d_diag[NN * c0 + q];
    if (!invert_nv_d<NV>(D0, prev_inv)) {
      for (int q = 0; q < NN; ++q) prev_inv[q] = 0.0;
      for (int i = 0; i < NV; ++i) prev_inv[i * NV + i] = 1.0 / fmax(fabs(D0[i * NV + i]), 1.0e-12);
    }
    for (int q = 0; q < NN; ++q) {
      d_B_inv[NN * c0 + q] = prev_inv[q];
      d_K[NN * c0 + q] = 0.0;
    }
  }
  for (int p = beg + 1; p < end; ++p) {
    const int c = line_cells[p];
    const int c_prev = line_cells[p - 1];
    double L[NN], U_prev[NN], K[NN], KU[NN], Bp[NN], cur_inv[NN];
    for (int q = 0; q < NN; ++q) {
      L[q] = d_Ly[NN * c + q];
      U_prev[q] = d_Uy[NN * c_prev + q];
      Bp[q] = d_diag[NN * c + q];
    }
    mat_nv_mul_d<NV>(L, prev_inv, K);
    mat_nv_mul_d<NV>(K, U_prev, KU);
    for (int q = 0; q < NN; ++q) Bp[q] -= KU[q];
    if (!invert_nv_d<NV>(Bp, cur_inv)) {
      for (int q = 0; q < NN; ++q) cur_inv[q] = 0.0;
      for (int i = 0; i < NV; ++i) cur_inv[i * NV + i] = 1.0 / fmax(fabs(Bp[i * NV + i]), 1.0e-12);
    }
    for (int q = 0; q < NN; ++q) {
      d_K[NN * c + q] = K[q];
      d_B_inv[NN * c + q] = cur_inv[q];
      prev_inv[q] = cur_inv[q];
    }
  }
}

template <int NV>
__global__ void k_solve_color_lines_d(int nc, int col_beg, int col_count,
                                      const int* __restrict__ color_lines,
                                      const int* __restrict__ line_ptr,
                                      const int* __restrict__ line_cells,
                                      const int* __restrict__ off_ptr,
                                      const int* __restrict__ off_nb,
                                      const double* __restrict__ d_off_blk,
                                      const double* __restrict__ d_B_inv,
                                      const double* __restrict__ d_K,
                                      const double* __restrict__ d_Uy,
                                      const double* __restrict__ rhs,
                                      double* __restrict__ sol) {
  const int tid = blockIdx.x * blockDim.x + threadIdx.x;
  if (tid >= col_count) return;
  const int l = color_lines[col_beg + tid];
  const int beg = line_ptr[l];
  const int end = line_ptr[l + 1];
  if (beg >= end) return;
  constexpr int NN = NV * NV;

  double prev_y[NV];
  for (int m = 0; m < NV; ++m) prev_y[m] = 0.0;
  for (int p = beg; p < end; ++p) {
    const int c = line_cells[p];
    double b[NV];
    for (int m = 0; m < NV; ++m) b[m] = rhs[m * nc + c];
    for (int e = off_ptr[c]; e < off_ptr[c + 1]; ++e) {
      const int nb = off_nb[e];
      double xnb[NV], prod[NV];
      for (int m = 0; m < NV; ++m) xnb[m] = sol[m * nc + nb];
      mat_nv_vec_d<NV>(&d_off_blk[NN * e], xnb, prod);
      for (int m = 0; m < NV; ++m) b[m] -= 0.5 * prod[m];
    }
    if (p > beg) {
      double Kprev[NV];
      mat_nv_vec_d<NV>(&d_K[NN * c], prev_y, Kprev);
      for (int m = 0; m < NV; ++m) b[m] -= Kprev[m];
    }
    for (int m = 0; m < NV; ++m) {
      prev_y[m] = b[m];
      sol[m * nc + c] = b[m];
    }
  }

  double next_x[NV];
  for (int m = 0; m < NV; ++m) next_x[m] = 0.0;
  for (int p = end - 1; p >= beg; --p) {
    const int c = line_cells[p];
    double y[NV];
    for (int m = 0; m < NV; ++m) y[m] = sol[m * nc + c];
    if (p + 1 < end) {
      double Ux[NV];
      mat_nv_vec_d<NV>(&d_Uy[NN * c], next_x, Ux);
      for (int m = 0; m < NV; ++m) y[m] -= Ux[m];
    }
    double x[NV];
    mat_nv_vec_d<NV>(&d_B_inv[NN * c], y, x);
    for (int m = 0; m < NV; ++m) {
      next_x[m] = x[m];
      sol[m * nc + c] = x[m];
    }
  }
}

}  // namespace

void launch_line_sgs_mean_build(
    const DeviceMesh& dmesh, double gamma, double R, const LineSgsConfig& cfg,
    const double* d_prim, const double* d_mu_eff, const double* d_kappa_eff, const double* d_dt,
    double ptc_diag, int flux_kind, bool enable_visc, double phys_diag, RotatingFrame mrf,
    double* d_diag, double* d_L_y, double* d_U, double* d_off_blk) {
  const int nc = dmesh.n_cells;
  const bool mrf_on = mrf.enabled();
  const double ox = mrf.omega[0], oy = mrf.omega[1], oz = mrf.omega[2];
  const double r0x = mrf.origin[0], r0y = mrf.origin[1], r0z = mrf.origin[2];
  k_build_blocks_d<<<grid_for(nc), kBlock>>>(
      nc, gamma, R, flux_kind, enable_visc, cfg.diag_mult, ptc_diag, phys_diag,
      mrf_on, ox, oy, oz, r0x, r0y, r0z, dmesh.d_cf_ptr,
      dmesh.d_cf_face, dmesh.d_cf_sign, dmesh.d_face_owner, dmesh.d_face_neighbour,
      dmesh.d_face_nx, dmesh.d_face_ny, dmesh.d_face_nz, dmesh.d_face_area,
      dmesh.d_face_fx, dmesh.d_face_fy, dmesh.d_face_fz,
      dmesh.d_face_d_owner, dmesh.d_face_d_neighbour, dmesh.d_cell_vol, d_prim, d_mu_eff,
      d_kappa_eff, d_dt, dmesh.d_y_minus_face, dmesh.d_y_minus_nb, dmesh.d_y_minus_sign,
      dmesh.d_y_plus_face, dmesh.d_y_plus_nb, dmesh.d_y_plus_sign, dmesh.d_off_ptr,
      dmesh.d_off_face, dmesh.d_off_nb, dmesh.d_off_sign, d_diag, d_L_y, d_U, d_off_blk);

  if (dmesh.n_bnd_faces_desc > 0) {
    k_add_bnd_jacobian_d<<<grid_for(dmesh.n_bnd_faces_desc), kBlock>>>(
        dmesh.n_bnd_faces_desc, nc, gamma, R, flux_kind, enable_visc, cfg.diag_mult,
        mrf_on, ox, oy, oz, r0x, r0y, r0z,
        dmesh.d_bf_face, dmesh.d_bf_kind, dmesh.d_bf_p, dmesh.d_bf_T, dmesh.d_bf_u,
        dmesh.d_bf_v, dmesh.d_bf_w, dmesh.d_bf_mrf_scale, dmesh.d_face_owner, dmesh.d_face_nx,
        dmesh.d_face_ny, dmesh.d_face_nz, dmesh.d_face_area, dmesh.d_face_fx, dmesh.d_face_fy,
        dmesh.d_face_fz, dmesh.d_face_d_owner, d_prim, d_mu_eff, d_kappa_eff, d_diag);
  }

  if (dmesh.n_periodic_pairs > 0) {
    k_add_periodic_diag_d<<<grid_for(dmesh.n_periodic_pairs), kBlock>>>(
        dmesh.n_periodic_pairs, nc, gamma, R, flux_kind, enable_visc, cfg.diag_mult,
        mrf_on, ox, oy, oz, r0x, r0y, r0z,
        dmesh.d_per_face_a, dmesh.d_per_face_b, dmesh.d_per_cell_a, dmesh.d_per_cell_b,
        dmesh.d_per_rot, dmesh.d_per_is_rot,
        dmesh.d_face_nx, dmesh.d_face_ny, dmesh.d_face_nz, dmesh.d_face_area,
        dmesh.d_face_fx, dmesh.d_face_fy, dmesh.d_face_fz,
        dmesh.d_face_d_owner, d_prim, d_mu_eff, d_kappa_eff, d_diag);
  }
}

void launch_line_sgs_factorize(int nv, const DeviceMesh& dmesh, const double* d_diag,
                               const double* d_L_y, const double* d_U, double* d_B_inv,
                               double* d_K) {
  if (dmesh.n_lines <= 0) return;
  auto dispatch = [&]<int NV>() {
    k_factorize_lines_d<NV><<<grid_for(dmesh.n_lines), kBlock>>>(
        dmesh.n_lines, dmesh.d_line_ptr, dmesh.d_line_cells, d_diag, d_L_y, d_U, d_B_inv, d_K);
  };
  if (nv == 5) dispatch.template operator()<5>();
  else if (nv == 6) dispatch.template operator()<6>();
  else dispatch.template operator()<7>();
}

void launch_line_sgs_apply(int nv, const DeviceMesh& dmesh, const LineSgsConfig& cfg,
                           const double* d_off_blk, const double* d_B_inv, const double* d_K,
                           const double* d_U, const double* d_rhs_fp64, double* d_work,
                           double* d_sol_fp64) {
  const int nc = dmesh.n_cells;
  const std::size_t n_tot = static_cast<std::size_t>(nv) * static_cast<std::size_t>(nc);
  check_cuda(cudaMemset(d_work, 0, n_tot * sizeof(double)), "zero line_sgs work");

  auto dispatch = [&]<int NV>() {
    const int sweeps = cfg.nsweeps > 0 ? cfg.nsweeps : 1;
    for (int s = 0; s < sweeps; ++s) {
      for (int c = 0; c < dmesh.n_line_colors; ++c) {
        const int beg = dmesh.h_color_ptr[static_cast<std::size_t>(c)];
        const int cnt = dmesh.h_color_ptr[static_cast<std::size_t>(c + 1)] - beg;
        if (cnt <= 0) continue;
        k_solve_color_lines_d<NV><<<grid_for(cnt), kBlock>>>(
            nc, beg, cnt, dmesh.d_color_lines, dmesh.d_line_ptr, dmesh.d_line_cells,
            dmesh.d_off_ptr, dmesh.d_off_nb, d_off_blk, d_B_inv, d_K, d_U, d_rhs_fp64, d_work);
      }
      for (int c = dmesh.n_line_colors - 1; c >= 0; --c) {
        const int beg = dmesh.h_color_ptr[static_cast<std::size_t>(c)];
        const int cnt = dmesh.h_color_ptr[static_cast<std::size_t>(c + 1)] - beg;
        if (cnt <= 0) continue;
        k_solve_color_lines_d<NV><<<grid_for(cnt), kBlock>>>(
            nc, beg, cnt, dmesh.d_color_lines, dmesh.d_line_ptr, dmesh.d_line_cells,
            dmesh.d_off_ptr, dmesh.d_off_nb, d_off_blk, d_B_inv, d_K, d_U, d_rhs_fp64, d_work);
      }
    }
  };
  if (nv == 5) dispatch.template operator()<5>();
  else if (nv == 6) dispatch.template operator()<6>();
  else dispatch.template operator()<7>();

  check_cuda(cudaMemcpy(d_sol_fp64, d_work, n_tot * sizeof(double), cudaMemcpyDeviceToDevice),
             "copy line_sgs sol");
}

}  // namespace rans::cuda::detail
