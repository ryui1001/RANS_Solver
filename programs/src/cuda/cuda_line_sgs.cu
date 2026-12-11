// ============================================================================
// ① 役割 (Role):
//    CudaLineSgsPreconditioner（FP32 マルチカラー Line-SGS 前処理器）の実装。
//    5x5 Euler 流束ヤコビアン＋粘性対角/オフ対角ブロックを FP32 で構築し、
//    カラー内ライン長ソート済み LineTopology 上で 1 スレッド＝1 ラインの
//    Block-Thomas LU 分解および前後進スイープを実行する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CudaLineSgsPreconditioner::build(): 5x5 ブロック組立＋カラー別 Block-Thomas LU 分解 (FP32)
//    - CudaLineSgsPreconditioner::apply(): FP64 SoA 入出力・内部 FP32 マルチカラー前後進スイープ
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include "rans/cuda/cuda_line_sgs.hpp"

#include <cuda_runtime.h>

#include <cmath>
#include <string>

#include "rans/core/state.hpp"

namespace rans::cuda {
namespace {

constexpr int kBlock = 128;

inline int grid_for(int n) { return (n + kBlock - 1) / kBlock; }

inline void check_cuda(cudaError_t err, const char* what) {
  if (err != cudaSuccess) {
    throw SolverError(ErrCode::InvalidParameter,
                      std::string("CUDA error in ") + what + ": " + cudaGetErrorString(err));
  }
}

template <typename T>
T* alloc_dev(std::size_t n) {
  if (n == 0) return nullptr;
  T* p = nullptr;
  check_cuda(cudaMalloc(&p, n * sizeof(T)), "cudaMalloc");
  check_cuda(cudaMemset(p, 0, n * sizeof(T)), "cudaMemset");
  return p;
}

template <typename T>
void free_dev(T*& p) noexcept {
  if (p) {
    cudaFree(p);
    p = nullptr;
  }
}

// 1st-order SLAU/SLAU2 + thin-layer viscous flux helpers in FP64 for exact 5x5 Jacobian assembly
__device__ inline double beta_plus_j(double m) {
  if (m >= 1.0) return 1.0;
  if (m <= -1.0) return 0.0;
  return 0.25 * (2.0 - m) * (m + 1.0) * (m + 1.0);
}

__device__ inline double beta_minus_j(double m) {
  if (m >= 1.0) return 0.0;
  if (m <= -1.0) return 1.0;
  return 0.25 * (2.0 + m) * (m - 1.0) * (m - 1.0);
}

__device__ inline void cons_to_prim_j(const double U[5], double gamma, double R,
                                      double& rho, double& u, double& v, double& w,
                                      double& p, double& T, double& a) {
  rho = fmax(U[0], 1.0e-15);
  const double inv_r = 1.0 / rho;
  u = U[1] * inv_r;
  v = U[2] * inv_r;
  w = U[3] * inv_r;
  const double ke = 0.5 * (u * u + v * v + w * w);
  p = fmax((gamma - 1.0) * (U[4] - rho * ke), 1.0e-15);
  T = p / (rho * R);
  a = sqrt(gamma * p * inv_r);
}

__device__ inline void prim_to_cons_j(double rho, double u, double v, double w, double p,
                                      double gamma, double U[5]) {
  U[0] = rho;
  U[1] = rho * u;
  U[2] = rho * v;
  U[3] = rho * w;
  U[4] = p / (gamma - 1.0) + 0.5 * rho * (u * u + v * v + w * w);
}

__device__ inline void slau_flux_j(double gamma, int flux_kind,
                                   double rL, double uL, double vL, double wL, double pL,
                                   double rR, double uR, double vR, double wR, double pR,
                                   double nx, double ny, double nz, double area,
                                   double f_out[5]) {
  const double vnL = uL * nx + vL * ny + wL * nz;
  const double vnR = uR * nx + vR * ny + wR * nz;
  const double v2L = uL * uL + vL * vL + wL * wL;
  const double v2R = uR * uR + vR * vR + wR * wR;
  const double HL = 0.5 * v2L + gamma / ((gamma - 1.0) * rL) * pL;
  const double HR = 0.5 * v2R + gamma / ((gamma - 1.0) * rR) * pR;
  const double cL = sqrt(gamma * pL / rL);
  const double cR = sqrt(gamma * pR / rR);
  const double aF = 0.5 * (cL + cR);
  const double mL = vnL / aF;
  const double mR = vnR / aF;
  const double Mo = fmin(1.0, sqrt(0.5 * (v2L + v2R)) / aF);
  const double chi = (1.0 - Mo) * (1.0 - Mo);
  const double f_rho = -fmax(fmin(mL, 0.0), -1.0) * fmin(fmax(mR, 0.0), 1.0);
  const double VnMag = (rL * fabs(vnL) + rR * fabs(vnR)) / (rL + rR);
  const double VnL_h = (1.0 - f_rho) * VnMag + f_rho * fabs(vnL);
  const double VnR_h = (1.0 - f_rho) * VnMag + f_rho * fabs(vnR);
  const double mdot =
      0.5 * (rL * (vnL + VnL_h) + rR * (vnR - VnR_h)) - 0.5 * (chi / aF) * (pR - pL);
  const double bL = beta_plus_j(mL);
  const double bR = beta_minus_j(mR);
  double p_face = 0.5 * (pL + pR) + 0.5 * (bL - bR) * (pL - pR);
  if (flux_kind == 1) {
    const double rho_avg = 0.5 * (rL + rR);
    p_face += sqrt(0.5 * (v2L + v2R)) * (bL + bR - 1.0) * rho_avg * aF;
  } else {
    p_face += (1.0 - chi) * (bL + bR - 1.0) * 0.5 * (pL + pR);
  }
  const double mass = mdot * area;
  const double u_up = (mdot > 0.0) ? uL : uR;
  const double v_up = (mdot > 0.0) ? vL : vR;
  const double w_up = (mdot > 0.0) ? wL : wR;
  const double H_up = (mdot > 0.0) ? HL : HR;
  f_out[0] = mass;
  f_out[1] = mass * u_up + p_face * nx * area;
  f_out[2] = mass * v_up + p_face * ny * area;
  f_out[3] = mass * w_up + p_face * nz * area;
  f_out[4] = mass * H_up;
}

__device__ inline void thin_layer_visc_sub_j(double nx, double ny, double nz, double area,
                                             double du_dn, double dv_dn, double dw_dn,
                                             double dT_dn, double uf, double vf, double wf,
                                             double mu, double kappa, double f_io[5]) {
  const double dvn_dn = du_dn * nx + dv_dn * ny + dw_dn * nz;
  const double mx = mu * (du_dn + (1.0 / 3.0) * dvn_dn * nx);
  const double my = mu * (dv_dn + (1.0 / 3.0) * dvn_dn * ny);
  const double mz = mu * (dw_dn + (1.0 / 3.0) * dvn_dn * nz);
  const double work = uf * mx + vf * my + wf * mz;
  const double qn = -kappa * dT_dn;
  f_io[1] -= mx * area;
  f_io[2] -= my * area;
  f_io[3] -= mz * area;
  f_io[4] -= (work - qn) * area;
}

__device__ inline void interior_flux_1st_j(double gamma, double R, int flux_kind, bool enable_visc,
                                           const double UL[5], const double UR[5],
                                           double nx, double ny, double nz, double area,
                                           double inv_d, double muf, double kaf, double f_out[5]) {
  double rL, uL, vL, wL, pL, TL, aL;
  double rR, uR, vR, wR, pR, TR, aR;
  cons_to_prim_j(UL, gamma, R, rL, uL, vL, wL, pL, TL, aL);
  cons_to_prim_j(UR, gamma, R, rR, uR, vR, wR, pR, TR, aR);
  slau_flux_j(gamma, flux_kind, rL, uL, vL, wL, pL, rR, uR, vR, wR, pR, nx, ny, nz, area, f_out);
  if (enable_visc) {
    thin_layer_visc_sub_j(nx, ny, nz, area, (uR - uL) * inv_d, (vR - vL) * inv_d,
                          (wR - wL) * inv_d, (TR - TL) * inv_d, 0.5 * (uL + uR), 0.5 * (vL + vR),
                          0.5 * (wL + wR), muf, kaf, f_out);
  }
}

__device__ inline double fd_step_j(int j, const double U[5], double rho, double a, double p) {
  constexpr double kEps = 1.0e-7;
  if (j == 0) return kEps * fmax(fabs(U[0]), 1.0e-6);
  if (j <= 3) return kEps * fmax(fabs(U[j]), rho * a);
  return kEps * fmax(fabs(U[4]), p);
}

__device__ inline void bnd_flux_1st_j(double gamma, double R, int flux_kind, bool enable_visc,
                                      int kind, const double U[5], double nx, double ny, double nz,
                                      double area, double d1, double mu, double ka, double bf_p,
                                      double bf_T, double bf_u, double bf_v, double bf_w,
                                      double f_out[5]) {
  double rho, u, v, w, p, T, a;
  cons_to_prim_j(U, gamma, R, rho, u, v, w, p, T, a);
  const double gm1 = gamma - 1.0;
  const double inv_d1 = 1.0 / fmax(d1, 1.0e-30);
  if (kind == 0 || kind == 1) {
    f_out[0] = 0.0;
    f_out[1] = p * nx * area;
    f_out[2] = p * ny * area;
    f_out[3] = p * nz * area;
    f_out[4] = 0.0;
    if (enable_visc) {
      const double du_dn = (bf_u - u) * inv_d1;
      const double dv_dn = (bf_v - v) * inv_d1;
      const double dw_dn = (bf_w - w) * inv_d1;
      const double dT_dn = (kind == 1) ? ((bf_T - T) * inv_d1) : 0.0;
      thin_layer_visc_sub_j(nx, ny, nz, area, du_dn, dv_dn, dw_dn, dT_dn, bf_u, bf_v, bf_w, mu, ka,
                            f_out);
    }
    return;
  }
  if (kind == 2) {
    const double vn = u * nx + v * ny + w * nz;
    slau_flux_j(gamma, flux_kind, rho, u, v, w, p, rho, u - 2.0 * vn * nx, v - 2.0 * vn * ny,
                w - 2.0 * vn * nz, p, nx, ny, nz, area, f_out);
    return;
  }
  const double un = u * nx + v * ny + w * nz;
  const double un_fs = bf_u * nx + bf_v * ny + bf_w * nz;
  double rf = rho, uf = u, vf = v, wf = w, pf = p;
  if (kind == 3 || (kind == 7 && un_fs < 0.0) || (kind == 8 && un < 0.0)) {
    const double r_in = bf_p / (R * bf_T);
    const double c_in = sqrt(gamma * bf_p / r_in);
    const double s_in = bf_p / pow(r_in, gamma);
    const double jp = un + 2.0 * a / gm1;
    const double jm = un_fs - 2.0 * c_in / gm1;
    const double un_f = 0.5 * (jp + jm);
    const double c_f = fmax(0.25 * gm1 * (jp - jm), 1.0e-6);
    rf = pow(c_f * c_f / (gamma * s_in), 1.0 / gm1);
    pf = rf * c_f * c_f / gamma;
    uf = un_f * nx + (bf_u - un_fs * nx);
    vf = un_f * ny + (bf_v - un_fs * ny);
    wf = un_f * nz + (bf_w - un_fs * nz);
  } else if (kind == 7) {
    const double r_in = bf_p / (R * bf_T);
    const double c_in = sqrt(gamma * bf_p / r_in);
    const double s_i = p / pow(rho, gamma);
    const double jp = un + 2.0 * a / gm1;
    const double jm = un_fs - 2.0 * c_in / gm1;
    const double un_f = 0.5 * (jp + jm);
    const double c_f = fmax(0.25 * gm1 * (jp - jm), 1.0e-6);
    rf = pow(c_f * c_f / (gamma * s_i), 1.0 / gm1);
    pf = rf * c_f * c_f / gamma;
    uf = un_f * nx + (u - un * nx);
    vf = un_f * ny + (v - un * ny);
    wf = un_f * nz + (w - un * nz);
  } else if (kind == 6 || (kind == 8 && un >= 0.0)) {
    const double s_i = p / pow(rho, gamma);
    rf = pow(bf_p / s_i, 1.0 / gamma);
    const double cb = sqrt(gamma * bf_p / rf);
    const double un_f = un + 2.0 * (a - cb) / gm1;
    pf = bf_p;
    uf = un_f * nx + (u - un * nx);
    vf = un_f * ny + (v - un * ny);
    wf = un_f * nz + (w - un * nz);
  } else if (kind == 4) {
    const double q_inf = sqrt(bf_u * bf_u + bf_v * bf_v + bf_w * bf_w);
    const double d0 = bf_u / q_inf, d1v = bf_v / q_inf, d2v = bf_w / q_inf;
    const double cos_theta = -(d0 * nx + d1v * ny + d2v * nz);
    const double c_inf2 = gamma * R * bf_T;
    const double fac = 1.0 + 0.5 * gm1 * (q_inf * q_inf / c_inf2);
    const double T0 = bf_T * fac;
    const double p0 = bf_p * pow(fac, gamma / gm1);
    const double c02 = gamma * R * T0;
    const double jp = un + 2.0 * a / gm1;
    const double cos2 = cos_theta * cos_theta;
    const double A = cos2 + 2.0 / gm1;
    const double C = 0.5 * gm1 * jp * jp - cos2 * c02;
    const double disc = fmax(0.0, jp * jp - A * C);
    const double c_f = fmax((jp + sqrt(disc)) / A, 1.0e-6);
    const double q_f = (2.0 * c_f / gm1 - jp) / cos_theta;
    const double T_f = c_f * c_f / (gamma * R);
    pf = p0 * pow(T_f / T0, gamma / gm1);
    rf = pf / (R * T_f);
    uf = q_f * d0;
    vf = q_f * d1v;
    wf = q_f * d2v;
  } else if (kind == 5) {
    pf = p;
    rf = pf / (R * bf_T);
    uf = bf_u;
    vf = bf_v;
    wf = bf_w;
  }
  slau_flux_j(gamma, flux_kind, rho, u, v, w, p, rf, uf, vf, wf, pf, nx, ny, nz, area, f_out);
  if (enable_visc) {
    const double Tf = pf / (rf * R);
    thin_layer_visc_sub_j(nx, ny, nz, area, (uf - u) * inv_d1, (vf - v) * inv_d1,
                          (wf - w) * inv_d1, (Tf - T) * inv_d1, u, v, w, mu, ka, f_out);
  }
}

__device__ inline bool invert_5x5_d(const double in[25], double out[25]) {
  double a[5][10];
  for (int i = 0; i < 5; ++i) {
    for (int j = 0; j < 5; ++j) {
      a[i][j] = in[i * 5 + j];
      a[i][5 + j] = (i == j) ? 1.0 : 0.0;
    }
  }
  for (int col = 0; col < 5; ++col) {
    int piv = col;
    double best = fabs(a[col][col]);
    for (int r = col + 1; r < 5; ++r) {
      const double v = fabs(a[r][col]);
      if (v > best) {
        best = v;
        piv = r;
      }
    }
    if (best < 1.0e-30 || !isfinite(best)) return false;
    if (piv != col) {
      for (int j = col; j < 10; ++j) {
        const double tmp = a[col][j];
        a[col][j] = a[piv][j];
        a[piv][j] = tmp;
      }
    }
    const double inv_p = 1.0 / a[col][col];
    for (int j = col; j < 10; ++j) a[col][j] *= inv_p;
    for (int r = 0; r < 5; ++r) {
      if (r == col) continue;
      const double f = a[r][col];
      for (int j = col; j < 10; ++j) a[r][j] -= f * a[col][j];
    }
  }
  for (int i = 0; i < 5; ++i) {
    for (int j = 0; j < 5; ++j) out[i * 5 + j] = a[i][5 + j];
  }
  return true;
}

__device__ inline void mat5_mul_d(const double A[25], const double B[25], double C[25]) {
  for (int i = 0; i < 5; ++i) {
    for (int j = 0; j < 5; ++j) {
      double s = 0.0;
      for (int k = 0; k < 5; ++k) s += A[i * 5 + k] * B[k * 5 + j];
      C[i * 5 + j] = s;
    }
  }
}

__device__ inline void mat5_vec_d(const double A[25], const double x[5], double y[5]) {
  for (int i = 0; i < 5; ++i) {
    y[i] = A[i * 5 + 0] * x[0] + A[i * 5 + 1] * x[1] + A[i * 5 + 2] * x[2] +
           A[i * 5 + 3] * x[3] + A[i * 5 + 4] * x[4];
  }
}

__device__ inline void interior_jac_col_d(double gamma, double R, int flux_kind, bool enable_visc,
                                          bool wrt_right, const double UL[5], const double UR[5],
                                          double r_ref, double a_ref, double p_ref,
                                          double nx, double ny, double nz, double area,
                                          double inv_d, double muf, double kaf,
                                          double scale, double out_blk[25], bool accumulate) {
  double f0[5];
  interior_flux_1st_j(gamma, R, flux_kind, enable_visc, UL, UR, nx, ny, nz, area, inv_d, muf, kaf,
                      f0);
  if (!accumulate) {
    for (int q = 0; q < 25; ++q) out_blk[q] = 0.0;
  }
  const double* U_ref = wrt_right ? UR : UL;
  for (int j = 0; j < 5; ++j) {
    const double h = fd_step_j(j, U_ref, r_ref, a_ref, p_ref);
    const double inv_h = scale / h;
    double U_p[5];
    for (int m = 0; m < 5; ++m) U_p[m] = U_ref[m];
    U_p[j] += h;
    double fp[5];
    if (wrt_right) {
      interior_flux_1st_j(gamma, R, flux_kind, enable_visc, UL, U_p, nx, ny, nz, area, inv_d, muf,
                          kaf, fp);
    } else {
      interior_flux_1st_j(gamma, R, flux_kind, enable_visc, U_p, UR, nx, ny, nz, area, inv_d, muf,
                          kaf, fp);
    }
    for (int i = 0; i < 5; ++i) {
      out_blk[i * 5 + j] += (fp[i] - f0[i]) * inv_h;
    }
  }
}

__global__ void k_build_blocks_d(int nc, double gamma, double R, int flux_kind, bool enable_visc,
                                 double diag_mult, double ptc_diag,
                                 const int* __restrict__ cf_ptr, const int* __restrict__ cf_face,
                                 const double* __restrict__ cf_sign,
                                 const int* __restrict__ f_own, const int* __restrict__ f_nb,
                                 const double* __restrict__ f_nx, const double* __restrict__ f_ny,
                                 const double* __restrict__ f_nz, const double* __restrict__ f_area,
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
  const double ptc_c = ptc_diag * cell_vol[c] / fmax(dt[c], 1.0e-30);
  for (int i = 0; i < 5; ++i) D[i * 5 + i] = ptc_c;

  const int pb = cf_ptr[c], pe = cf_ptr[c + 1];
  for (int p = pb; p < pe; ++p) {
    const int fi = cf_face[p];
    const int a = f_own[fi], b = f_nb[fi];
    if (b < 0) continue;  // Boundary and periodic faces handled in dedicated kernels
    const int other = (a == c) ? b : a;
    const double s = cf_sign[p];
    const double nx = s * f_nx[fi], ny = s * f_ny[fi], nz = s * f_nz[fi];
    const double area = f_area[fi];
    const double inv_d = 1.0 / fmax(f_do[fi] + f_dn[fi], 1.0e-30);
    const double muf = 0.5 * (muc + mu_eff[other]);
    const double kaf = 0.5 * (kac + kappa_eff[other]);
    double Ub[5];
    prim_to_cons_j(prim[0 * nc + other], prim[1 * nc + other], prim[2 * nc + other],
                   prim[3 * nc + other], prim[4 * nc + other], gamma, Ub);
    interior_jac_col_d(gamma, R, flux_kind, enable_visc, /*wrt_right=*/false, Uc, Ub, rc, ac, pc,
                       nx, ny, nz, area, inv_d, muf, kaf, diag_mult, D, /*accumulate=*/true);
  }
  for (int q = 0; q < 25; ++q) d_diag[25 * c + q] = D[q];

  auto build_edge_blk = [&](int fi, int nb, double sgn, double out_blk[25]) {
    if (fi < 0 || nb < 0) {
      for (int q = 0; q < 25; ++q) out_blk[q] = 0.0;
      return;
    }
    const double nx = sgn * f_nx[fi], ny = sgn * f_ny[fi], nz = sgn * f_nz[fi];
    const double area = f_area[fi];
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
                       nx, ny, nz, area, inv_d, muf, kaf, 1.0, out_blk, /*accumulate=*/false);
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
                                     const int* __restrict__ bf_face,
                                     const int* __restrict__ bf_kind,
                                     const double* __restrict__ bf_p,
                                     const double* __restrict__ bf_T,
                                     const double* __restrict__ bf_u,
                                     const double* __restrict__ bf_v,
                                     const double* __restrict__ bf_w,
                                     const int* __restrict__ f_own,
                                     const double* __restrict__ f_nx,
                                     const double* __restrict__ f_ny,
                                     const double* __restrict__ f_nz,
                                     const double* __restrict__ f_area,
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
  const double mu = mu_eff[own], ka = kappa_eff[own];
  double f0[5];
  bnd_flux_1st_j(gamma, R, flux_kind, enable_visc, kind, Uc, nx, ny, nz, area, d1, mu, ka,
                 bf_p[k], bf_T[k], bf_u[k], bf_v[k], bf_w[k], f0);
  for (int j = 0; j < 5; ++j) {
    const double h = fd_step_j(j, Uc, rc, ac, pc);
    const double inv_h = diag_mult / h;
    double Up[5];
    for (int m = 0; m < 5; ++m) Up[m] = Uc[m];
    Up[j] += h;
    double fp[5];
    bnd_flux_1st_j(gamma, R, flux_kind, enable_visc, kind, Up, nx, ny, nz, area, d1, mu, ka,
                   bf_p[k], bf_T[k], bf_u[k], bf_v[k], bf_w[k], fp);
    for (int i = 0; i < 5; ++i) {
      atomicAdd(&d_diag[25 * own + i * 5 + j], (fp[i] - f0[i]) * inv_h);
    }
  }
}

__global__ void k_add_periodic_diag_d(int n_per, int nc, double gamma, double R, int flux_kind,
                                      bool enable_visc, double diag_mult,
                                      const int* __restrict__ per_fa,
                                      const int* __restrict__ per_fb,
                                      const int* __restrict__ per_ca,
                                      const int* __restrict__ per_cb,
                                      const double* __restrict__ f_nx,
                                      const double* __restrict__ f_ny,
                                      const double* __restrict__ f_nz,
                                      const double* __restrict__ f_area,
                                      const double* __restrict__ f_do,
                                      const double* __restrict__ prim,
                                      const double* __restrict__ mu_eff,
                                      const double* __restrict__ kappa_eff,
                                      double* __restrict__ d_diag) {
  const int p = blockIdx.x * blockDim.x + threadIdx.x;
  if (p >= n_per) return;
  const int fa = per_fa[p], fb = per_fb[p];
  const int ca = per_ca[p], cb = per_cb[p];
  const double ra = prim[0 * nc + ca], pa = prim[4 * nc + ca], aa = prim[6 * nc + ca];
  const double rb = prim[0 * nc + cb], pb = prim[4 * nc + cb], ab = prim[6 * nc + cb];
  double Ua[5], Ub[5];
  prim_to_cons_j(ra, prim[1 * nc + ca], prim[2 * nc + ca], prim[3 * nc + ca], pa, gamma, Ua);
  prim_to_cons_j(rb, prim[1 * nc + cb], prim[2 * nc + cb], prim[3 * nc + cb], pb, gamma, Ub);
  const double nx = f_nx[fa], ny = f_ny[fa], nz = f_nz[fa], area = f_area[fa];
  const double inv_d = 1.0 / fmax(f_do[fa] + f_do[fb], 1.0e-30);
  const double muf = 0.5 * (mu_eff[ca] + mu_eff[cb]);
  const double kaf = 0.5 * (kappa_eff[ca] + kappa_eff[cb]);
  double Da[25], Db[25];
  interior_jac_col_d(gamma, R, flux_kind, enable_visc, /*wrt_right=*/false, Ua, Ub, ra, aa, pa,
                     nx, ny, nz, area, inv_d, muf, kaf, diag_mult, Da, /*accumulate=*/false);
  interior_jac_col_d(gamma, R, flux_kind, enable_visc, /*wrt_right=*/false, Ub, Ua, rb, ab, pb,
                     -nx, -ny, -nz, area, inv_d, muf, kaf, diag_mult, Db, /*accumulate=*/false);
  for (int q = 0; q < 25; ++q) {
    atomicAdd(&d_diag[25 * ca + q], Da[q]);
    atomicAdd(&d_diag[25 * cb + q], Db[q]);
  }
}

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

  double prev_inv[25];
  {
    const int c0 = line_cells[beg];
    double D0[25];
    for (int q = 0; q < 25; ++q) D0[q] = d_diag[25 * c0 + q];
    if (!invert_5x5_d(D0, prev_inv)) {
      for (int q = 0; q < 25; ++q) prev_inv[q] = 0.0;
      for (int i = 0; i < 5; ++i) prev_inv[i * 5 + i] = 1.0 / fmax(fabs(D0[i * 5 + i]), 1.0e-12);
    }
    for (int q = 0; q < 25; ++q) {
      d_B_inv[25 * c0 + q] = prev_inv[q];
      d_K[25 * c0 + q] = 0.0;
    }
  }
  for (int p = beg + 1; p < end; ++p) {
    const int c = line_cells[p];
    const int c_prev = line_cells[p - 1];
    double L[25], U_prev[25], K[25], KU[25], Bp[25], cur_inv[25];
    for (int q = 0; q < 25; ++q) {
      L[q] = d_Ly[25 * c + q];
      U_prev[q] = d_Uy[25 * c_prev + q];
      Bp[q] = d_diag[25 * c + q];
    }
    mat5_mul_d(L, prev_inv, K);
    mat5_mul_d(K, U_prev, KU);
    for (int q = 0; q < 25; ++q) Bp[q] -= KU[q];
    if (!invert_5x5_d(Bp, cur_inv)) {
      for (int q = 0; q < 25; ++q) cur_inv[q] = 0.0;
      for (int i = 0; i < 5; ++i) cur_inv[i * 5 + i] = 1.0 / fmax(fabs(Bp[i * 5 + i]), 1.0e-12);
    }
    for (int q = 0; q < 25; ++q) {
      d_K[25 * c + q] = K[q];
      d_B_inv[25 * c + q] = cur_inv[q];
      prev_inv[q] = cur_inv[q];
    }
  }
}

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

  double prev_y[5] = {0, 0, 0, 0, 0};
  for (int p = beg; p < end; ++p) {
    const int c = line_cells[p];
    double b[5];
    for (int m = 0; m < 5; ++m) b[m] = rhs[m * nc + c];
    for (int e = off_ptr[c]; e < off_ptr[c + 1]; ++e) {
      const int nb = off_nb[e];
      double xnb[5], prod[5];
      for (int m = 0; m < 5; ++m) xnb[m] = sol[m * nc + nb];
      mat5_vec_d(&d_off_blk[25 * e], xnb, prod);
      for (int m = 0; m < 5; ++m) b[m] -= 0.5 * prod[m];
    }
    if (p > beg) {
      double Kprev[5];
      mat5_vec_d(&d_K[25 * c], prev_y, Kprev);
      for (int m = 0; m < 5; ++m) b[m] -= Kprev[m];
    }
    for (int m = 0; m < 5; ++m) {
      prev_y[m] = b[m];
      sol[m * nc + c] = b[m];
    }
  }

  double next_x[5] = {0, 0, 0, 0, 0};
  for (int p = end - 1; p >= beg; --p) {
    const int c = line_cells[p];
    double y[5];
    for (int m = 0; m < 5; ++m) y[m] = sol[m * nc + c];
    if (p + 1 < end) {
      double Ux[5];
      mat5_vec_d(&d_Uy[25 * c], next_x, Ux);
      for (int m = 0; m < 5; ++m) y[m] -= Ux[m];
    }
    double x[5];
    mat5_vec_d(&d_B_inv[25 * c], y, x);
    for (int m = 0; m < 5; ++m) {
      next_x[m] = x[m];
      sol[m * nc + c] = x[m];
    }
  }
}

}  // namespace

CudaLineSgsPreconditioner::CudaLineSgsPreconditioner(const DeviceMesh& dmesh, double gamma,
                                                     double R, LineSgsConfig cfg)
    : dmesh_(dmesh), gamma_(gamma), R_(R), cfg_(cfg) {
  allocate();
}

CudaLineSgsPreconditioner::~CudaLineSgsPreconditioner() { release(); }

void CudaLineSgsPreconditioner::allocate() {
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  d_B_inv_ = alloc_dev<double>(25 * nc);
  d_K_ = alloc_dev<double>(25 * nc);
  d_U_ = alloc_dev<double>(25 * nc);
  d_diag_ = alloc_dev<double>(25 * nc);
  d_L_y_ = alloc_dev<double>(25 * nc);
  int nnz_off = 0;
  if (dmesh_.d_off_ptr != nullptr && nc > 0) {
    check_cuda(cudaMemcpy(&nnz_off, dmesh_.d_off_ptr + nc, sizeof(int), cudaMemcpyDeviceToHost),
               "read nnz_off");
  }
  d_off_blk_ = alloc_dev<double>(25 * static_cast<std::size_t>(nnz_off));
  d_work_ = alloc_dev<double>(5 * nc);
}

void CudaLineSgsPreconditioner::release() noexcept {
  free_dev(d_B_inv_);
  free_dev(d_K_);
  free_dev(d_U_);
  free_dev(d_diag_);
  free_dev(d_L_y_);
  free_dev(d_off_blk_);
  free_dev(d_work_);
}

void CudaLineSgsPreconditioner::build(const double* d_prim, const double* d_mu_eff,
                                      const double* d_kappa_eff, const double* d_dt,
                                      double ptc_diag, int flux_kind, bool enable_visc) {
  const int nc = dmesh_.n_cells;
  k_build_blocks_d<<<grid_for(nc), kBlock>>>(
      nc, gamma_, R_, flux_kind, enable_visc, cfg_.diag_mult, ptc_diag, dmesh_.d_cf_ptr,
      dmesh_.d_cf_face, dmesh_.d_cf_sign, dmesh_.d_face_owner, dmesh_.d_face_neighbour,
      dmesh_.d_face_nx, dmesh_.d_face_ny, dmesh_.d_face_nz, dmesh_.d_face_area,
      dmesh_.d_face_d_owner, dmesh_.d_face_d_neighbour, dmesh_.d_cell_vol, d_prim, d_mu_eff,
      d_kappa_eff, d_dt, dmesh_.d_y_minus_face, dmesh_.d_y_minus_nb, dmesh_.d_y_minus_sign,
      dmesh_.d_y_plus_face, dmesh_.d_y_plus_nb, dmesh_.d_y_plus_sign, dmesh_.d_off_ptr,
      dmesh_.d_off_face, dmesh_.d_off_nb, dmesh_.d_off_sign, d_diag_, d_L_y_, d_U_, d_off_blk_);

  if (dmesh_.n_bnd_faces_desc > 0) {
    k_add_bnd_jacobian_d<<<grid_for(dmesh_.n_bnd_faces_desc), kBlock>>>(
        dmesh_.n_bnd_faces_desc, nc, gamma_, R_, flux_kind, enable_visc, cfg_.diag_mult,
        dmesh_.d_bf_face, dmesh_.d_bf_kind, dmesh_.d_bf_p, dmesh_.d_bf_T, dmesh_.d_bf_u,
        dmesh_.d_bf_v, dmesh_.d_bf_w, dmesh_.d_face_owner, dmesh_.d_face_nx, dmesh_.d_face_ny,
        dmesh_.d_face_nz, dmesh_.d_face_area, dmesh_.d_face_d_owner, d_prim, d_mu_eff,
        d_kappa_eff, d_diag_);
  }

  if (dmesh_.n_periodic_pairs > 0) {
    k_add_periodic_diag_d<<<grid_for(dmesh_.n_periodic_pairs), kBlock>>>(
        dmesh_.n_periodic_pairs, nc, gamma_, R_, flux_kind, enable_visc, cfg_.diag_mult,
        dmesh_.d_per_face_a, dmesh_.d_per_face_b, dmesh_.d_per_cell_a, dmesh_.d_per_cell_b,
        dmesh_.d_face_nx, dmesh_.d_face_ny, dmesh_.d_face_nz, dmesh_.d_face_area,
        dmesh_.d_face_d_owner, d_prim, d_mu_eff, d_kappa_eff, d_diag_);
  }

  if (dmesh_.n_lines > 0) {
    k_factorize_lines_d<<<grid_for(dmesh_.n_lines), kBlock>>>(
        dmesh_.n_lines, dmesh_.d_line_ptr, dmesh_.d_line_cells, d_diag_, d_L_y_, d_U_, d_B_inv_,
        d_K_);
  }
}

void CudaLineSgsPreconditioner::apply(const double* d_rhs_fp64, double* d_sol_fp64) {
  const int nc = dmesh_.n_cells;
  const int n5 = 5 * nc;
  check_cuda(cudaMemset(d_work_, 0, static_cast<std::size_t>(n5) * sizeof(double)),
             "zero line_sgs work");

  const int sweeps = cfg_.nsweeps > 0 ? cfg_.nsweeps : 1;
  for (int s = 0; s < sweeps; ++s) {
    for (int c = 0; c < dmesh_.n_line_colors; ++c) {
      const int beg = dmesh_.h_color_ptr[static_cast<std::size_t>(c)];
      const int cnt = dmesh_.h_color_ptr[static_cast<std::size_t>(c + 1)] - beg;
      if (cnt <= 0) continue;
      k_solve_color_lines_d<<<grid_for(cnt), kBlock>>>(
          nc, beg, cnt, dmesh_.d_color_lines, dmesh_.d_line_ptr, dmesh_.d_line_cells,
          dmesh_.d_off_ptr, dmesh_.d_off_nb, d_off_blk_, d_B_inv_, d_K_, d_U_, d_rhs_fp64, d_work_);
    }
    for (int c = dmesh_.n_line_colors - 1; c >= 0; --c) {
      const int beg = dmesh_.h_color_ptr[static_cast<std::size_t>(c)];
      const int cnt = dmesh_.h_color_ptr[static_cast<std::size_t>(c + 1)] - beg;
      if (cnt <= 0) continue;
      k_solve_color_lines_d<<<grid_for(cnt), kBlock>>>(
          nc, beg, cnt, dmesh_.d_color_lines, dmesh_.d_line_ptr, dmesh_.d_line_cells,
          dmesh_.d_off_ptr, dmesh_.d_off_nb, d_off_blk_, d_B_inv_, d_K_, d_U_, d_rhs_fp64, d_work_);
    }
  }

  check_cuda(cudaMemcpy(d_sol_fp64, d_work_, static_cast<std::size_t>(n5) * sizeof(double),
                        cudaMemcpyDeviceToDevice),
             "copy line_sgs sol");
}

}  // namespace rans::cuda
