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

__device__ inline void mrf_vel_j(bool mrf_on, double ox, double oy, double oz,
                                 double r0x, double r0y, double r0z,
                                 double fx, double fy, double fz,
                                 double& vgx, double& vgy, double& vgz) {
  if (!mrf_on) {
    vgx = 0.0;
    vgy = 0.0;
    vgz = 0.0;
    return;
  }
  const double rx = fx - r0x, ry = fy - r0y, rz = fz - r0z;
  vgx = oy * rz - oz * ry;
  vgy = oz * rx - ox * rz;
  vgz = ox * ry - oy * rx;
}

__device__ inline void slau_flux_j(double gamma, int flux_kind,
                                   double rL, double uL, double vL, double wL, double pL,
                                   double rR, double uR, double vR, double wR, double pR,
                                   double nx, double ny, double nz, double area,
                                   double vgx, double vgy, double vgz,
                                   double f_out[5]) {
  const double vgn = vgx * nx + vgy * ny + vgz * nz;
  const double vnL = (uL * nx + vL * ny + wL * nz) - vgn;
  const double vnR = (uR * nx + vR * ny + wR * nz) - vgn;
  const double v2L = uL * uL + vL * vL + wL * wL;
  const double v2R = uR * uR + vR * vR + wR * wR;
  const double wLx = uL - vgx, wLy = vL - vgy, wLz = wL - vgz;
  const double wRx = uR - vgx, wRy = vR - vgy, wRz = wR - vgz;
  const double wr2L = wLx * wLx + wLy * wLy + wLz * wLz;
  const double wr2R = wRx * wRx + wRy * wRy + wRz * wRz;
  const double HL = 0.5 * v2L + gamma / ((gamma - 1.0) * rL) * pL;
  const double HR = 0.5 * v2R + gamma / ((gamma - 1.0) * rR) * pR;
  const double cL = sqrt(gamma * pL / rL);
  const double cR = sqrt(gamma * pR / rR);
  const double aF = 0.5 * (cL + cR);
  const double mL = vnL / aF;
  const double mR = vnR / aF;
  const double qbar = sqrt(0.5 * (wr2L + wr2R));
  const double Mo = fmin(1.0, qbar / aF);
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
    p_face += qbar * (bL + bR - 1.0) * rho_avg * aF;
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
  f_out[4] = mass * H_up + p_face * vgn * area;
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
                                           double vgx, double vgy, double vgz,
                                           double inv_d, double muf, double kaf, double f_out[5]) {
  double rL, uL, vL, wL, pL, TL, aL;
  double rR, uR, vR, wR, pR, TR, aR;
  cons_to_prim_j(UL, gamma, R, rL, uL, vL, wL, pL, TL, aL);
  cons_to_prim_j(UR, gamma, R, rR, uR, vR, wR, pR, TR, aR);
  slau_flux_j(gamma, flux_kind, rL, uL, vL, wL, pL, rR, uR, vR, wR, pR, nx, ny, nz, area,
              vgx, vgy, vgz, f_out);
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
                                      double area, double vgx, double vgy, double vgz,
                                      double d1, double mu, double ka, double bf_p,
                                      double bf_T, double bf_u, double bf_v, double bf_w,
                                      double mrf_scale, double f_out[5]) {
  double rho, u, v, w, p, T, a;
  cons_to_prim_j(U, gamma, R, rho, u, v, w, p, T, a);
  const double gm1 = gamma - 1.0;
  const double inv_d1 = 1.0 / fmax(d1, 1.0e-30);
  const double vgn = vgx * nx + vgy * ny + vgz * nz;
  if (kind == 0 || kind == 1) {
    const double uw = bf_u + mrf_scale * vgx, vw = bf_v + mrf_scale * vgy, ww = bf_w + mrf_scale * vgz;
    f_out[0] = 0.0;
    f_out[1] = p * nx * area;
    f_out[2] = p * ny * area;
    f_out[3] = p * nz * area;
    f_out[4] = p * vgn * area;
    if (enable_visc) {
      const double du_dn = (uw - u) * inv_d1;
      const double dv_dn = (vw - v) * inv_d1;
      const double dw_dn = (ww - w) * inv_d1;
      const double dT_dn = (kind == 1) ? ((bf_T - T) * inv_d1) : 0.0;
      thin_layer_visc_sub_j(nx, ny, nz, area, du_dn, dv_dn, dw_dn, dT_dn, uw, vw, ww, mu, ka,
                            f_out);
    }
    return;
  }
  if (kind == 2) {
    const double wn = (u * nx + v * ny + w * nz) - vgn;
    slau_flux_j(gamma, flux_kind, rho, u, v, w, p, rho, u - 2.0 * wn * nx, v - 2.0 * wn * ny,
                w - 2.0 * wn * nz, p, nx, ny, nz, area, vgx, vgy, vgz, f_out);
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
  slau_flux_j(gamma, flux_kind, rho, u, v, w, p, rf, uf, vf, wf, pf, nx, ny, nz, area,
              vgx, vgy, vgz, f_out);
  if (enable_visc) {
    const double Tf = pf / (rf * R);
    thin_layer_visc_sub_j(nx, ny, nz, area, (uf - u) * inv_d1, (vf - v) * inv_d1,
                          (wf - w) * inv_d1, (Tf - T) * inv_d1, u, v, w, mu, ka, f_out);
  }
}

template <int NV>
__device__ inline bool invert_nv_d(const double in[NV * NV], double out[NV * NV]) {
  double a[NV][2 * NV];
  for (int i = 0; i < NV; ++i) {
    for (int j = 0; j < NV; ++j) {
      a[i][j] = in[i * NV + j];
      a[i][NV + j] = (i == j) ? 1.0 : 0.0;
    }
  }
  for (int col = 0; col < NV; ++col) {
    int piv = col;
    double best = fabs(a[col][col]);
    for (int r = col + 1; r < NV; ++r) {
      const double v = fabs(a[r][col]);
      if (v > best) {
        best = v;
        piv = r;
      }
    }
    if (best < 1.0e-30 || !isfinite(best)) return false;
    if (piv != col) {
      for (int j = col; j < 2 * NV; ++j) {
        const double tmp = a[col][j];
        a[col][j] = a[piv][j];
        a[piv][j] = tmp;
      }
    }
    const double inv_p = 1.0 / a[col][col];
    for (int j = col; j < 2 * NV; ++j) a[col][j] *= inv_p;
    for (int r = 0; r < NV; ++r) {
      if (r == col) continue;
      const double f = a[r][col];
      for (int j = col; j < 2 * NV; ++j) a[r][j] -= f * a[col][j];
    }
  }
  for (int i = 0; i < NV; ++i) {
    for (int j = 0; j < NV; ++j) out[i * NV + j] = a[i][NV + j];
  }
  return true;
}

template <int NV>
__device__ inline void mat_nv_mul_d(const double A[NV * NV], const double B[NV * NV],
                                    double C[NV * NV]) {
  for (int i = 0; i < NV; ++i) {
    for (int j = 0; j < NV; ++j) {
      double s = 0.0;
      for (int k = 0; k < NV; ++k) s += A[i * NV + k] * B[k * NV + j];
      C[i * NV + j] = s;
    }
  }
}

template <int NV>
__device__ inline void mat_nv_vec_d(const double A[NV * NV], const double x[NV], double y[NV]) {
  for (int i = 0; i < NV; ++i) {
    double s = 0.0;
    for (int k = 0; k < NV; ++k) s += A[i * NV + k] * x[k];
    y[i] = s;
  }
}

__device__ inline void interior_jac_col_d(double gamma, double R, int flux_kind, bool enable_visc,
                                          bool wrt_right, const double UL[5], const double UR[5],
                                          double r_ref, double a_ref, double p_ref,
                                          double nx, double ny, double nz, double area,
                                          double vgx, double vgy, double vgz,
                                          double inv_d, double muf, double kaf,
                                          double scale, double out_blk[25], bool accumulate) {
  double f0[5];
  interior_flux_1st_j(gamma, R, flux_kind, enable_visc, UL, UR, nx, ny, nz, area,
                      vgx, vgy, vgz, inv_d, muf, kaf, f0);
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
      interior_flux_1st_j(gamma, R, flux_kind, enable_visc, UL, U_p, nx, ny, nz, area,
                          vgx, vgy, vgz, inv_d, muf, kaf, fp);
    } else {
      interior_flux_1st_j(gamma, R, flux_kind, enable_visc, U_p, UR, nx, ny, nz, area,
                          vgx, vgy, vgz, inv_d, muf, kaf, fp);
    }
    for (int i = 0; i < 5; ++i) {
      out_blk[i * 5 + j] += (fp[i] - f0[i]) * inv_h;
    }
  }
}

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

// ============================================================================
// Coupled NV=6/7 (SA-neg / SST) turbulence & coupling Jacobian helpers
// ============================================================================
__device__ inline double sst_mut_j(bool use_log_omega, double rho, double nu, double d,
                                   double k_val, double phi1, double vort) {
  const double k = fmax(k_val, 0.0);
  const double tw = use_log_omega ? fmin(50.0, fmax(-30.0, phi1)) : 0.0;
  const double w = use_log_omega ? exp(tw) : fmax(phi1, 1.0e-10);
  const double arg2 = fmax(2.0 * sqrt(k) / (0.09 * w * d), 500.0 * nu / (d * d * w));
  const double f2 = tanh(arg2 * arg2);
  const double denom = fmax(0.31 * w, vort * f2);
  return rho * 0.31 * k / fmax(denom, 1.0e-30);
}

__device__ inline void compute_dmut_dphi_j(int turb_kind, bool sst_use_log_omega,
                                           double gamma, double R, double cp_over_prt,
                                           double rho, double mu_mol, double d_wall,
                                           double vort, const double phi[2],
                                           double dmut_dphi[2], double dkap_dphi[2]) {
  dmut_dphi[0] = 0.0;
  dmut_dphi[1] = 0.0;
  dkap_dphi[0] = 0.0;
  dkap_dphi[1] = 0.0;
  const double nu = mu_mol / fmax(rho, 1.0e-15);
  if (turb_kind == 1) {
    const double nh = phi[0];
    if (nh > 0.0) {
      const double chi = nh / fmax(nu, 1.0e-30);
      const double c3 = chi * chi * chi;
      const double denom = c3 + 357.911;
      const double fv1 = c3 / denom;
      const double dmut = rho * fv1 * (1.0 + 3.0 * 357.911 / denom);
      dmut_dphi[0] = dmut;
      dkap_dphi[0] = dmut * cp_over_prt;
    }
  } else if (turb_kind == 2) {
    const double m0 = sst_mut_j(sst_use_log_omega, rho, nu, d_wall, phi[0], phi[1], vort);
    const double h0 = 1.0e-7 * fmax(fabs(phi[0]), 1.0e-6);
    const double m_k = sst_mut_j(sst_use_log_omega, rho, nu, d_wall, phi[0] + h0, phi[1], vort);
    dmut_dphi[0] = (m_k - m0) / h0;
    dkap_dphi[0] = dmut_dphi[0] * cp_over_prt;
    const double h1 = 1.0e-7 * fmax(fabs(phi[1]), 1.0);
    const double m_w = sst_mut_j(sst_use_log_omega, rho, nu, d_wall, phi[0], phi[1] + h1, vort);
    dmut_dphi[1] = (m_w - m0) / h1;
    dkap_dphi[1] = dmut_dphi[1] * cp_over_prt;
  }
}

__device__ inline void turb_face_flux_j(int turb_kind, bool sa_neg, bool sst_use_log_omega,
                                        double gamma, double R,
                                        const double UL[5], const double UR[5],
                                        const double phiL[2], const double phiR[2],
                                        double muL, double muR, double d_wall_L, double d_wall_R,
                                        double vortL, double vortR,
                                        double nx, double ny, double nz, double area, double inv_d,
                                        double f_out[2]) {
  double rL, uL, vL, wL, pL, TL, aL;
  double rR, uR, vR, wR, pR, TR, aR;
  cons_to_prim_j(UL, gamma, R, rL, uL, vL, wL, pL, TL, aL);
  cons_to_prim_j(UR, gamma, R, rR, uR, vR, wR, pR, TR, aR);
  const double uf = 0.5 * (uL + uR), vf = 0.5 * (vL + vR), wf = 0.5 * (wL + wR);
  const double vn = uf * nx + vf * ny + wf * nz;
  if (turb_kind == 1) {
    const double mdot = vn * area;
    const double nuL = muL / fmax(rL, 1.0e-15);
    const double nuR = muR / fmax(rR, 1.0e-15);
    const double nu_f = 0.5 * (nuL + nuR);
    const double nh_f = 0.5 * (phiL[0] + phiR[0]);
    double fn_f = 1.0;
    if (sa_neg && nh_f < 0.0) {
      const double chi_f = nh_f / fmax(nu_f, 1.0e-30);
      const double c3 = chi_f * chi_f * chi_f;
      fn_f = (16.0 + c3) / (16.0 - c3);
    }
    const double diff = ((nu_f + fn_f * nh_f) / (2.0 / 3.0)) * (area * inv_d);
    f_out[0] = (fmax(mdot, 0.0) + diff) * phiL[0] + (fmin(mdot, 0.0) - diff) * phiR[0];
    f_out[1] = 0.0;
  } else {
    const double mdot = 0.5 * (rL + rR) * vn * area;
    const double nuL = muL / fmax(rL, 1.0e-15);
    const double nuR = muR / fmax(rR, 1.0e-15);
    const double mtL = sst_mut_j(sst_use_log_omega, rL, nuL, d_wall_L, phiL[0], phiL[1], vortL);
    const double mtR = sst_mut_j(sst_use_log_omega, rR, nuR, d_wall_R, phiR[0], phiR[1], vortR);
    // Approximate blended sigma_k ~ 0.925, sigma_w ~ 0.678 for 1st-order face Jacobian
    const double diff0 = 0.5 * ((muL + 0.925 * mtL) + (muR + 0.925 * mtR)) * (area * inv_d);
    const double diff1 = 0.5 * ((muL + 0.678 * mtL) + (muR + 0.678 * mtR)) * (area * inv_d);
    f_out[0] = (fmax(mdot, 0.0) + diff0) * phiL[0] + (fmin(mdot, 0.0) - diff0) * phiR[0];
    f_out[1] = (fmax(mdot, 0.0) + diff1) * phiL[1] + (fmin(mdot, 0.0) - diff1) * phiR[1];
  }
}

__device__ inline void turb_cell_source_j(int turb_kind, bool sa_neg, bool sa_use_ft2,
                                          bool sst_use_log_omega, double gamma, double R,
                                          double vol, double mu_mol, double d_wall,
                                          double vort, double strain_inv, const double U[5],
                                          const double phi[2], const double g0[3],
                                          const double g1[3], double r_src[2]) {
  double rho, u, v, w, p, T, a;
  cons_to_prim_j(U, gamma, R, rho, u, v, w, p, T, a);
  const double nu = mu_mol / fmax(rho, 1.0e-15);
  const double d = fmax(d_wall, 1.0e-30);
  if (turb_kind == 1) {
    const double nh = phi[0];
    const double gsq = g0[0] * g0[0] + g0[1] * g0[1] + g0[2] * g0[2];
    const double kSaSigma = 2.0 / 3.0;
    const double kSaCb1 = 0.1355;
    const double kSaCb2 = 0.622;
    const double kSaKappa = 0.41;
    const double kSaCw1 = kSaCb1 / (kSaKappa * kSaKappa) + (1.0 + kSaCb2) / kSaSigma;
    if (sa_neg && nh < 0.0) {
      const double cb1_eff = sa_use_ft2 ? kSaCb1 * (1.0 - 1.2) : kSaCb1;
      const double src = cb1_eff * vort * nh + (kSaCb2 / kSaSigma) * gsq;
      const double lam = -kSaCw1 * nh / (d * d);
      r_src[0] = vol * (lam * nh - src);
      r_src[1] = 0.0;
      return;
    }
    const double nh_p = sa_neg ? nh : fmax(nh, 0.0);
    const double chi = nh_p / fmax(nu, 1.0e-30);
    const double c3 = chi * chi * chi;
    const double fv1 = c3 / (c3 + 357.911);
    const double fv2 = 1.0 - chi / (1.0 + chi * fv1);
    const double ft2 = sa_use_ft2 ? 1.2 * exp(-0.5 * chi * chi) : 0.0;
    const double k2d2 = kSaKappa * kSaKappa * d * d;
    const double s_raw = vort + nh_p * fv2 / k2d2;
    const double s_hat = sa_use_ft2 ? s_raw : fmax(s_raw, 0.3 * vort);
    const double r = fmin(10.0, nh_p / (fmax(s_hat, 1.0e-30) * k2d2));
    const double r3 = r * r * r;
    const double g = r + 0.3 * (r3 * r3 - r);
    const double g3 = g * g * g;
    const double fw = g * pow(65.0 / (g3 * g3 + 64.0), 1.0 / 6.0);
    const double src = kSaCb1 * (1.0 - ft2) * s_hat * nh_p +
                       (kSaCb1 / (kSaKappa * kSaKappa)) * ft2 * (nh_p / d) * (nh_p / d) +
                       (kSaCb2 / kSaSigma) * gsq;
    const double lam = kSaCw1 * fw * nh_p / (d * d);
    r_src[0] = vol * (lam * nh_p - src);
    r_src[1] = 0.0;
  } else {
    const double k = fmax(phi[0], 0.0);
    const double tw = sst_use_log_omega ? fmin(50.0, fmax(-30.0, phi[1])) : 0.0;
    const double w = sst_use_log_omega ? exp(tw) : fmax(phi[1], 1.0e-10);
    const double g0_dot_g1 = g0[0] * g1[0] + g0[1] * g1[1] + g0[2] * g1[2];
    const double g1_sq = g1[0] * g1[0] + g1[1] * g1[1] + g1[2] * g1[2];
    const double gk_gw = sst_use_log_omega ? (w * g0_dot_g1) : g0_dot_g1;
    const double cd_k = fmax(2.0 * rho * 0.856 * gk_gw / w, 1.0e-20);
    const double a1 = sqrt(k) / (0.09 * w * d);
    const double a2 = 500.0 * nu / (d * d * w);
    const double a3 = 4.0 * rho * 0.856 * k / (cd_k * d * d);
    const double arg1 = fmin(fmax(a1, a2), a3);
    const double f1 = tanh(arg1 * arg1 * arg1 * arg1);
    const double arg2 = fmax(2.0 * a1, a2);
    const double f2 = tanh(arg2 * arg2);
    const double mt = rho * 0.31 * k / fmax(fmax(0.31 * w, vort * f2), 1.0e-30);
    const double sig_w = f1 * 0.5 + (1.0 - f1) * 0.856;
    const double beta = f1 * 0.075 + (1.0 - f1) * 0.0828;
    const double gam_1 = 0.075 / 0.09 - 0.5 * 0.41 * 0.41 / 0.3;
    const double gam_2 = 0.0828 / 0.09 - 0.856 * 0.41 * 0.41 / 0.3;
    const double gam = f1 * gam_1 + (1.0 - f1) * gam_2;
    const double p_cap = 20.0 * 0.09 * rho * w * k;
    const double p_lim = fmin(mt * strain_inv, p_cap);
    r_src[0] = vol * (0.09 * rho * w * k - p_lim);
    const double p_om = gam * rho * fmin(strain_inv, p_cap / fmax(mt, 1.0e-30));
    if (sst_use_log_omega) {
      const double diff_w = mu_mol + sig_w * mt;
      const double cd_t = 2.0 * (1.0 - f1) * rho * 0.856 * g0_dot_g1 / w;
      const double b_rw = beta * rho * w;
      const double src1 = diff_w * g1_sq + p_om / w + cd_t + b_rw * (tw - 1.0);
      r_src[1] = vol * (b_rw * phi[1] - src1);
    } else {
      const double cd = 2.0 * (1.0 - f1) * rho * 0.856 * g0_dot_g1 / w;
      const double src1 = p_om + fmax(cd, 0.0);
      const double lam1 = beta * rho * w + (-fmin(cd, 0.0)) / w;
      r_src[1] = vol * (lam1 * phi[1] - src1);
    }
  }
}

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

CudaLineSgsPreconditioner::CudaLineSgsPreconditioner(const DeviceMesh& dmesh, double gamma,
                                                     double R, LineSgsConfig cfg, int nv)
    : dmesh_(dmesh), gamma_(gamma), R_(R), cfg_(cfg), nv_(nv) {
  allocate();
}

CudaLineSgsPreconditioner::~CudaLineSgsPreconditioner() { release(); }

void CudaLineSgsPreconditioner::ensure_nv(int nv) {
  if (nv == nv_) return;
  release();
  nv_ = nv;
  allocate();
}

void CudaLineSgsPreconditioner::allocate() {
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  const std::size_t nn = static_cast<std::size_t>(nv_ * nv_);
  d_B_inv_ = alloc_dev<double>(nn * nc);
  d_K_ = alloc_dev<double>(nn * nc);
  d_U_ = alloc_dev<double>(nn * nc);
  d_diag_ = alloc_dev<double>(nn * nc);
  d_L_y_ = alloc_dev<double>(nn * nc);
  nnz_off_ = 0;
  if (dmesh_.d_off_ptr != nullptr && nc > 0) {
    check_cuda(cudaMemcpy(&nnz_off_, dmesh_.d_off_ptr + nc, sizeof(int), cudaMemcpyDeviceToHost),
               "read nnz_off");
  }
  d_off_blk_ = alloc_dev<double>(nn * static_cast<std::size_t>(std::max(nnz_off_, 1)));
  d_work_ = alloc_dev<double>(static_cast<std::size_t>(nv_) * nc);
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
                                      double ptc_diag, int flux_kind, bool enable_visc,
                                      double phys_diag, RotatingFrame mrf) {
  ensure_nv(5);
  const int nc = dmesh_.n_cells;
  const bool mrf_on = mrf.enabled();
  const double ox = mrf.omega[0], oy = mrf.omega[1], oz = mrf.omega[2];
  const double r0x = mrf.origin[0], r0y = mrf.origin[1], r0z = mrf.origin[2];
  k_build_blocks_d<<<grid_for(nc), kBlock>>>(
      nc, gamma_, R_, flux_kind, enable_visc, cfg_.diag_mult, ptc_diag, phys_diag,
      mrf_on, ox, oy, oz, r0x, r0y, r0z, dmesh_.d_cf_ptr,
      dmesh_.d_cf_face, dmesh_.d_cf_sign, dmesh_.d_face_owner, dmesh_.d_face_neighbour,
      dmesh_.d_face_nx, dmesh_.d_face_ny, dmesh_.d_face_nz, dmesh_.d_face_area,
      dmesh_.d_face_fx, dmesh_.d_face_fy, dmesh_.d_face_fz,
      dmesh_.d_face_d_owner, dmesh_.d_face_d_neighbour, dmesh_.d_cell_vol, d_prim, d_mu_eff,
      d_kappa_eff, d_dt, dmesh_.d_y_minus_face, dmesh_.d_y_minus_nb, dmesh_.d_y_minus_sign,
      dmesh_.d_y_plus_face, dmesh_.d_y_plus_nb, dmesh_.d_y_plus_sign, dmesh_.d_off_ptr,
      dmesh_.d_off_face, dmesh_.d_off_nb, dmesh_.d_off_sign, d_diag_, d_L_y_, d_U_, d_off_blk_);

  if (dmesh_.n_bnd_faces_desc > 0) {
    k_add_bnd_jacobian_d<<<grid_for(dmesh_.n_bnd_faces_desc), kBlock>>>(
        dmesh_.n_bnd_faces_desc, nc, gamma_, R_, flux_kind, enable_visc, cfg_.diag_mult,
        mrf_on, ox, oy, oz, r0x, r0y, r0z,
        dmesh_.d_bf_face, dmesh_.d_bf_kind, dmesh_.d_bf_p, dmesh_.d_bf_T, dmesh_.d_bf_u,
        dmesh_.d_bf_v, dmesh_.d_bf_w, dmesh_.d_bf_mrf_scale, dmesh_.d_face_owner, dmesh_.d_face_nx, dmesh_.d_face_ny,
        dmesh_.d_face_nz, dmesh_.d_face_area, dmesh_.d_face_fx, dmesh_.d_face_fy, dmesh_.d_face_fz,
        dmesh_.d_face_d_owner, d_prim, d_mu_eff, d_kappa_eff, d_diag_);
  }

  if (dmesh_.n_periodic_pairs > 0) {
    k_add_periodic_diag_d<<<grid_for(dmesh_.n_periodic_pairs), kBlock>>>(
        dmesh_.n_periodic_pairs, nc, gamma_, R_, flux_kind, enable_visc, cfg_.diag_mult,
        mrf_on, ox, oy, oz, r0x, r0y, r0z,
        dmesh_.d_per_face_a, dmesh_.d_per_face_b, dmesh_.d_per_cell_a, dmesh_.d_per_cell_b,
        dmesh_.d_per_rot, dmesh_.d_per_is_rot,
        dmesh_.d_face_nx, dmesh_.d_face_ny, dmesh_.d_face_nz, dmesh_.d_face_area,
        dmesh_.d_face_fx, dmesh_.d_face_fy, dmesh_.d_face_fz,
        dmesh_.d_face_d_owner, d_prim, d_mu_eff, d_kappa_eff, d_diag_);
  }

  if (dmesh_.n_lines > 0) {
    k_factorize_lines_d<5><<<grid_for(dmesh_.n_lines), kBlock>>>(
        dmesh_.n_lines, dmesh_.d_line_ptr, dmesh_.d_line_cells, d_diag_, d_L_y_, d_U_, d_B_inv_,
        d_K_);
  }
}

void CudaLineSgsPreconditioner::build_coupled(
    int nv, int turb_kind, bool sa_neg, bool sa_use_ft2, bool sst_use_log_omega,
    const double* d_prim, const double* d_mu_mol, const double* d_mu_eff,
    const double* d_kappa_eff, const double* d_grad_visc, const double* d_phi,
    const double* d_turb_grad_phi, const double* d_dt, double ptc_diag, int flux_kind,
    bool enable_visc, double phys_diag, RotatingFrame mrf) {
  if (nv <= 5 || turb_kind == 0) {
    build(d_prim, d_mu_eff, d_kappa_eff, d_dt, ptc_diag, flux_kind, enable_visc, phys_diag, mrf);
    return;
  }
  ensure_nv(nv);
  const int nc = dmesh_.n_cells;
  const bool mrf_on = mrf.enabled();
  const double ox = mrf.omega[0], oy = mrf.omega[1], oz = mrf.omega[2];
  const double r0x = mrf.origin[0], r0y = mrf.origin[1], r0z = mrf.origin[2];
  auto dispatch_build = [&]<int NV>() {
    k_build_coupled_blocks_d<NV><<<grid_for(nc), kBlock>>>(
        nc, turb_kind, sa_neg, sa_use_ft2, sst_use_log_omega, gamma_, R_, flux_kind, enable_visc,
        cfg_.diag_mult, ptc_diag, phys_diag, mrf_on, ox, oy, oz, r0x, r0y, r0z,
        dmesh_.d_cf_ptr, dmesh_.d_cf_face, dmesh_.d_cf_sign,
        dmesh_.d_face_owner, dmesh_.d_face_neighbour, dmesh_.d_face_nx, dmesh_.d_face_ny,
        dmesh_.d_face_nz, dmesh_.d_face_area, dmesh_.d_face_fx, dmesh_.d_face_fy, dmesh_.d_face_fz,
        dmesh_.d_face_d_owner, dmesh_.d_face_d_neighbour,
        dmesh_.d_cell_vol, dmesh_.d_wall_dist, d_prim, d_mu_mol, d_mu_eff, d_kappa_eff,
        d_grad_visc, d_phi, d_turb_grad_phi, d_dt, dmesh_.d_y_minus_face, dmesh_.d_y_minus_nb,
        dmesh_.d_y_minus_sign, dmesh_.d_y_plus_face, dmesh_.d_y_plus_nb, dmesh_.d_y_plus_sign,
        dmesh_.d_off_ptr, dmesh_.d_off_face, dmesh_.d_off_nb, dmesh_.d_off_sign, d_diag_, d_L_y_,
        d_U_, d_off_blk_);
    if (dmesh_.n_bnd_faces_desc > 0) {
      k_add_coupled_bnd_d<NV><<<grid_for(dmesh_.n_bnd_faces_desc), kBlock>>>(
          dmesh_.n_bnd_faces_desc, nc, turb_kind, sa_neg, sst_use_log_omega, gamma_, R_, flux_kind,
          enable_visc, cfg_.diag_mult, mrf_on, ox, oy, oz, r0x, r0y, r0z,
          dmesh_.d_bf_face, dmesh_.d_bf_kind, dmesh_.d_bf_p,
          dmesh_.d_bf_T, dmesh_.d_bf_u, dmesh_.d_bf_v, dmesh_.d_bf_w, dmesh_.d_bf_mrf_scale,
          dmesh_.d_bf_turb0_kind,
          dmesh_.d_bf_turb0_param, dmesh_.d_bf_turb0_has_bc, dmesh_.d_bf_turb1_kind,
          dmesh_.d_bf_turb1_param, dmesh_.d_bf_turb1_has_bc, dmesh_.d_face_owner, dmesh_.d_face_nx,
          dmesh_.d_face_ny, dmesh_.d_face_nz, dmesh_.d_face_area, dmesh_.d_face_fx,
          dmesh_.d_face_fy, dmesh_.d_face_fz, dmesh_.d_face_d_owner,
          dmesh_.d_wall_dist, d_prim, d_mu_mol, d_mu_eff, d_kappa_eff, d_grad_visc, d_phi, d_diag_);
    }
    if (dmesh_.n_periodic_pairs > 0) {
      k_add_coupled_periodic_d<NV><<<grid_for(dmesh_.n_periodic_pairs), kBlock>>>(
          dmesh_.n_periodic_pairs, nc, turb_kind, sa_neg, sst_use_log_omega, gamma_, R_, flux_kind,
          enable_visc, cfg_.diag_mult, mrf_on, ox, oy, oz, r0x, r0y, r0z,
          dmesh_.d_per_face_a, dmesh_.d_per_face_b,
          dmesh_.d_per_cell_a, dmesh_.d_per_cell_b,
          dmesh_.d_per_rot, dmesh_.d_per_is_rot, dmesh_.d_face_nx, dmesh_.d_face_ny,
          dmesh_.d_face_nz, dmesh_.d_face_area, dmesh_.d_face_fx, dmesh_.d_face_fy,
          dmesh_.d_face_fz, dmesh_.d_face_d_owner, dmesh_.d_wall_dist, d_prim,
          d_mu_mol, d_mu_eff, d_kappa_eff, d_grad_visc, d_phi, d_diag_);
    }
    if (dmesh_.n_lines > 0) {
      k_factorize_lines_d<NV><<<grid_for(dmesh_.n_lines), kBlock>>>(
          dmesh_.n_lines, dmesh_.d_line_ptr, dmesh_.d_line_cells, d_diag_, d_L_y_, d_U_, d_B_inv_,
          d_K_);
    }
  };
  if (nv == 6) dispatch_build.template operator()<6>();
  else dispatch_build.template operator()<7>();
}

void CudaLineSgsPreconditioner::apply(const double* d_rhs_fp64, double* d_sol_fp64) {
  const int nc = dmesh_.n_cells;
  const std::size_t n_tot = static_cast<std::size_t>(nv_) * static_cast<std::size_t>(nc);
  check_cuda(cudaMemset(d_work_, 0, n_tot * sizeof(double)), "zero line_sgs work");

  auto dispatch_apply = [&]<int NV>() {
    const int sweeps = cfg_.nsweeps > 0 ? cfg_.nsweeps : 1;
    for (int s = 0; s < sweeps; ++s) {
      for (int c = 0; c < dmesh_.n_line_colors; ++c) {
        const int beg = dmesh_.h_color_ptr[static_cast<std::size_t>(c)];
        const int cnt = dmesh_.h_color_ptr[static_cast<std::size_t>(c + 1)] - beg;
        if (cnt <= 0) continue;
        k_solve_color_lines_d<NV><<<grid_for(cnt), kBlock>>>(
            nc, beg, cnt, dmesh_.d_color_lines, dmesh_.d_line_ptr, dmesh_.d_line_cells,
            dmesh_.d_off_ptr, dmesh_.d_off_nb, d_off_blk_, d_B_inv_, d_K_, d_U_, d_rhs_fp64,
            d_work_);
      }
      for (int c = dmesh_.n_line_colors - 1; c >= 0; --c) {
        const int beg = dmesh_.h_color_ptr[static_cast<std::size_t>(c)];
        const int cnt = dmesh_.h_color_ptr[static_cast<std::size_t>(c + 1)] - beg;
        if (cnt <= 0) continue;
        k_solve_color_lines_d<NV><<<grid_for(cnt), kBlock>>>(
            nc, beg, cnt, dmesh_.d_color_lines, dmesh_.d_line_ptr, dmesh_.d_line_cells,
            dmesh_.d_off_ptr, dmesh_.d_off_nb, d_off_blk_, d_B_inv_, d_K_, d_U_, d_rhs_fp64,
            d_work_);
      }
    }
  };
  if (nv_ == 5) dispatch_apply.template operator()<5>();
  else if (nv_ == 6) dispatch_apply.template operator()<6>();
  else dispatch_apply.template operator()<7>();

  check_cuda(cudaMemcpy(d_sol_fp64, d_work_, n_tot * sizeof(double), cudaMemcpyDeviceToDevice),
             "copy line_sgs sol");
}

}  // namespace rans::cuda
