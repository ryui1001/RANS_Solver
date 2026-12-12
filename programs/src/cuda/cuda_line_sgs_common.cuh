// ============================================================================
// ① 役割 (Role):
//    CudaLineSgsPreconditioner の内部共有デバイス関数（1次流束・薄層粘性・
//    5x5 数値ヤコビアン・CUDA ユーティリティ）およびカーネルランチャ宣言を提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::cuda::detail::launch_line_sgs_mean_build / coupled_interior / coupled_bc
//    - rans::cuda::detail::launch_line_sgs_factorize / apply
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#pragma once

#include "rans/cuda/cuda_line_sgs.hpp"

#include <cuda_runtime.h>

#include <algorithm>
#include <cmath>
#include <string>

#include "rans/core/state.hpp"

namespace rans::cuda::detail {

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

void launch_line_sgs_mean_build(
    const DeviceMesh& dmesh, double gamma, double R, const LineSgsConfig& cfg,
    const double* d_prim, const double* d_mu_eff, const double* d_kappa_eff, const double* d_dt,
    double ptc_diag, int flux_kind, bool enable_visc, double phys_diag, RotatingFrame mrf,
    double* d_diag, double* d_L_y, double* d_U, double* d_off_blk);

void launch_line_sgs_coupled_interior(
    int nv, const DeviceMesh& dmesh, int turb_kind, bool sa_neg, bool sa_use_ft2,
    bool sst_use_log_omega, double gamma, double R, const LineSgsConfig& cfg,
    const double* d_prim, const double* d_mu_mol, const double* d_mu_eff,
    const double* d_kappa_eff, const double* d_grad_visc, const double* d_phi,
    const double* d_turb_grad_phi, const double* d_dt, double ptc_diag, int flux_kind,
    bool enable_visc, double phys_diag, RotatingFrame mrf,
    double* d_diag, double* d_L_y, double* d_U, double* d_off_blk);

void launch_line_sgs_coupled_bc(
    int nv, const DeviceMesh& dmesh, int turb_kind, bool sa_neg, bool sst_use_log_omega,
    double gamma, double R, const LineSgsConfig& cfg, const double* d_prim,
    const double* d_mu_mol, const double* d_mu_eff, const double* d_kappa_eff,
    const double* d_grad_visc, const double* d_phi, int flux_kind, bool enable_visc,
    RotatingFrame mrf, double* d_diag);

void launch_line_sgs_factorize(int nv, const DeviceMesh& dmesh, const double* d_diag,
                               const double* d_L_y, const double* d_U, double* d_B_inv,
                               double* d_K);

void launch_line_sgs_apply(int nv, const DeviceMesh& dmesh, const LineSgsConfig& cfg,
                           const double* d_off_blk, const double* d_B_inv, const double* d_K,
                           const double* d_U, const double* d_rhs_fp64, double* d_work,
                           double* d_sol_fp64);

}  // namespace rans::cuda::detail
