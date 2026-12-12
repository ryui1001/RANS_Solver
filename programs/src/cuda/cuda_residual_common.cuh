#pragma once
// ============================================================================
// ① 役割 (Role):
//    CudaResidualEvaluator 用の共通デバイス数値流束・粘性流束・MRF 補助関数と
//    分割カーネル起動ラッパの内部ヘッダ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - slau_flux_d / viscous_flux_d / alpha_damping_grad_d / wall_deriv_g2_d / g3_d
//    - detail::launch_residual_prim_grad / launch_residual_flux / launch_residual_bc_gather
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include <cuda_runtime.h>

#include <cmath>

#include "rans/cuda/cuda_residual.hpp"

namespace rans::cuda::detail {

constexpr int kResBlock = 256;
inline int res_grid(int n) { return (n + kResBlock - 1) / kResBlock; }

__device__ inline double beta_plus_d(double m) {
  if (m >= 1.0) return 1.0;
  if (m <= -1.0) return 0.0;
  return 0.25 * (2.0 - m) * (m + 1.0) * (m + 1.0);
}

__device__ inline double beta_minus_d(double m) {
  if (m >= 1.0) return 0.0;
  if (m <= -1.0) return 1.0;
  return 0.25 * (2.0 + m) * (m - 1.0) * (m - 1.0);
}

__device__ inline void mrf_vel_d(bool mrf_on, double ox, double oy, double oz,
                                 double r0x, double r0y, double r0z,
                                 double x, double y, double z,
                                 double& vgx, double& vgy, double& vgz) {
  if (!mrf_on) {
    vgx = 0.0;
    vgy = 0.0;
    vgz = 0.0;
    return;
  }
  const double rx = x - r0x;
  const double ry = y - r0y;
  const double rz = z - r0z;
  vgx = oy * rz - oz * ry;
  vgy = oz * rx - ox * rz;
  vgz = ox * ry - oy * rx;
}

__device__ inline void slau_flux_d(double gamma, int flux_kind,
                                   double rL, double uL, double vL, double wL, double pL,
                                   double rR, double uR, double vR, double wR, double pR,
                                   double nx, double ny, double nz, double area,
                                   double vgx, double vgy, double vgz,
                                   double f_out[5], double& sr_out) {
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
  const double bL = beta_plus_d(mL);
  const double bR = beta_minus_d(mR);
  double p_face = 0.5 * (pL + pR) + 0.5 * (bL - bR) * (pL - pR);
  if (flux_kind == 1) {
    // SLAU2 (Kitamura & Shima 2013)
    const double rho_avg = 0.5 * (rL + rR);
    p_face += qbar * (bL + bR - 1.0) * rho_avg * aF;
  } else {
    // SLAU (Shima & Kitamura 2009)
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
  const double vn_avg = 0.5 * (vnL + vnR);
  sr_out = (fabs(vn_avg) + aF) * area;
}

__device__ inline void alpha_damping_grad_d(double gLx, double gLy, double gLz,
                                            double gRx, double gRy, double gRz,
                                            double qL, double qR,
                                            double ex, double ey, double ez,
                                            double nx, double ny, double nz,
                                            double& gx, double& gy, double& gz) {
  constexpr double kAlpha = 4.0 / 3.0;
  const double ax = 0.5 * (gLx + gRx);
  const double ay = 0.5 * (gLy + gRy);
  const double az = 0.5 * (gLz + gRz);
  const double elen = sqrt(ex * ex + ey * ey + ez * ez);
  const double edotn = ex * nx + ey * ny + ez * nz;
  const double deff = fmax(fabs(edotn), 0.05 * elen);
  if (deff > 1e-30) {
    const double sgn = (edotn >= 0.0) ? 1.0 : -1.0;
    const double jump = (qR - qL) - (ax * ex + ay * ey + az * ez);
    const double coeff = (kAlpha * sgn / deff) * jump;
    gx = ax + coeff * nx;
    gy = ay + coeff * ny;
    gz = az + coeff * nz;
  } else {
    gx = ax;
    gy = ay;
    gz = az;
  }
}

__device__ inline void viscous_flux_d(double nx, double ny, double nz, double area,
                                      const double gu[3], const double gv[3], const double gw[3],
                                      const double gT[3], double uf, double vf, double wf,
                                      double mu, double kappa, double fv[5]) {
  const double div = gu[0] + gv[1] + gw[2];
  const double txx = mu * (2.0 * gu[0] - (2.0 / 3.0) * div);
  const double tyy = mu * (2.0 * gv[1] - (2.0 / 3.0) * div);
  const double tzz = mu * (2.0 * gw[2] - (2.0 / 3.0) * div);
  const double txy = mu * (gu[1] + gv[0]);
  const double txz = mu * (gu[2] + gw[0]);
  const double tyz = mu * (gv[2] + gw[1]);
  const double mx = txx * nx + txy * ny + txz * nz;
  const double my = txy * nx + tyy * ny + tyz * nz;
  const double mz = txz * nx + tyz * ny + tzz * nz;
  const double work = uf * mx + vf * my + wf * mz;
  const double qn = -kappa * (gT[0] * nx + gT[1] * ny + gT[2] * nz);
  fv[0] = 0.0;
  fv[1] = mx * area;
  fv[2] = my * area;
  fv[3] = mz * area;
  fv[4] = (work - qn) * area;
}

__device__ inline double wall_deriv_g2_d(double phi_w, double phi1, double d1, double phi2,
                                         double d2, bool has2) {
  if (!has2 || !(d2 > d1)) return (phi1 - phi_w) / d1;
  const double h1 = 2.0 * d1;
  const double h2 = 2.0 * (d2 - h1);
  if (!(h2 > 0.0)) return (phi1 - phi_w) / d1;
  const double a00 = 0.5 * h1;
  const double a01 = (1.0 / 3.0) * h1 * h1;
  const double a10 = h1 + 0.5 * h2;
  const double a11 = h1 * h1 + h1 * h2 + (1.0 / 3.0) * h2 * h2;
  const double det = a00 * a11 - a01 * a10;
  if (fabs(det) < 1e-300) return (phi1 - phi_w) / d1;
  return ((phi1 - phi_w) * a11 - (phi2 - phi_w) * a01) / det;
}

__device__ inline double wall_deriv_g3_d(double phi_w, double phi1, double d1, double phi2,
                                         double d2, double phi3, double d3) {
  if (!(d2 > d1) || !(d3 > d2)) return wall_deriv_g2_d(phi_w, phi1, d1, phi2, d2, d2 > d1);
  double w[3];
  w[0] = 2.0 * d1;
  w[1] = 2.0 * (d2 - d1) - w[0];
  w[2] = 2.0 * (d3 - d2) - w[1];
  double M[3][3];
  double rhs[3] = {phi1 - phi_w, phi2 - phi_w, phi3 - phi_w};
  double lo = 0.0;
  for (int j = 0; j < 3; ++j) {
    const double h = w[j];
    const double A = lo, B = lo + h;
    if (!(h > 0.0) || !(B > A)) return wall_deriv_g2_d(phi_w, phi1, d1, phi2, d2, true);
    M[j][0] = ((B * B - A * A) * 0.5) / h;
    M[j][1] = ((B * B * B - A * A * A) / 3.0) / h;
    M[j][2] = ((B * B * B * B - A * A * A * A) * 0.25) / h;
    lo = B;
  }
  const double det = M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
                     M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
                     M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
  if (fabs(det) < 1e-300) return wall_deriv_g2_d(phi_w, phi1, d1, phi2, d2, true);
  const double num = rhs[0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
                     M[0][1] * (rhs[1] * M[2][2] - M[1][2] * rhs[2]) +
                     M[0][2] * (rhs[1] * M[2][1] - M[1][1] * rhs[2]);
  const double b = num / det;
  return isfinite(b) ? b : wall_deriv_g2_d(phi_w, phi1, d1, phi2, d2, true);
}

void launch_residual_prim_grad(const DeviceMesh& dm, const ResidualConfig& cfg,
                               double inv_total_vol, const double* d_U_soa,
                               const double* d_mu_t, const double* d_kappa_t,
                               double* d_prim, double* d_mu_mol, double* d_mu_eff,
                               double* d_kappa_eff, double* d_grad_muscl, double* d_grad_visc,
                               double* d_gn_buf, double* d_vk_scale2, double* d_phi,
                               bool force_visc_grad);

void launch_residual_eff_visc(int nc, double cp_over_pr, const double* d_mu_mol,
                              const double* d_mu_t, const double* d_kappa_t,
                              double* d_mu_eff, double* d_kappa_eff);

void launch_residual_interior_periodic(const DeviceMesh& dm, const ResidualConfig& cfg,
                                       const double* d_prim, const double* d_mu_eff,
                                       const double* d_kappa_eff, const double* d_grad_muscl,
                                       const double* d_grad_visc, const double* d_phi,
                                       double* d_face_flux, double* d_face_sr);

void launch_residual_bc_and_gather(const DeviceMesh& dm, const ResidualConfig& cfg,
                                   const double* d_prim, const double* d_mu_mol,
                                   const double* d_mu_eff, const double* d_kappa_eff,
                                   const double* d_grad_visc, double* d_face_flux,
                                   double* d_face_sr, double* d_R_soa, double* d_dt,
                                   bool compute_dt);

}  // namespace rans::cuda::detail
