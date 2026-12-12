#pragma once
// ============================================================================
// ① 役割 (Role):
//    GPU 乱流輸送（SA / SA-neg / SST k-ω / k-ln(ω)）の共通デバイス定数・
//    クロージャ関数およびモデル別カーネル起動ラッパの内部ヘッダ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - SA/SST デバイス定数・vorticity_mag_3d / strain_inv_3d / eval_turb_bc_value
//    - detail::launch_sa_eddy_visc / launch_sa_residual
//    - detail::launch_sst_eddy_visc / launch_sst_residual
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3, §5
// ============================================================================
#include <cuda_runtime.h>

#include <cfloat>
#include <cmath>

#include "rans/cuda/cuda_turb_transport.hpp"

namespace rans::cuda::detail {

// Device constants & math helpers matching SaModel / SstModel / GradientBank
// ============================================================================
constexpr double kTiny = DBL_MIN;
constexpr double kPrT = 0.90;

// SA constants
constexpr double kSaCb1 = 0.1355;
constexpr double kSaSigma = 2.0 / 3.0;
constexpr double kSaCb2 = 0.622;
constexpr double kSaKappa = 0.41;
constexpr double kSaCw2 = 0.3;
constexpr double kSaCv1 = 7.1;
constexpr double kSaCt3 = 1.2;
constexpr double kSaCt4 = 0.5;
constexpr double kSaCn1 = 16.0;
constexpr double kSaCw1 = kSaCb1 / (kSaKappa * kSaKappa) + (1.0 + kSaCb2) / kSaSigma;

// SST constants
constexpr double kSstSigmaK1 = 0.85;
constexpr double kSstSigmaW1 = 0.5;
constexpr double kSstBeta1 = 0.075;
constexpr double kSstSigmaK2 = 1.0;
constexpr double kSstSigmaW2 = 0.856;
constexpr double kSstBeta2 = 0.0828;
constexpr double kSstBetaStar = 0.09;
constexpr double kSstSqrtBetaStar = 0.3;
constexpr double kSstKappa = 0.41;
constexpr double kSstA1 = 0.31;
constexpr double kSstGamma1 =
    kSstBeta1 / kSstBetaStar - kSstSigmaW1 * kSstKappa * kSstKappa / kSstSqrtBetaStar;
constexpr double kSstGamma2 =
    kSstBeta2 / kSstBetaStar - kSstSigmaW2 * kSstKappa * kSstKappa / kSstSqrtBetaStar;
constexpr double kSstProdLimit = 20.0;
constexpr double kSstCdFloor = 1.0e-20;
constexpr double kSstMinOmega = 1.0e-10;
constexpr double kSstMinLogOmega = -30.0;
constexpr double kSstMaxLogOmega = 50.0;

__device__ inline double d_max(double a, double b) { return a > b ? a : b; }
__device__ inline double d_min(double a, double b) { return a < b ? a : b; }
__device__ inline double d_clamp(double x, double lo, double hi) {
  return x < lo ? lo : (x > hi ? hi : x);
}

__device__ inline void mrf_vel_t(double ox, double oy, double oz, double r0x, double r0y,
                                 double r0z, double x, double y, double z, double& vgx,
                                 double& vgy, double& vgz) {
  const double rx = x - r0x, ry = y - r0y, rz = z - r0z;
  vgx = oy * rz - oz * ry;
  vgy = oz * rx - ox * rz;
  vgz = ox * ry - oy * rx;
}

__device__ inline double vorticity_mag_3d(const double gu[3], const double gv[3],
                                          const double gw[3]) {
  const double wx = gw[1] - gv[2];
  const double wy = gu[2] - gw[0];
  const double wz = gv[0] - gu[1];
  return sqrt(wx * wx + wy * wy + wz * wz);
}

__device__ inline double strain_inv_3d(const double gu[3], const double gv[3],
                                       const double gw[3]) {
  const double div = gu[0] + gv[1] + gw[2];
  const double sxy = gu[1] + gv[0];
  const double sxz = gu[2] + gw[0];
  const double syz = gv[2] + gw[1];
  return 2.0 * (gu[0] * gu[0] + gv[1] * gv[1] + gw[2] * gw[2]) +
         sxy * sxy + sxz * sxz + syz * syz - (2.0 / 3.0) * div * div;
}

__device__ inline double sa_fv1(double chi) {
  const double x = d_max(chi, 0.0);
  if (x == 0.0) return 0.0;
  const double r = kSaCv1 / x;
  return 1.0 / (1.0 + r * r * r);
}

__device__ inline double sa_fn(double chi) {
  if (chi >= 0.0) return 1.0;
  if (fabs(chi) > 1.0e4) {
    const double inv = kSaCn1 / (chi * chi * chi);
    return (inv + 1.0) / (inv - 1.0);
  }
  const double c3 = chi * chi * chi;
  return (kSaCn1 + c3) / (kSaCn1 - c3);
}

__device__ inline double sst_f2(double k, double omega, double d, double nu) {
  const double k_pos = d_max(k, 0.0);
  const double w_pos = d_max(omega, kSstMinOmega);
  const double d_pos = d_max(d, kTiny);
  const double term1 = 2.0 * sqrt(k_pos) / (kSstBetaStar * w_pos * d_pos);
  const double term2 = 500.0 * nu / (d_pos * d_pos * w_pos);
  const double arg2 = d_max(term1, term2);
  return tanh(arg2 * arg2);
}

__device__ inline double sst_f1(double k, double omega, double d, double nu, double rho,
                                double grad_k_dot_grad_w) {
  const double k_pos = d_max(k, 0.0);
  const double w_pos = d_max(omega, kSstMinOmega);
  const double d_pos = d_max(d, kTiny);
  const double d2 = d_pos * d_pos;
  const double cd_kw = d_max(2.0 * rho * kSstSigmaW2 * grad_k_dot_grad_w / w_pos, kSstCdFloor);
  const double term1 = sqrt(k_pos) / (kSstBetaStar * w_pos * d_pos);
  const double term2 = 500.0 * nu / (d2 * w_pos);
  const double term3 = 4.0 * rho * kSstSigmaW2 * k_pos / (cd_kw * d2);
  const double arg1 = d_min(d_max(term1, term2), term3);
  const double arg1_2 = arg1 * arg1;
  return tanh(arg1_2 * arg1_2);
}

__device__ inline double sst_eddy_visc(double rho, double k, double omega, double vort_mag,
                                       double f2) {
  const double k_pos = d_max(k, 0.0);
  const double w_pos = d_max(omega, kSstMinOmega);
  const double denom = d_max(kSstA1 * w_pos, fabs(vort_mag) * f2);
  return rho * kSstA1 * k_pos / d_max(denom, kTiny);
}

__device__ inline double eval_turb_bc_value(int kind, double param, double phi_o,
                                            double nu_o, double d_wall_o) {
  switch (kind) {
    case 0:  // Preserve
      return phi_o;
    case 1:  // WallZero
      return 0.0;
    case 2:  // InletRatio
      return param * nu_o;
    case 3:  // InletFixed
      return param;
    case 4:  // WallOmega
      return 60.0 * nu_o / (param * d_wall_o * d_wall_o);
    case 5:  // WallLogOmega
      return log(60.0 * nu_o / (param * d_wall_o * d_wall_o));
    default:
      return phi_o;
  }
}

// ============================================================================
// Kernels
// ============================================================================

void launch_sa_eddy_visc(const DeviceMesh& dmesh, double cp_over_prt,
                         const double* d_prim, const double* d_mu_mol, const double* d_phi,
                         double* d_mu_t, double* d_kappa_t);

void launch_sa_residual(const DeviceMesh& dmesh, const TurbTransportConfig& cfg,
                        const double* d_prim, const double* d_mu_mol, const double* d_grad_visc,
                        const double* d_phi, const double* d_grad_phi,
                        double* d_src, double* d_lam, double* d_face_flux);

void launch_sst_eddy_visc(const DeviceMesh& dmesh, const TurbTransportConfig& cfg,
                          double cp_over_prt, const double* d_prim, const double* d_mu_mol,
                          const double* d_grad_visc, const double* d_phi,
                          double* d_mu_t, double* d_kappa_t);

void launch_sst_residual(const DeviceMesh& dmesh, const TurbTransportConfig& cfg,
                         const double* d_prim, const double* d_mu_mol, const double* d_grad_visc,
                         const double* d_phi, const double* d_grad_phi,
                         double* d_src, double* d_lam, double* d_diff,
                         double* d_grad_rho, double* d_grad_diff, double* d_face_flux);

void launch_scalar_grad(const DeviceMesh& dmesh, const double* d_field, double* d_grad_out);

}  // namespace rans::cuda::detail
