// ============================================================================
// ① 役割 (Role):
//    GPU 常駐の FP64 SoA 乱流粘性クロージャおよび乱流スカラー輸送残差評価器
//    （SA / SA-neg、SST k-ω / k-ln(ω)）を実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CudaTurbTransport::compute_eddy_viscosity(): μ_t, κ_t の GPU 計算
//    - CudaTurbTransport::evaluate_residual_on_device():
//      WLSQ 勾配・SA/SST 生成破壊項・一次風上対流＋拡散流束・セル残差集約
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3, §5
// ============================================================================
#include "rans/cuda/cuda_turb_transport.hpp"

#include <cuda_runtime.h>

#include <cfloat>
#include <cmath>
#include <stdexcept>
#include <string>

#include "rans/core/state.hpp"

namespace rans::cuda {
namespace {

inline void cuda_check(cudaError_t err, const char* what) {
  if (err != cudaSuccess) {
    throw SolverError(ErrCode::InvalidParameter,
                      std::string("CUDA error in CudaTurbTransport (") + what + "): " +
                          cudaGetErrorString(err));
  }
}

template <typename T>
T* dev_alloc(std::size_t n) {
  if (n == 0) return nullptr;
  T* ptr = nullptr;
  cuda_check(cudaMalloc(&ptr, n * sizeof(T)), "cudaMalloc");
  return ptr;
}

template <typename T>
void dev_free(T*& ptr) noexcept {
  if (ptr) {
    cudaFree(ptr);
    ptr = nullptr;
  }
}

// ============================================================================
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
__global__ void k_sa_eddy_visc(int nc, double cp_over_prt,
                               const double* __restrict__ prim,
                               const double* __restrict__ mu_mol,
                               const double* __restrict__ phi,
                               double* __restrict__ mu_t,
                               double* __restrict__ kappa_t) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double rho = d_max(prim[0 * nc + c], kTiny);
  const double nu = mu_mol[c] / rho;
  const double nh = phi[c];
  const double chi = nh / d_max(nu, kTiny);
  const double mt = rho * d_max(nh, 0.0) * sa_fv1(chi);
  mu_t[c] = mt;
  kappa_t[c] = cp_over_prt * mt;
}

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
__global__ void k_scalar_grad(int nc, const int* __restrict__ ls_ptr,
                              const int* __restrict__ ls_nb,
                              const double* __restrict__ ls_w,
                              const int* __restrict__ ls_rank,
                              const double* __restrict__ f,
                              double* __restrict__ grad) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  if (ls_rank[c] <= 0) {
    grad[0 * nc + c] = 0.0;
    grad[1 * nc + c] = 0.0;
    grad[2 * nc + c] = 0.0;
    return;
  }
  const int pb = ls_ptr[c];
  const int pe = ls_ptr[c + 1];
  const double fc = f[c];
  double gx = 0.0, gy = 0.0, gz = 0.0;
  for (int p = pb; p < pe; ++p) {
    const double df = f[ls_nb[p]] - fc;
    gx += ls_w[3 * p + 0] * df;
    gy += ls_w[3 * p + 1] * df;
    gz += ls_w[3 * p + 2] * df;
  }
  grad[0 * nc + c] = gx;
  grad[1 * nc + c] = gy;
  grad[2 * nc + c] = gz;
}

// SA cell sources (src[c], lam[c])
__global__ void k_sa_sources(int nc, bool use_ft2, bool sa_neg,
                             const double* __restrict__ prim,
                             const double* __restrict__ mu_mol,
                             const double* __restrict__ grad_visc,
                             const double* __restrict__ wall_dist,
                             const double* __restrict__ phi,
                             const double* __restrict__ grad_phi,
                             double* __restrict__ src_out,
                             double* __restrict__ lam_out) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double rho = d_max(prim[0 * nc + c], kTiny);
  const double nu = mu_mol[c] / rho;
  const double d = d_max(wall_dist[c], kTiny);
  const double d2 = d * d;
  const double gu[3] = {grad_visc[0 * nc + c], grad_visc[1 * nc + c], grad_visc[2 * nc + c]};
  const double gv[3] = {grad_visc[3 * nc + c], grad_visc[4 * nc + c], grad_visc[5 * nc + c]};
  const double gw[3] = {grad_visc[6 * nc + c], grad_visc[7 * nc + c], grad_visc[8 * nc + c]};
  const double omega = vorticity_mag_3d(gu, gv, gw);

  const double nh = phi[c];
  const double gx = grad_phi[0 * nc + c];
  const double gy = grad_phi[1 * nc + c];
  const double gz = grad_phi[2 * nc + c];
  const double grad_sq = gx * gx + gy * gy + gz * gz;

  if (sa_neg && nh < 0.0) {
    const double cb1_eff = use_ft2 ? kSaCb1 * (1.0 - kSaCt3) : kSaCb1;
    src_out[c] = cb1_eff * omega * nh + (kSaCb2 / kSaSigma) * grad_sq;
    lam_out[c] = -kSaCw1 * nh / d2;
    return;
  }

  const double nh_pos = sa_neg ? nh : d_max(nh, 0.0);
  const double chi = nh_pos / d_max(nu, kTiny);
  const double fv1 = sa_fv1(chi);
  const double fv2 = 1.0 - chi / (1.0 + chi * fv1);
  const double ft2 = use_ft2 ? kSaCt3 * exp(-kSaCt4 * chi * chi) : 0.0;

  const double k2d2 = kSaKappa * kSaKappa * d2;
  const double s_hat_raw = omega + nh_pos * fv2 / k2d2;
  const double s_hat = use_ft2 ? s_hat_raw : d_max(s_hat_raw, 0.3 * omega);
  const double active = d_min(1.0, d_max(0.0, s_hat / kTiny));
  const double r = d_min(10.0, nh_pos / (d_max(s_hat, kTiny) * k2d2)) * active;
  const double r3 = r * r * r;
  const double g = r + kSaCw2 * (r3 * r3 - r);
  const double g3 = g * g * g;
  const double cw3_6 = 64.0;
  const double fw = g * pow((1.0 + cw3_6) / (g3 * g3 + cw3_6), 1.0 / 6.0);

  const double nh_over_d = nh_pos / d;
  src_out[c] = kSaCb1 * (1.0 - ft2) * s_hat * nh_pos +
               (kSaCb1 / (kSaKappa * kSaKappa)) * ft2 * nh_over_d * nh_over_d +
               (kSaCb2 / kSaSigma) * grad_sq;
  lam_out[c] = kSaCw1 * fw * nh_pos / d2;
}

// SST cell sources & diffusivities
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
__global__ void k_sa_interior_faces(int n_int, int nc, bool sa_neg,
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
                                    const double* __restrict__ mu_mol,
                                    const double* __restrict__ phi,
                                    int mrf_en, double ox, double oy, double oz,
                                    double r0x, double r0y, double r0z,
                                    double* __restrict__ face_flux) {
  const int f = blockIdx.x * blockDim.x + threadIdx.x;
  if (f >= n_int) return;
  const int o = f_owner[f];
  const int n = f_nb[f];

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
  const double mdot = (uf * f_nx[f] + vf * f_ny[f] + wf * f_nz[f]) * area;

  const double rho_o = d_max(prim[0 * nc + o], kTiny);
  const double rho_n = d_max(prim[0 * nc + n], kTiny);
  const double nu_f = 0.5 * (mu_mol[o] / rho_o + mu_mol[n] / rho_n);
  const double phi_o = phi[o];
  const double phi_n = phi[n];
  const double nh_f = 0.5 * (phi_o + phi_n);
  const double fn_f = sa_neg ? sa_fn(nh_f / d_max(nu_f, kTiny)) : 1.0;
  const double dist = d_max(f_do[f] + f_dn[f], 1.0e-30);
  const double diff = ((nu_f + fn_f * nh_f) / kSaSigma) * (area / dist);

  const double conv_o = d_max(mdot, 0.0);
  const double conv_e = d_min(mdot, 0.0);
  face_flux[f] = (conv_o + diff) * phi_o + (conv_e - diff) * phi_n;
}

__global__ void k_sa_periodic_faces(int n_per, int nc, bool sa_neg,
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
                                    const double* __restrict__ mu_mol,
                                    const double* __restrict__ phi,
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
    face_flux[fa] = 0.0;
    face_flux[fb] = 0.0;
    return;
  }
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
  const double mdot = (uf * f_nx[fa] + vf * f_ny[fa] + wf * f_nz[fa]) * area;

  const double rho_a = d_max(prim[0 * nc + ca], kTiny);
  const double rho_b = d_max(prim[0 * nc + cb], kTiny);
  const double nu_f = 0.5 * (mu_mol[ca] / rho_a + mu_mol[cb] / rho_b);
  const double phi_a = phi[ca];
  const double phi_b = phi[cb];
  const double nh_f = 0.5 * (phi_a + phi_b);
  const double fn_f = sa_neg ? sa_fn(nh_f / d_max(nu_f, kTiny)) : 1.0;
  const double dist = d_max(f_do[fa] + f_do[fb], 1.0e-30);
  const double diff = ((nu_f + fn_f * nh_f) / kSaSigma) * (area / dist);

  const double flux = (d_max(mdot, 0.0) + diff) * phi_a + (d_min(mdot, 0.0) - diff) * phi_b;
  face_flux[fa] = flux;
  face_flux[fb] = -flux;
}

__global__ void k_sa_boundary_faces(int n_bf, int nc, bool sa_neg,
                                    const int* __restrict__ bf_face,
                                    const int* __restrict__ bf_t0_kind,
                                    const double* __restrict__ bf_t0_param,
                                    const int* __restrict__ bf_t0_has_bc,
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
                                    const double* __restrict__ wall_dist,
                                    const double* __restrict__ phi,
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
  const double mdot = (uf * f_nx[f] + vf * f_ny[f] + wf * f_nz[f]) * area;

  const double rho_o = d_max(prim[0 * nc + o], kTiny);
  const double nu_o = mu_mol[o] / rho_o;
  const double phi_o = phi[o];
  const double h = static_cast<double>(bf_t0_has_bc[b]);
  const double face_ext =
      eval_turb_bc_value(bf_t0_kind[b], bf_t0_param[b], phi_o, nu_o, wall_dist[o]);

  const double fn_f = sa_neg ? sa_fn(face_ext / d_max(nu_o, kTiny)) : 1.0;
  const double dist = d_max(f_do[f], 1.0e-30);
  const double coef = ((nu_o + fn_f * face_ext) / kSaSigma) * (area / dist);
  const double diff = h * coef;
  const double conv_o = d_max(mdot, 0.0) + (1.0 - h) * d_min(mdot, 0.0);
  const double conv_e = h * d_min(mdot, 0.0);

  face_flux[f] = (conv_o + diff) * phi_o + (conv_e - diff) * face_ext;
}

// ============================================================================
// SST Face Flux Kernels (matches ScalarTransport::assemble_multi_face_flux)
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
__global__ void k_turb_gather(int nc, int nf, int ns,
                              const int* __restrict__ cf_ptr,
                              const int* __restrict__ cf_face,
                              const double* __restrict__ cf_sign,
                              const double* __restrict__ cell_vol,
                              const double* __restrict__ phi,
                              const double* __restrict__ src,
                              const double* __restrict__ lam,
                              const double* __restrict__ face_flux,
                              double* __restrict__ R_turb) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const int pb = cf_ptr[c];
  const int pe = cf_ptr[c + 1];
  const double vol = cell_vol[c];
  for (int s = 0; s < ns; ++s) {
    double acc = 0.0;
    const double* ff = &face_flux[s * nf];
    for (int p = pb; p < pe; ++p) {
      acc += cf_sign[p] * ff[cf_face[p]];
    }
    acc += vol * (lam[s * nc + c] * phi[s * nc + c] - src[s * nc + c]);
    R_turb[s * nc + c] = acc;
  }
}

}  // namespace

// ============================================================================
// CudaTurbTransport lifecycle & API
// ============================================================================
CudaTurbTransport::CudaTurbTransport(const DeviceMesh& dmesh, TurbTransportConfig cfg)
    : dmesh_(dmesh), cfg_(cfg) {
  ns_ = n_scalars();
  if (ns_ > 0 && dmesh_.d_wall_dist == nullptr) {
    throw SolverError(ErrCode::InvalidParameter,
                      "CudaTurbTransport requires DeviceMesh uploaded with WallDistanceField");
  }
  allocate();
}

CudaTurbTransport::~CudaTurbTransport() { release(); }

void CudaTurbTransport::allocate() {
  if (ns_ <= 0) return;
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  const std::size_t nf = static_cast<std::size_t>(dmesh_.n_faces);
  d_grad_phi_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * 3 * nc);
  d_src_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * nc);
  d_lam_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * nc);
  d_face_flux_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * nf);
  if (cfg_.model == TurbModelKind::Sst) {
    d_diff_ = dev_alloc<double>(2 * nc);
    d_grad_rho_ = dev_alloc<double>(3 * nc);
    d_grad_diff_ = dev_alloc<double>(6 * nc);
  }
}

void CudaTurbTransport::release() noexcept {
  dev_free(d_grad_phi_);
  dev_free(d_src_);
  dev_free(d_lam_);
  dev_free(d_diff_);
  dev_free(d_grad_rho_);
  dev_free(d_grad_diff_);
  dev_free(d_face_flux_);
}

void CudaTurbTransport::compute_eddy_viscosity(const double* d_prim, const double* d_mu_mol,
                                               const double* d_grad_visc, const double* d_phi,
                                               double* d_mu_t, double* d_kappa_t) const {
  if (ns_ <= 0) return;
  const int nc = dmesh_.n_cells;
  const int blk = 256;
  const int grd = (nc + blk - 1) / blk;
  const double cp = cfg_.gamma * cfg_.R / (cfg_.gamma - 1.0);
  const double cp_over_prt = cp / kPrT;

  if (cfg_.model == TurbModelKind::Sa) {
    k_sa_eddy_visc<<<grd, blk>>>(nc, cp_over_prt, d_prim, d_mu_mol, d_phi, d_mu_t, d_kappa_t);
  } else if (cfg_.model == TurbModelKind::Sst) {
    k_sst_eddy_visc<<<grd, blk>>>(nc, cp_over_prt, cfg_.sst_use_log_omega, d_prim, d_mu_mol,
                                  d_grad_visc, dmesh_.d_wall_dist, d_phi, d_mu_t, d_kappa_t);
  }
}

void CudaTurbTransport::evaluate_residual_on_device(const double* d_prim, const double* d_mu_mol,
                                                    const double* d_grad_visc, const double* d_phi,
                                                    double* d_R_turb) {
  if (ns_ <= 0) return;
  const int nc = dmesh_.n_cells;
  const int nf = dmesh_.n_faces;
  const int n_int = dmesh_.n_interior_faces;
  const int n_per = dmesh_.n_periodic_pairs;
  const int n_bf = dmesh_.n_bnd_faces_desc;
  const int blk = 256;
  const int grd_c = (nc + blk - 1) / blk;

  // 1. Gradients of turbulence scalars via Householder-QR WLSQ weights
  for (int s = 0; s < ns_; ++s) {
    k_scalar_grad<<<grd_c, blk>>>(nc, dmesh_.d_ls_ptr, dmesh_.d_ls_nb, dmesh_.d_ls_w,
                                  dmesh_.d_ls_rank, d_phi + static_cast<std::size_t>(s) * nc,
                                  d_grad_phi_ + static_cast<std::size_t>(s) * 3 * nc);
  }

  // 2. Cell source/sink (and SST diffusivity + density/diffusivity gradients)
  const int mrf_en = cfg_.mrf.enabled() ? 1 : 0;
  const double ox = cfg_.mrf.omega[0], oy = cfg_.mrf.omega[1], oz = cfg_.mrf.omega[2];
  const double r0x = cfg_.mrf.origin[0], r0y = cfg_.mrf.origin[1], r0z = cfg_.mrf.origin[2];

  if (cfg_.model == TurbModelKind::Sa) {
    k_sa_sources<<<grd_c, blk>>>(nc, cfg_.sa_use_ft2, cfg_.sa_neg, d_prim, d_mu_mol, d_grad_visc,
                                 dmesh_.d_wall_dist, d_phi, d_grad_phi_, d_src_, d_lam_);

    if (n_int > 0) {
      k_sa_interior_faces<<<(n_int + blk - 1) / blk, blk>>>(
          n_int, nc, cfg_.sa_neg, dmesh_.d_face_owner, dmesh_.d_face_neighbour,
          dmesh_.d_face_nx, dmesh_.d_face_ny, dmesh_.d_face_nz, dmesh_.d_face_area,
          dmesh_.d_face_fx, dmesh_.d_face_fy, dmesh_.d_face_fz,
          dmesh_.d_face_d_owner, dmesh_.d_face_d_neighbour, d_prim, d_mu_mol, d_phi,
          mrf_en, ox, oy, oz, r0x, r0y, r0z, d_face_flux_);
    }
    if (n_per > 0) {
      k_sa_periodic_faces<<<(n_per + blk - 1) / blk, blk>>>(
          n_per, nc, cfg_.sa_neg, dmesh_.d_per_face_a, dmesh_.d_per_face_b,
          dmesh_.d_per_cell_a, dmesh_.d_per_cell_b, dmesh_.d_per_rot, dmesh_.d_per_is_rot,
          dmesh_.d_face_nx, dmesh_.d_face_ny, dmesh_.d_face_nz, dmesh_.d_face_area,
          dmesh_.d_face_fx, dmesh_.d_face_fy, dmesh_.d_face_fz, dmesh_.d_face_d_owner,
          d_prim, d_mu_mol, d_phi, mrf_en, ox, oy, oz, r0x, r0y, r0z, d_face_flux_);
    }
    if (n_bf > 0) {
      k_sa_boundary_faces<<<(n_bf + blk - 1) / blk, blk>>>(
          n_bf, nc, cfg_.sa_neg, dmesh_.d_bf_face, dmesh_.d_bf_turb0_kind,
          dmesh_.d_bf_turb0_param, dmesh_.d_bf_turb0_has_bc, dmesh_.d_face_owner,
          dmesh_.d_face_nx, dmesh_.d_face_ny, dmesh_.d_face_nz, dmesh_.d_face_area,
          dmesh_.d_face_fx, dmesh_.d_face_fy, dmesh_.d_face_fz, dmesh_.d_face_d_owner,
          dmesh_.d_cell_cx, dmesh_.d_cell_cy, dmesh_.d_cell_cz, d_prim, d_mu_mol, d_grad_visc,
          dmesh_.d_wall_dist, d_phi, mrf_en, ox, oy, oz, r0x, r0y, r0z, d_face_flux_);
    }
  } else if (cfg_.model == TurbModelKind::Sst) {
    k_sst_sources<<<grd_c, blk>>>(nc, cfg_.sst_use_log_omega, d_prim, d_mu_mol, d_grad_visc,
                                  dmesh_.d_wall_dist, d_phi, d_grad_phi_, d_src_, d_lam_, d_diff_);

    k_scalar_grad<<<grd_c, blk>>>(nc, dmesh_.d_ls_ptr, dmesh_.d_ls_nb, dmesh_.d_ls_w,
                                  dmesh_.d_ls_rank, d_prim, d_grad_rho_);
    k_scalar_grad<<<grd_c, blk>>>(nc, dmesh_.d_ls_ptr, dmesh_.d_ls_nb, dmesh_.d_ls_w,
                                  dmesh_.d_ls_rank, d_diff_, d_grad_diff_);
    k_scalar_grad<<<grd_c, blk>>>(nc, dmesh_.d_ls_ptr, dmesh_.d_ls_nb, dmesh_.d_ls_w,
                                  dmesh_.d_ls_rank, d_diff_ + nc, d_grad_diff_ + 3 * nc);

    if (n_int > 0) {
      k_sst_interior_faces<<<(n_int + blk - 1) / blk, blk>>>(
          n_int, nc, nf, dmesh_.d_face_owner, dmesh_.d_face_neighbour,
          dmesh_.d_face_nx, dmesh_.d_face_ny, dmesh_.d_face_nz, dmesh_.d_face_area,
          dmesh_.d_face_fx, dmesh_.d_face_fy, dmesh_.d_face_fz,
          dmesh_.d_face_d_owner, dmesh_.d_face_d_neighbour, d_prim, d_phi, d_diff_,
          mrf_en, ox, oy, oz, r0x, r0y, r0z, d_face_flux_);
    }
    if (n_per > 0) {
      k_sst_periodic_faces<<<(n_per + blk - 1) / blk, blk>>>(
          n_per, nc, nf, dmesh_.d_per_face_a, dmesh_.d_per_face_b,
          dmesh_.d_per_cell_a, dmesh_.d_per_cell_b, dmesh_.d_per_rot, dmesh_.d_per_is_rot,
          dmesh_.d_face_nx, dmesh_.d_face_ny, dmesh_.d_face_nz, dmesh_.d_face_area,
          dmesh_.d_face_fx, dmesh_.d_face_fy, dmesh_.d_face_fz, dmesh_.d_face_d_owner,
          d_prim, d_phi, d_diff_, mrf_en, ox, oy, oz, r0x, r0y, r0z, d_face_flux_);
    }
    if (n_bf > 0) {
      k_sst_boundary_faces<<<(n_bf + blk - 1) / blk, blk>>>(
          n_bf, nc, nf, dmesh_.d_bf_face, dmesh_.d_bf_turb0_kind, dmesh_.d_bf_turb0_param,
          dmesh_.d_bf_turb0_has_bc, dmesh_.d_bf_turb1_kind, dmesh_.d_bf_turb1_param,
          dmesh_.d_bf_turb1_has_bc, dmesh_.d_face_owner, dmesh_.d_face_nx, dmesh_.d_face_ny,
          dmesh_.d_face_nz, dmesh_.d_face_area, dmesh_.d_face_fx, dmesh_.d_face_fy,
          dmesh_.d_face_fz, dmesh_.d_face_d_owner, dmesh_.d_cell_cx, dmesh_.d_cell_cy,
          dmesh_.d_cell_cz, d_prim, d_mu_mol, d_grad_visc, d_grad_rho_, dmesh_.d_wall_dist,
          d_phi, d_diff_, d_grad_diff_, mrf_en, ox, oy, oz, r0x, r0y, r0z, d_face_flux_);
    }
  }

  // 3. Deterministic cell gather + source/sink
  k_turb_gather<<<grd_c, blk>>>(nc, nf, ns_, dmesh_.d_cf_ptr, dmesh_.d_cf_face, dmesh_.d_cf_sign,
                                dmesh_.d_cell_vol, d_phi, d_src_, d_lam_, d_face_flux_, d_R_turb);
}

}  // namespace rans::cuda
