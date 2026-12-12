// ============================================================================
// ① 役割 (Role):
//    CudaResidualEvaluator の GPU 常駐 FP64 SoA カーネル群の実装。
//    原始変換・WLSQ 勾配・境界法線勾配外挿・Venkatakrishnan リミッタ・
//    κ-MUSCL 再構成・SLAU/SLAU2 流束・Nishikawa α-damping 粘性・境界条件・
//    セル→面 CSR 固定順集約をすべて GPU 上で完結させる。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CudaResidualEvaluator::evaluate_on_device(d_U_soa, d_R_soa, compute_dt)
//    - CudaResidualEvaluator::upload_state() / download_state() / download_residual()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include "rans/cuda/cuda_residual.hpp"

#include <cuda_runtime.h>

#include <cmath>
#include <string>

#include "rans/core/state.hpp"

namespace rans::cuda {
namespace {

constexpr int kBlock = 256;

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

__global__ void k_to_primitive_and_visc(int nc, double gamma, double R, double Pr,
                                        int visc_kind, double mu_const, double s_mu, double s_T,
                                        double s_S, const double* __restrict__ U,
                                        const double* __restrict__ mu_t,
                                        const double* __restrict__ kappa_t,
                                        double* __restrict__ prim,
                                        double* __restrict__ mu_mol,
                                        double* __restrict__ mu_eff,
                                        double* __restrict__ kappa_eff) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double rho = U[0 * nc + c];
  const double inv_r = 1.0 / rho;
  const double u = U[1 * nc + c] * inv_r;
  const double v = U[2 * nc + c] * inv_r;
  const double w = U[3 * nc + c] * inv_r;
  const double rhoE = U[4 * nc + c];
  const double ke = 0.5 * rho * (u * u + v * v + w * w);
  const double p = (gamma - 1.0) * (rhoE - ke);
  const double T = p / (rho * R);
  const double a = sqrt(gamma * p * inv_r);
  prim[0 * nc + c] = rho;
  prim[1 * nc + c] = u;
  prim[2 * nc + c] = v;
  prim[3 * nc + c] = w;
  prim[4 * nc + c] = p;
  prim[5 * nc + c] = T;
  prim[6 * nc + c] = a;
  double mu = mu_const;
  if (visc_kind == 1) {
    const double tr = T / s_T;
    mu = s_mu * tr * sqrt(tr) * (s_T + s_S) / (T + s_S);
  }
  const double cp = gamma * R / (gamma - 1.0);
  mu_mol[c] = mu;
  mu_eff[c] = mu + mu_t[c];
  kappa_eff[c] = mu * cp / Pr + kappa_t[c];
}

__global__ void k_update_eff_visc(int nc, double cp_over_pr,
                                  const double* __restrict__ mu_mol,
                                  const double* __restrict__ mu_t,
                                  const double* __restrict__ kappa_t,
                                  double* __restrict__ mu_eff,
                                  double* __restrict__ kappa_eff) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double mu = mu_mol[c];
  mu_eff[c] = mu + mu_t[c];
  kappa_eff[c] = mu * cp_over_pr + kappa_t[c];
}

__global__ void k_compute_gradients(int nc, const int* __restrict__ ls_ptr,
                                    const int* __restrict__ ls_nb,
                                    const int* __restrict__ ls_rot_id,
                                    const double* __restrict__ ls_rot_mats,
                                    const double* __restrict__ ls_wdx,
                                    const double* __restrict__ ls_w,
                                    const double* __restrict__ ls_inv,
                                    const int* __restrict__ ls_rank,
                                    const double* __restrict__ prim,
                                    double* __restrict__ grad_muscl,
                                    double* __restrict__ grad_visc,
                                    bool need_muscl, bool need_visc) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  if (ls_rank[c] <= 0) {
    if (need_muscl) {
      for (int m = 0; m < 15; ++m) grad_muscl[m * nc + c] = 0.0;
    }
    if (need_visc) {
      for (int m = 0; m < 12; ++m) grad_visc[m * nc + c] = 0.0;
    }
    return;
  }
  const int pb = ls_ptr[c];
  const int pe = ls_ptr[c + 1];
  const double q0 = prim[0 * nc + c];
  const double q1 = prim[1 * nc + c];
  const double q2 = prim[2 * nc + c];
  const double q3 = prim[3 * nc + c];
  const double q4 = prim[4 * nc + c];
  const double q5 = prim[5 * nc + c];

  double b[3][5] = {{0}};
  double gv[4][3] = {{0}};
  for (int p = pb; p < pe; ++p) {
    const int nb = ls_nb[p];
    double un = prim[1 * nc + nb];
    double vn = prim[2 * nc + nb];
    double wn = prim[3 * nc + nb];
    const int rid = ls_rot_id[p];
    if (rid > 0) {
      const double* M = &ls_rot_mats[9 * rid];
      const double u0 = un, v0 = vn, w0 = wn;
      un = M[0] * u0 + M[1] * v0 + M[2] * w0;
      vn = M[3] * u0 + M[4] * v0 + M[5] * w0;
      wn = M[6] * u0 + M[7] * v0 + M[8] * w0;
    }
    const double d0 = prim[0 * nc + nb] - q0;
    const double d1 = un - q1;
    const double d2 = vn - q2;
    const double d3 = wn - q3;
    const double d4 = prim[4 * nc + nb] - q4;
    const double d5 = prim[5 * nc + nb] - q5;
    if (need_muscl) {
      const double wx = ls_wdx[3 * p + 0];
      const double wy = ls_wdx[3 * p + 1];
      const double wz = ls_wdx[3 * p + 2];
      b[0][0] += wx * d0; b[1][0] += wy * d0; b[2][0] += wz * d0;
      b[0][1] += wx * d1; b[1][1] += wy * d1; b[2][1] += wz * d1;
      b[0][2] += wx * d2; b[1][2] += wy * d2; b[2][2] += wz * d2;
      b[0][3] += wx * d3; b[1][3] += wy * d3; b[2][3] += wz * d3;
      b[0][4] += wx * d4; b[1][4] += wy * d4; b[2][4] += wz * d4;
    }
    if (need_visc) {
      const double wx = ls_w[3 * p + 0];
      const double wy = ls_w[3 * p + 1];
      const double wz = ls_w[3 * p + 2];
      gv[0][0] += wx * d1; gv[0][1] += wy * d1; gv[0][2] += wz * d1;
      gv[1][0] += wx * d2; gv[1][1] += wy * d2; gv[1][2] += wz * d2;
      gv[2][0] += wx * d3; gv[2][1] += wy * d3; gv[2][2] += wz * d3;
      gv[3][0] += wx * d5; gv[3][1] += wy * d5; gv[3][2] += wz * d5;
    }
  }
  if (need_muscl) {
    const double* inv = &ls_inv[9 * c];
    for (int m = 0; m < 5; ++m) {
      for (int i = 0; i < 3; ++i) {
        grad_muscl[(3 * m + i) * nc + c] =
            inv[3 * i + 0] * b[0][m] + inv[3 * i + 1] * b[1][m] + inv[3 * i + 2] * b[2][m];
      }
    }
  }
  if (need_visc) {
    for (int m = 0; m < 4; ++m) {
      for (int i = 0; i < 3; ++i) {
        grad_visc[(3 * m + i) * nc + c] = gv[m][i];
      }
    }
  }
}

__global__ void k_bnd_grad_extrap_read(int n_corrs, int nc, const int* __restrict__ c1,
                                       const int* __restrict__ c2,
                                       const double* __restrict__ nx,
                                       const double* __restrict__ ny,
                                       const double* __restrict__ nz,
                                       const double* __restrict__ tv,
                                       const double* __restrict__ grad_muscl,
                                       double* __restrict__ gn_buf) {
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n_corrs) return;
  const int i1 = c1[k], i2 = c2[k];
  const double x = nx[k], y = ny[k], z = nz[k], t = tv[k];
  for (int m = 0; m < 5; ++m) {
    const double gn1 = grad_muscl[(3 * m + 0) * nc + i1] * x +
                       grad_muscl[(3 * m + 1) * nc + i1] * y +
                       grad_muscl[(3 * m + 2) * nc + i1] * z;
    const double gn2 = grad_muscl[(3 * m + 0) * nc + i2] * x +
                       grad_muscl[(3 * m + 1) * nc + i2] * y +
                       grad_muscl[(3 * m + 2) * nc + i2] * z;
    gn_buf[5 * k + m] = gn1 + t * (gn1 - gn2);
  }
}

__global__ void k_bnd_grad_extrap_apply(int n_corrs, int nc, const int* __restrict__ own,
                                        const double* __restrict__ nx,
                                        const double* __restrict__ ny,
                                        const double* __restrict__ nz,
                                        const double* __restrict__ gn_buf,
                                        double* __restrict__ grad_muscl) {
  // Note: corner cells can appear twice along orthogonal boundaries; single-thread deterministic loop
  // is < 0.02 ms for 2000 boundary faces and guarantees bit-exactness with CPU.
  if (blockIdx.x != 0 || threadIdx.x != 0) return;
  for (int k = 0; k < n_corrs; ++k) {
    const int i0 = own[k];
    const double x = nx[k], y = ny[k], z = nz[k];
    for (int m = 0; m < 5; ++m) {
      const double gn0 = grad_muscl[(3 * m + 0) * nc + i0] * x +
                         grad_muscl[(3 * m + 1) * nc + i0] * y +
                         grad_muscl[(3 * m + 2) * nc + i0] * z;
      const double dgn = gn_buf[5 * k + m] - gn0;
      grad_muscl[(3 * m + 0) * nc + i0] += dgn * x;
      grad_muscl[(3 * m + 1) * nc + i0] += dgn * y;
      grad_muscl[(3 * m + 2) * nc + i0] += dgn * z;
    }
  }
}

__global__ void k_vk_prim_scale2(int nc, const double* __restrict__ prim,
                                 double* __restrict__ q_scale2) {
  const int m = blockIdx.x;
  if (m >= 5) return;
  __shared__ double smin[256];
  __shared__ double smax[256];
  const int tid = threadIdx.x;
  double lmin = 1.0e300;
  double lmax = -1.0e300;
  const double* pm = prim + static_cast<std::size_t>(m) * nc;
  for (int c = tid; c < nc; c += blockDim.x) {
    const double v = pm[c];
    lmin = fmin(lmin, v);
    lmax = fmax(lmax, v);
  }
  smin[tid] = lmin;
  smax[tid] = lmax;
  __syncthreads();
  for (int stride = blockDim.x / 2; stride > 0; stride >>= 1) {
    if (tid < stride) {
      smin[tid] = fmin(smin[tid], smin[tid + stride]);
      smax[tid] = fmax(smax[tid], smax[tid + stride]);
    }
    __syncthreads();
  }
  if (tid == 0) {
    const double gmin = smin[0];
    const double gmax = smax[0];
    const double ref = fmax(gmax - gmin, fmax(fabs(gmax), fabs(gmin)));
    q_scale2[m] = fmax(ref * ref, 1.0e-30);
  }
}

__global__ void k_vk_limiter(int nc, int lim_kind, double vk_k, bool scale_inv,
                             double inv_total_vol,
                             const double* __restrict__ q_scale2,
                             const int* __restrict__ g_ptr, const int* __restrict__ g_nb,
                             const int* __restrict__ g_rot_id,
                             const double* __restrict__ rot_mats,
                             const int* __restrict__ l_ptr,
                             const double* __restrict__ rx, const double* __restrict__ ry,
                             const double* __restrict__ rz,
                             const double* __restrict__ cell_vol,
                             const double* __restrict__ prim,
                             const double* __restrict__ grad_muscl,
                             double* __restrict__ phi) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  if (lim_kind == 0) {
    for (int m = 0; m < 5; ++m) phi[m * nc + c] = 1.0;
    return;
  }
  const double kh = vk_k * cbrt(cell_vol[c]);
  const double eps3 = kh * kh * kh;
  const double eps3_dimless = eps3 * inv_total_vol;
  const int gb = g_ptr[c], ge = g_ptr[c + 1];
  const int lb = l_ptr[c], le = l_ptr[c + 1];
  double qmin[5], qmax[5], qc_v[5];
  for (int m = 0; m < 5; ++m) {
    qc_v[m] = prim[m * nc + c];
    qmin[m] = qc_v[m];
    qmax[m] = qc_v[m];
  }
  for (int e = gb; e < ge; ++e) {
    const int nb = g_nb[e];
    double vn[5] = {prim[0 * nc + nb], prim[1 * nc + nb], prim[2 * nc + nb],
                    prim[3 * nc + nb], prim[4 * nc + nb]};
    const int rid = g_rot_id[e];
    if (rid > 0) {
      const double* M = &rot_mats[9 * rid];
      const double u0 = vn[1], v0 = vn[2], w0 = vn[3];
      vn[1] = M[0] * u0 + M[1] * v0 + M[2] * w0;
      vn[2] = M[3] * u0 + M[4] * v0 + M[5] * w0;
      vn[3] = M[6] * u0 + M[7] * v0 + M[8] * w0;
    }
    for (int m = 0; m < 5; ++m) {
      qmin[m] = fmin(qmin[m], vn[m]);
      qmax[m] = fmax(qmax[m], vn[m]);
    }
  }
  for (int m = 0; m < 5; ++m) {
    const double eps3_m = scale_inv ? (eps3_dimless * q_scale2[m]) : eps3;
    const double qc = qc_v[m];
    const double gx = grad_muscl[(3 * m + 0) * nc + c];
    const double gy = grad_muscl[(3 * m + 1) * nc + c];
    const double gz = grad_muscl[(3 * m + 2) * nc + c];
    double ph = 1.0;
    for (int e = lb; e < le; ++e) {
      const double df = gx * rx[e] + gy * ry[e] + gz * rz[e];
      if (df == 0.0 || !isfinite(df)) continue;
      const double dext = (df > 0.0) ? (qmax[m] - qc) : (qmin[m] - qc);
      const double r = dext / df;
      double val = 1.0;
      if (vk_k == 0.0) {
        if (!(r > 0.0)) val = 0.0;
        else val = fmin(1.0, (r * r + 2.0 * r) / (r * r + r + 2.0));
      } else {
        if (!(r >= 0.0)) val = 0.0;
        else {
          const double eta2 = eps3_m / (df * df);
          val = isinf(eta2) ? 1.0 : fmin(1.0, fmax(0.0, (r * r + 2.0 * r + eta2) / (r * r + r + 2.0 + eta2)));
        }
      }
      ph = fmin(ph, val);
    }
    phi[m * nc + c] = ph;
  }
}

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

__global__ void k_boundary_faces(int n_bf, int nc, int nf_tot, double gamma, double R, double cv,
                                 int flux_kind, bool enable_visc,
                                 bool mrf_on, double ox, double oy, double oz,
                                 double r0x, double r0y, double r0z,
                                 const int* __restrict__ bf_face, const int* __restrict__ bf_kind,
                                 const int* __restrict__ bf_c2, const int* __restrict__ bf_c3,
                                 const double* __restrict__ bf_d2, const double* __restrict__ bf_d3,
                                 const double* __restrict__ bf_p, const double* __restrict__ bf_T,
                                 const double* __restrict__ bf_u, const double* __restrict__ bf_v,
                                 const double* __restrict__ bf_w,
                                 const double* __restrict__ bf_mrf_scale,
                                 const int* __restrict__ f_own,
                                 const double* __restrict__ f_nx, const double* __restrict__ f_ny,
                                 const double* __restrict__ f_nz, const double* __restrict__ f_area,
                                 const double* __restrict__ f_fx, const double* __restrict__ f_fy,
                                 const double* __restrict__ f_fz,
                                 const double* __restrict__ f_do,
                                 const double* __restrict__ prim,
                                 const double* __restrict__ grad_visc,
                                 const double* __restrict__ mu_eff,
                                 const double* __restrict__ kappa_eff,
                                 double* __restrict__ face_flux,
                                 double* __restrict__ face_sr) {
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n_bf) return;
  const int fi = bf_face[k];
  const int kind = bf_kind[k];
  const int own = f_own[fi];
  const double nx = f_nx[fi], ny = f_ny[fi], nz = f_nz[fi], area = f_area[fi], d1 = f_do[fi];
  const double rho = prim[0 * nc + own];
  const double u = prim[1 * nc + own];
  const double v = prim[2 * nc + own];
  const double w = prim[3 * nc + own];
  const double p = prim[4 * nc + own];
  const double T = prim[5 * nc + own];
  const double a = prim[6 * nc + own];
  const double gm1 = gamma - 1.0;

  double vgx, vgy, vgz;
  mrf_vel_d(mrf_on, ox, oy, oz, r0x, r0y, r0z, f_fx[fi], f_fy[fi], f_fz[fi], vgx, vgy, vgz);
  const double vgn = vgx * nx + vgy * ny + vgz * nz;

  double finv[5] = {0, 0, 0, 0, 0};
  double sr = 0.0;

  if (kind == 0 || kind == 1) {
    // NoSlipWall (Adiabatic / Isothermal): inviscid pressure-only flux (+ p*vgn*A in MRF)
    finv[0] = 0.0;
    finv[1] = p * nx * area;
    finv[2] = p * ny * area;
    finv[3] = p * nz * area;
    finv[4] = p * vgn * area;
    const double wn = (u * nx + v * ny + w * nz) - vgn;
    sr = (fabs(wn) + a) * area;
    if (enable_visc) {
      const double ms = bf_mrf_scale[k];
      const double uw = bf_u[k] + ms * vgx, vw = bf_v[k] + ms * vgy, ww = bf_w[k] + ms * vgz;
      const int c2 = bf_c2[k], c3 = bf_c3[k];
      const double d2 = bf_d2[k], d3 = bf_d3[k];
      double dudn, dvdn, dwdn;
      if (c2 >= 0 && c3 >= 0) {
        dudn = wall_deriv_g3_d(uw, u, d1, prim[1 * nc + c2], d2, prim[1 * nc + c3], d3);
        dvdn = wall_deriv_g3_d(vw, v, d1, prim[2 * nc + c2], d2, prim[2 * nc + c3], d3);
        dwdn = wall_deriv_g3_d(ww, w, d1, prim[3 * nc + c2], d2, prim[3 * nc + c3], d3);
      } else if (c2 >= 0) {
        dudn = wall_deriv_g2_d(uw, u, d1, prim[1 * nc + c2], d2, true);
        dvdn = wall_deriv_g2_d(vw, v, d1, prim[2 * nc + c2], d2, true);
        dwdn = wall_deriv_g2_d(ww, w, d1, prim[3 * nc + c2], d2, true);
      } else {
        dudn = (u - uw) / d1;
        dvdn = (v - vw) / d1;
        dwdn = (w - ww) / d1;
      }
      // Outward normal derivative = -inward derivative; preserve tangential cell gradient
      const double gu_c[3] = {grad_visc[0 * nc + own], grad_visc[1 * nc + own], grad_visc[2 * nc + own]};
      const double gv_c[3] = {grad_visc[3 * nc + own], grad_visc[4 * nc + own], grad_visc[5 * nc + own]};
      const double gw_c[3] = {grad_visc[6 * nc + own], grad_visc[7 * nc + own], grad_visc[8 * nc + own]};
      const double gT_c[3] = {grad_visc[9 * nc + own], grad_visc[10 * nc + own], grad_visc[11 * nc + own]};
      const double gun = gu_c[0] * nx + gu_c[1] * ny + gu_c[2] * nz;
      const double gvn = gv_c[0] * nx + gv_c[1] * ny + gv_c[2] * nz;
      const double gwn = gw_c[0] * nx + gw_c[1] * ny + gw_c[2] * nz;
      const double gTn = gT_c[0] * nx + gT_c[1] * ny + gT_c[2] * nz;
      const double gu[3] = {gu_c[0] - (gun + dudn) * nx, gu_c[1] - (gun + dudn) * ny,
                            gu_c[2] - (gun + dudn) * nz};
      const double gv[3] = {gv_c[0] - (gvn + dvdn) * nx, gv_c[1] - (gvn + dvdn) * ny,
                            gv_c[2] - (gvn + dvdn) * nz};
      const double gw[3] = {gw_c[0] - (gwn + dwdn) * nx, gw_c[1] - (gwn + dwdn) * ny,
                            gw_c[2] - (gwn + dwdn) * nz};
      double dTdn = 0.0;
      if (kind == 1) {
        const double Tw = bf_T[k];
        dTdn = (c2 >= 0 && c3 >= 0)
                   ? wall_deriv_g3_d(Tw, T, d1, prim[5 * nc + c2], d2, prim[5 * nc + c3], d3)
                   : (c2 >= 0 ? wall_deriv_g2_d(Tw, T, d1, prim[5 * nc + c2], d2, true)
                              : (T - Tw) / d1);
      }
      const double gT[3] = {gT_c[0] - (gTn + dTdn) * nx, gT_c[1] - (gTn + dTdn) * ny,
                            gT_c[2] - (gTn + dTdn) * nz};
      double fv[5];
      viscous_flux_d(nx, ny, nz, area, gu, gv, gw, gT, uw, vw, ww, mu_eff[own], kappa_eff[own], fv);
      for (int m = 0; m < 5; ++m) finv[m] -= fv[m];
    }
  } else if (kind == 2) {
    // SlipWall: mirror relative velocity across face normal
    const double wn = (u * nx + v * ny + w * nz) - vgn;
    const double ug = u - 2.0 * wn * nx;
    const double vg = v - 2.0 * wn * ny;
    const double wg = w - 2.0 * wn * nz;
    slau_flux_d(gamma, flux_kind, rho, u, v, w, p, rho, ug, vg, wg, p, nx, ny, nz, area,
                vgx, vgy, vgz, finv, sr);
  } else {
    // Characteristic inflow / outflow / farfield boundaries
    const double un = u * nx + v * ny + w * nz;
    const double un_fs = bf_u[k] * nx + bf_v[k] * ny + bf_w[k] * nz;
    double rf = rho, uf = u, vf = v, wf = w, pf = p;
    if (kind == 3 || (kind == 7 && un_fs < 0.0)) {
      // InflowRiemann / FarfieldRiemann inflow
      const double p_in = bf_p[k], T_in = bf_T[k], u_in = bf_u[k], v_in = bf_v[k], w_in = bf_w[k];
      const double r_in = p_in / (R * T_in);
      const double c_in = sqrt(gamma * p_in / r_in);
      const double un_in = u_in * nx + v_in * ny + w_in * nz;
      const double s_in = p_in / pow(r_in, gamma);
      const double jp = un + 2.0 * a / gm1;
      const double jm = un_in - 2.0 * c_in / gm1;
      const double un_f = 0.5 * (jp + jm);
      const double c_f = 0.25 * gm1 * (jp - jm);
      rf = pow(c_f * c_f / (gamma * s_in), 1.0 / gm1);
      pf = rf * c_f * c_f / gamma;
      uf = un_f * nx + (u_in - un_in * nx);
      vf = un_f * ny + (v_in - un_in * ny);
      wf = un_f * nz + (w_in - un_in * nz);
    } else if (kind == 7) {
      // FarfieldRiemann outflow
      const double p_in = bf_p[k], T_in = bf_T[k], u_in = bf_u[k], v_in = bf_v[k], w_in = bf_w[k];
      const double r_in = p_in / (R * T_in);
      const double c_in = sqrt(gamma * p_in / r_in);
      const double un_in = u_in * nx + v_in * ny + w_in * nz;
      const double s_i = p / pow(rho, gamma);
      const double jp = un + 2.0 * a / gm1;
      const double jm = un_in - 2.0 * c_in / gm1;
      const double un_f = 0.5 * (jp + jm);
      const double c_f = 0.25 * gm1 * (jp - jm);
      rf = pow(c_f * c_f / (gamma * s_i), 1.0 / gm1);
      pf = rf * c_f * c_f / gamma;
      uf = un_f * nx + (u - un * nx);
      vf = un_f * ny + (v - un * ny);
      wf = un_f * nz + (w - un * nz);
    } else if (kind == 6 || (kind == 8 && un >= 0.0)) {
      // OutflowPressure
      const double pb = bf_p[k];
      const double s_i = p / pow(rho, gamma);
      rf = pow(pb / s_i, 1.0 / gamma);
      const double cb = sqrt(gamma * pb / rf);
      const double un_f = un + 2.0 * (a - cb) / gm1;
      pf = pb;
      uf = un_f * nx + (u - un * nx);
      vf = un_f * ny + (v - un * ny);
      wf = un_f * nz + (w - un * nz);
    } else if (kind == 4) {
      // InflowTotal (matches CPU farfield_bc.cpp::inflow_total_face_state)
      const double p_in = bf_p[k], T_in = bf_T[k], u_in = bf_u[k], v_in = bf_v[k], w_in = bf_w[k];
      const double q_inf = sqrt(u_in * u_in + v_in * v_in + w_in * w_in);
      const double d0 = u_in / q_inf, d1v = v_in / q_inf, d2v = w_in / q_inf;
      const double cos_theta = -(d0 * nx + d1v * ny + d2v * nz);
      const double c_inf2 = gamma * R * T_in;
      const double fac = 1.0 + 0.5 * gm1 * (q_inf * q_inf / c_inf2);
      const double T0 = T_in * fac;
      const double p0 = p_in * pow(fac, gamma / gm1);
      const double c02 = gamma * R * T0;
      const double jp = un + 2.0 * a / gm1;
      const double cos2 = cos_theta * cos_theta;
      const double A = cos2 + 2.0 / gm1;
      const double C = 0.5 * gm1 * jp * jp - cos2 * c02;
      const double disc = fmax(0.0, jp * jp - A * C);
      const double c_f = (jp + sqrt(disc)) / A;
      const double q_f = (2.0 * c_f / gm1 - jp) / cos_theta;
      const double T_f = c_f * c_f / (gamma * R);
      pf = p0 * pow(T_f / T0, gamma / gm1);
      rf = pf / (R * T_f);
      uf = q_f * d0;
      vf = q_f * d1v;
      wf = q_f * d2v;
    } else if (kind == 5) {
      // InflowFixedVelTemp
      pf = p;
      rf = pf / (R * bf_T[k]);
      uf = bf_u[k];
      vf = bf_v[k];
      wf = bf_w[k];
    } else {
      // FarfieldOutflowPressure inflow -> Riemann inflow
      const double p_in = bf_p[k], T_in = bf_T[k], u_in = bf_u[k], v_in = bf_v[k], w_in = bf_w[k];
      const double r_in = p_in / (R * T_in);
      const double c_in = sqrt(gamma * p_in / r_in);
      const double un_in = u_in * nx + v_in * ny + w_in * nz;
      const double s_in = p_in / pow(r_in, gamma);
      const double jp = un + 2.0 * a / gm1;
      const double jm = un_in - 2.0 * c_in / gm1;
      const double un_f = 0.5 * (jp + jm);
      const double c_f = 0.25 * gm1 * (jp - jm);
      rf = pow(c_f * c_f / (gamma * s_in), 1.0 / gm1);
      pf = rf * c_f * c_f / gamma;
      uf = un_f * nx + (u_in - un_in * nx);
      vf = un_f * ny + (v_in - un_in * ny);
      wf = un_f * nz + (w_in - un_in * nz);
    }
    slau_flux_d(gamma, flux_kind, rho, u, v, w, p, rf, uf, vf, wf, pf, nx, ny, nz, area,
                vgx, vgy, vgz, finv, sr);
    if (enable_visc) {
      const double Tf = pf / (rf * R);
      double gu[3] = {grad_visc[0 * nc + own], grad_visc[1 * nc + own], grad_visc[2 * nc + own]};
      double gv[3] = {grad_visc[3 * nc + own], grad_visc[4 * nc + own], grad_visc[5 * nc + own]};
      double gw[3] = {grad_visc[6 * nc + own], grad_visc[7 * nc + own], grad_visc[8 * nc + own]};
      double gT[3] = {grad_visc[9 * nc + own], grad_visc[10 * nc + own], grad_visc[11 * nc + own]};
      const double gun = gu[0] * nx + gu[1] * ny + gu[2] * nz;
      const double gvn = gv[0] * nx + gv[1] * ny + gv[2] * nz;
      const double gwn = gw[0] * nx + gw[1] * ny + gw[2] * nz;
      const double gTn = gT[0] * nx + gT[1] * ny + gT[2] * nz;
      const double du_corr = (uf - u) / d1 - gun;
      const double dv_corr = (vf - v) / d1 - gvn;
      const double dw_corr = (wf - w) / d1 - gwn;
      const double dT_corr = (Tf - T) / d1 - gTn;
      gu[0] += du_corr * nx; gu[1] += du_corr * ny; gu[2] += du_corr * nz;
      gv[0] += dv_corr * nx; gv[1] += dv_corr * ny; gv[2] += dv_corr * nz;
      gw[0] += dw_corr * nx; gw[1] += dw_corr * ny; gw[2] += dw_corr * nz;
      gT[0] += dT_corr * nx; gT[1] += dT_corr * ny; gT[2] += dT_corr * nz;
      double fv[5];
      viscous_flux_d(nx, ny, nz, area, gu, gv, gw, gT, u, v, w, mu_eff[own], kappa_eff[own], fv);
      for (int m = 0; m < 5; ++m) finv[m] -= fv[m];
    }
  }

  if (enable_visc) {
    const double nueff = fmax((4.0 / 3.0) * mu_eff[own] / rho, kappa_eff[own] / (rho * cv));
    sr += nueff * area / d1;
  }
  for (int m = 0; m < 5; ++m) face_flux[m * nf_tot + fi] = finv[m];
  face_sr[fi] = sr;
}

__global__ void k_gather_cell_residual(int nc, int nf_tot, double cfl, bool compute_dt,
                                       bool mrf_on, double ox, double oy, double oz,
                                       const int* __restrict__ cf_ptr,
                                       const int* __restrict__ cf_face,
                                       const double* __restrict__ cf_sign,
                                       const double* __restrict__ cell_vol,
                                       const double* __restrict__ prim,
                                       const double* __restrict__ face_flux,
                                       const double* __restrict__ face_sr,
                                       double* __restrict__ R_soa,
                                       double* __restrict__ dt_out) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const int pb = cf_ptr[c];
  const int pe = cf_ptr[c + 1];
  double r0 = 0.0, r1 = 0.0, r2 = 0.0, r3 = 0.0, r4 = 0.0;
  double sr_sum = 0.0;
  for (int p = pb; p < pe; ++p) {
    const int fi = cf_face[p];
    const double s = cf_sign[p];
    r0 += s * face_flux[0 * nf_tot + fi];
    r1 += s * face_flux[1 * nf_tot + fi];
    r2 += s * face_flux[2 * nf_tot + fi];
    r3 += s * face_flux[3 * nf_tot + fi];
    r4 += s * face_flux[4 * nf_tot + fi];
    if (compute_dt) sr_sum += face_sr[fi];
  }
  if (mrf_on) {
    const double rho = prim[0 * nc + c];
    const double mx = rho * prim[1 * nc + c];
    const double my = rho * prim[2 * nc + c];
    const double mz = rho * prim[3 * nc + c];
    const double vol = cell_vol[c];
    r1 += vol * (oy * mz - oz * my);
    r2 += vol * (oz * mx - ox * mz);
    r3 += vol * (ox * my - oy * mx);
  }
  R_soa[0 * nc + c] = r0;
  R_soa[1 * nc + c] = r1;
  R_soa[2 * nc + c] = r2;
  R_soa[3 * nc + c] = r3;
  R_soa[4 * nc + c] = r4;
  if (compute_dt) {
    dt_out[c] = (sr_sum > 1e-30) ? (cfl * cell_vol[c] / sr_sum) : 1.0;
  }
}

}  // namespace

CudaResidualEvaluator::CudaResidualEvaluator(const DeviceMesh& dmesh, ResidualConfig cfg)
    : dmesh_(dmesh), cfg_(cfg) {
  allocate();
}

CudaResidualEvaluator::~CudaResidualEvaluator() { release(); }

void CudaResidualEvaluator::allocate() {
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  const std::size_t nf = static_cast<std::size_t>(dmesh_.n_faces);
  d_U_internal_ = alloc_dev<double>(5 * nc);
  d_R_internal_ = alloc_dev<double>(5 * nc);
  d_prim_ = alloc_dev<double>(7 * nc);
  d_grad_muscl_ = alloc_dev<double>(15 * nc);
  d_grad_visc_ = alloc_dev<double>(12 * nc);
  d_gn_buf_ = alloc_dev<double>(5 * static_cast<std::size_t>(dmesh_.n_bnd_grad_corrs));
  d_phi_ = alloc_dev<double>(5 * nc);
  d_vk_scale2_ = alloc_dev<double>(5);
  d_mu_mol_ = alloc_dev<double>(nc);
  d_mu_eff_ = alloc_dev<double>(nc);
  d_kappa_eff_ = alloc_dev<double>(nc);
  d_mu_t_ = alloc_dev<double>(nc);
  d_kappa_t_ = alloc_dev<double>(nc);
  d_face_flux_ = alloc_dev<double>(5 * nf);
  d_face_sr_ = alloc_dev<double>(nf);
  d_dt_ = alloc_dev<double>(nc);
  if (nc > 0 && dmesh_.d_cell_vol != nullptr) {
    std::vector<double> h_vol(nc);
    check_cuda(cudaMemcpy(h_vol.data(), dmesh_.d_cell_vol, nc * sizeof(double),
                          cudaMemcpyDeviceToHost),
               "read cell_vol for total_vol");
    double vsum = 0.0;
    for (double v : h_vol) vsum += v;
    inv_total_vol_ = (vsum > 1.0e-30) ? (1.0 / vsum) : 1.0;
  }
}

void CudaResidualEvaluator::release() noexcept {
  free_dev(d_U_internal_);
  free_dev(d_R_internal_);
  free_dev(d_prim_);
  free_dev(d_grad_muscl_);
  free_dev(d_grad_visc_);
  free_dev(d_gn_buf_);
  free_dev(d_phi_);
  free_dev(d_vk_scale2_);
  free_dev(d_mu_mol_);
  free_dev(d_mu_eff_);
  free_dev(d_kappa_eff_);
  free_dev(d_mu_t_);
  free_dev(d_kappa_t_);
  free_dev(d_face_flux_);
  free_dev(d_face_sr_);
  free_dev(d_dt_);
}

void CudaResidualEvaluator::upload_state(const StateField& states, double* d_U_soa) const {
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  std::vector<double> host_soa(5 * nc);
  for (std::size_t c = 0; c < nc; ++c) {
    host_soa[0 * nc + c] = states[c].rho;
    host_soa[1 * nc + c] = states[c].rho_u;
    host_soa[2 * nc + c] = states[c].rho_v;
    host_soa[3 * nc + c] = states[c].rho_w;
    host_soa[4 * nc + c] = states[c].rho_E;
  }
  check_cuda(cudaMemcpy(d_U_soa, host_soa.data(), 5 * nc * sizeof(double), cudaMemcpyHostToDevice),
             "upload_state");
}

void CudaResidualEvaluator::download_state(const double* d_U_soa, StateField& states) const {
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  std::vector<double> host_soa(5 * nc);
  check_cuda(cudaMemcpy(host_soa.data(), d_U_soa, 5 * nc * sizeof(double), cudaMemcpyDeviceToHost),
             "download_state");
  states.resize(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    states[c] = Conservative{host_soa[0 * nc + c], host_soa[1 * nc + c], host_soa[2 * nc + c],
                             host_soa[3 * nc + c], host_soa[4 * nc + c]};
  }
}

void CudaResidualEvaluator::download_residual(const double* d_R_soa,
                                              std::vector<Flux5>& residual_out) const {
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  std::vector<double> host_soa(5 * nc);
  check_cuda(cudaMemcpy(host_soa.data(), d_R_soa, 5 * nc * sizeof(double), cudaMemcpyDeviceToHost),
             "download_residual");
  residual_out.resize(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    residual_out[c] = Flux5{host_soa[0 * nc + c], host_soa[1 * nc + c], host_soa[2 * nc + c],
                            host_soa[3 * nc + c], host_soa[4 * nc + c]};
  }
}

void CudaResidualEvaluator::upload_eddy_viscosity(const std::vector<double>& mu_t,
                                                  const std::vector<double>& kappa_t) {
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  check_cuda(cudaMemcpy(d_mu_t_, mu_t.data(), nc * sizeof(double), cudaMemcpyHostToDevice),
             "upload mu_t");
  check_cuda(cudaMemcpy(d_kappa_t_, kappa_t.data(), nc * sizeof(double), cudaMemcpyHostToDevice),
             "upload kappa_t");
}

void CudaResidualEvaluator::prepare_primitives_and_gradients(const double* d_U_soa,
                                                             bool force_visc_grad) {
  const int nc = dmesh_.n_cells;
  k_to_primitive_and_visc<<<grid_for(nc), kBlock>>>(
      nc, cfg_.gamma, cfg_.R, cfg_.Pr, static_cast<int>(cfg_.visc_kind), cfg_.mu_const,
      cfg_.suth_mu_ref, cfg_.suth_T_ref, cfg_.suth_S, d_U_soa, d_mu_t_, d_kappa_t_, d_prim_,
      d_mu_mol_, d_mu_eff_, d_kappa_eff_);

  const bool need_muscl = !cfg_.first_order;
  const bool need_visc = cfg_.enable_viscous || force_visc_grad;
  if (need_muscl || need_visc) {
    k_compute_gradients<<<grid_for(nc), kBlock>>>(
        nc, dmesh_.d_ls_ptr, dmesh_.d_ls_nb, dmesh_.d_ls_rot_id, dmesh_.d_ls_rot_mats,
        dmesh_.d_ls_wdx, dmesh_.d_ls_w, dmesh_.d_ls_inv,
        dmesh_.d_ls_rank, d_prim_, d_grad_muscl_, d_grad_visc_, need_muscl, need_visc);
  }
}

void CudaResidualEvaluator::update_effective_viscosity() {
  const int nc = dmesh_.n_cells;
  const double cp_over_pr = (cfg_.gamma * cfg_.R / (cfg_.gamma - 1.0)) / cfg_.Pr;
  k_update_eff_visc<<<grid_for(nc), kBlock>>>(nc, cp_over_pr, d_mu_mol_, d_mu_t_, d_kappa_t_,
                                              d_mu_eff_, d_kappa_eff_);
}

void CudaResidualEvaluator::finish_residual_on_device(double* d_R_soa, bool compute_dt) {
  const int nc = dmesh_.n_cells;
  const int nf_int = dmesh_.n_interior_faces;
  const int nf_tot = dmesh_.n_faces;
  const double cv = cfg_.R / (cfg_.gamma - 1.0);
  const bool need_muscl = !cfg_.first_order;

  if (need_muscl && cfg_.bnd_grad_extrap && dmesh_.n_bnd_grad_corrs > 0) {
    k_bnd_grad_extrap_read<<<grid_for(dmesh_.n_bnd_grad_corrs), kBlock>>>(
        dmesh_.n_bnd_grad_corrs, nc, dmesh_.d_bgc_c1, dmesh_.d_bgc_c2, dmesh_.d_bgc_nx,
        dmesh_.d_bgc_ny, dmesh_.d_bgc_nz, dmesh_.d_bgc_t, d_grad_muscl_, d_gn_buf_);
    k_bnd_grad_extrap_apply<<<1, 1>>>(dmesh_.n_bnd_grad_corrs, nc, dmesh_.d_bgc_own,
                                      dmesh_.d_bgc_nx, dmesh_.d_bgc_ny, dmesh_.d_bgc_nz,
                                      d_gn_buf_, d_grad_muscl_);
  }
  if (need_muscl) {
    const bool use_si = cfg_.vk_scale_invariant && cfg_.limiter == LimiterKind::Venkatakrishnan && cfg_.vk_k > 0.0 && nc > 0;
    if (use_si) {
      k_vk_prim_scale2<<<5, 256>>>(nc, d_prim_, d_vk_scale2_);
    }
    k_vk_limiter<<<grid_for(nc), kBlock>>>(
        nc, static_cast<int>(cfg_.limiter), cfg_.vk_k, use_si, inv_total_vol_, d_vk_scale2_,
        dmesh_.d_lim_g_ptr, dmesh_.d_lim_g_nb, dmesh_.d_lim_g_rot_id, dmesh_.d_ls_rot_mats,
        dmesh_.d_lim_l_ptr,
        dmesh_.d_lim_rx, dmesh_.d_lim_ry, dmesh_.d_lim_rz, dmesh_.d_cell_vol,
        d_prim_, d_grad_muscl_, d_phi_);
  }

  const bool mrf_on = cfg_.mrf.enabled();
  const double ox = cfg_.mrf.omega[0], oy = cfg_.mrf.omega[1], oz = cfg_.mrf.omega[2];
  const double r0x = cfg_.mrf.origin[0], r0y = cfg_.mrf.origin[1], r0z = cfg_.mrf.origin[2];

  if (nf_int > 0) {
    k_interior_faces<<<grid_for(nf_int), kBlock>>>(
        nf_int, nc, nf_tot, cfg_.gamma, cv, static_cast<int>(cfg_.flux), cfg_.first_order,
        cfg_.muscl_kappa, cfg_.enable_viscous, mrf_on, ox, oy, oz, r0x, r0y, r0z,
        dmesh_.d_face_owner, dmesh_.d_face_neighbour,
        dmesh_.d_face_nx, dmesh_.d_face_ny, dmesh_.d_face_nz, dmesh_.d_face_area,
        dmesh_.d_face_fx, dmesh_.d_face_fy, dmesh_.d_face_fz, dmesh_.d_face_d_owner,
        dmesh_.d_face_d_neighbour, dmesh_.d_cell_cx, dmesh_.d_cell_cy, dmesh_.d_cell_cz, d_prim_,
        d_grad_muscl_, d_phi_, d_grad_visc_, d_mu_eff_, d_kappa_eff_, d_face_flux_, d_face_sr_);
  }
  if (dmesh_.n_periodic_pairs > 0) {
    k_periodic_faces<<<grid_for(dmesh_.n_periodic_pairs), kBlock>>>(
        dmesh_.n_periodic_pairs, nc, nf_tot, cfg_.gamma, cv, static_cast<int>(cfg_.flux),
        cfg_.first_order, cfg_.muscl_kappa, cfg_.enable_viscous, mrf_on, ox, oy, oz, r0x, r0y, r0z,
        dmesh_.d_per_face_a,
        dmesh_.d_per_face_b, dmesh_.d_per_cell_a, dmesh_.d_per_cell_b,
        dmesh_.d_per_rot, dmesh_.d_per_is_rot, dmesh_.d_face_nx,
        dmesh_.d_face_ny, dmesh_.d_face_nz, dmesh_.d_face_area, dmesh_.d_face_fx, dmesh_.d_face_fy,
        dmesh_.d_face_fz, dmesh_.d_face_d_owner, dmesh_.d_cell_cx, dmesh_.d_cell_cy,
        dmesh_.d_cell_cz, d_prim_, d_grad_muscl_, d_phi_, d_grad_visc_, d_mu_eff_, d_kappa_eff_,
        d_face_flux_, d_face_sr_);
  }
  if (dmesh_.n_bnd_faces_desc > 0) {
    k_boundary_faces<<<grid_for(dmesh_.n_bnd_faces_desc), kBlock>>>(
        dmesh_.n_bnd_faces_desc, nc, nf_tot, cfg_.gamma, cfg_.R, cv, static_cast<int>(cfg_.flux),
        cfg_.enable_viscous, mrf_on, ox, oy, oz, r0x, r0y, r0z,
        dmesh_.d_bf_face, dmesh_.d_bf_kind, dmesh_.d_bf_c2, dmesh_.d_bf_c3,
        dmesh_.d_bf_d2, dmesh_.d_bf_d3, dmesh_.d_bf_p, dmesh_.d_bf_T, dmesh_.d_bf_u,
        dmesh_.d_bf_v, dmesh_.d_bf_w, dmesh_.d_bf_mrf_scale, dmesh_.d_face_owner, dmesh_.d_face_nx, dmesh_.d_face_ny,
        dmesh_.d_face_nz, dmesh_.d_face_area, dmesh_.d_face_fx, dmesh_.d_face_fy, dmesh_.d_face_fz,
        dmesh_.d_face_d_owner, d_prim_, d_grad_visc_,
        d_mu_eff_, d_kappa_eff_, d_face_flux_, d_face_sr_);
  }

  k_gather_cell_residual<<<grid_for(nc), kBlock>>>(
      nc, nf_tot, cfg_.cfl, compute_dt, mrf_on, ox, oy, oz,
      dmesh_.d_cf_ptr, dmesh_.d_cf_face, dmesh_.d_cf_sign,
      dmesh_.d_cell_vol, d_prim_, d_face_flux_, d_face_sr_, d_R_soa, d_dt_);
}

void CudaResidualEvaluator::evaluate_on_device(const double* d_U_soa, double* d_R_soa,
                                               bool compute_dt) {
  prepare_primitives_and_gradients(d_U_soa, false);
  finish_residual_on_device(d_R_soa, compute_dt);
}

void CudaResidualEvaluator::evaluate(const StateField& states, std::vector<Flux5>& residual_out) {
  upload_state(states, d_U_internal_);
  evaluate_on_device(d_U_internal_, d_R_internal_, true);
  download_residual(d_R_internal_, residual_out);
}

}  // namespace rans::cuda
