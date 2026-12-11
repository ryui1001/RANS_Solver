// ============================================================================
// ① 役割 (Role):
//    NV = 5 / 6 / 7 統一の完全 GPU 常駐・強連成 Newton-Krylov ソルバを実装する。
//    Chisholm–Zingg スケーリング・cuBLAS 右前処理 GMRES(m)・
//    Decoupled / FullBlock 前処理・Ceze–Fidkowski Constrained PTC を備える。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CudaCoupledNewtonKrylovSolver::evaluate_coupled(): 検証用ホスト入出力評価
//    - CudaCoupledNewtonKrylovSolver::solve(): GPU 常駐連成 JFNK 求解
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3, §5
// ============================================================================
#include "rans/cuda/cuda_coupled_nk.hpp"

#include <cublas_v2.h>
#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "rans/core/state.hpp"

namespace rans::cuda {
namespace {

using Clock = std::chrono::steady_clock;

inline double elapsed_ms(Clock::time_point t0) {
  return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

inline void cuda_check(cudaError_t err, const char* what) {
  if (err != cudaSuccess) {
    throw SolverError(ErrCode::InvalidParameter,
                      std::string("CUDA error in CudaCoupledNewtonKrylovSolver (") + what + "): " +
                          cudaGetErrorString(err));
  }
}

inline void cublas_check(cublasStatus_t st, const char* what) {
  if (st != CUBLAS_STATUS_SUCCESS) {
    throw SolverError(ErrCode::InvalidParameter,
                      std::string("cuBLAS error in CudaCoupledNewtonKrylovSolver (") + what +
                          "): code " + std::to_string(static_cast<int>(st)));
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
// Device kernels for scaling, perturbation, matvec, preconditioning, admissibility
// ============================================================================
__global__ void k_compute_cell_row_scale(int nc, bool enabled, double /*base_cfl*/,
                                         const double* __restrict__ cell_vol,
                                         const double* __restrict__ dt,
                                         double* __restrict__ cell_row_scale) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  if (!enabled) {
    cell_row_scale[c] = 1.0;
    return;
  }
  // Diagonal PTC equilibration S_r = sqrt(dt_c / V_c) (cancels wall-normal stretching, equilibrates streamwise/far-field area)
  cell_row_scale[c] = sqrt(fmax(dt[c], 1.0e-30) / fmax(cell_vol[c], 1.0e-30));
}

__global__ void k_scaled_sq_norm(int nc, int nv,
                                 const double* __restrict__ R,
                                 const double* __restrict__ row_scale,
                                 const double* __restrict__ cell_row_scale,
                                 double* __restrict__ out_sq) {
  const int m = blockIdx.x;
  if (m >= nv) return;
  __shared__ double sdata[256];
  const int tid = threadIdx.x;
  const double rs = row_scale[m];
  const double* Rm = R + static_cast<std::size_t>(m) * nc;
  double acc = 0.0;
  for (int c = tid; c < nc; c += blockDim.x) {
    const double v = Rm[c] * rs * cell_row_scale[c];
    acc += v * v;
  }
  sdata[tid] = acc;
  __syncthreads();
  for (int stride = blockDim.x / 2; stride > 0; stride >>= 1) {
    if (tid < stride) sdata[tid] += sdata[tid + stride];
    __syncthreads();
  }
  if (tid == 0) out_sq[m] = sdata[0];
}

__global__ void k_make_rhs_and_uscaled(int nc, int nv,
                                       const double* __restrict__ R0,
                                       const double* __restrict__ U,
                                       const double* __restrict__ row_scale,
                                       const double* __restrict__ cell_row_scale,
                                       const double* __restrict__ col_scale,
                                       double* __restrict__ rhs_hat,
                                       double* __restrict__ u_scaled_out) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  const int n_dof = nc * nv;
  if (idx >= n_dof) return;
  const int m = idx / nc;
  const int c = idx - m * nc;
  rhs_hat[idx] = -R0[idx] * row_scale[m] * cell_row_scale[c];
  u_scaled_out[idx] = U[idx] / col_scale[m];
}

__global__ void k_perturb_state(int nc, int nv, double eps,
                                const double* __restrict__ U,
                                const double* __restrict__ z_hat,
                                const double* __restrict__ col_scale,
                                double* __restrict__ U_probe) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  const int n_dof = nc * nv;
  if (idx >= n_dof) return;
  const int m = idx / nc;
  U_probe[idx] = U[idx] + eps * col_scale[m] * z_hat[idx];
}

__global__ void k_matvec_finish(int nc, int nv, double inv_eps, double ptc_scale,
                                const double* __restrict__ cell_vol,
                                const double* __restrict__ dt,
                                const double* __restrict__ R0,
                                const double* __restrict__ R_probe,
                                const double* __restrict__ z_hat,
                                const double* __restrict__ col_scale,
                                const double* __restrict__ row_scale,
                                const double* __restrict__ cell_row_scale,
                                double* __restrict__ y_hat) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  const int n_dof = nc * nv;
  if (idx >= n_dof) return;
  const int m = idx / nc;
  const int c = idx - m * nc;
  const double ptc = ptc_scale * (cell_vol[c] / fmax(dt[c], 1.0e-30));
  const double dv_phys = col_scale[m] * z_hat[idx];
  const double jv = (R_probe[idx] - R0[idx]) * inv_eps;
  y_hat[idx] = row_scale[m] * cell_row_scale[c] * (ptc * dv_phys + jv);
}

__global__ void k_perturb_single_var(int nc, int var_idx, double eps_j,
                                     double* __restrict__ U_probe) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  U_probe[var_idx * nc + c] += eps_j;
}

__device__ inline void scalar_face_coeff(int c, int nb, int f, double sign, int nc, int s,
                                         bool is_sst,
                                         const double* __restrict__ f_nx,
                                         const double* __restrict__ f_ny,
                                         const double* __restrict__ f_nz,
                                         const double* __restrict__ f_area,
                                         const double* __restrict__ f_do,
                                         const double* __restrict__ f_dn,
                                         const double* __restrict__ prim,
                                         const double* __restrict__ mu_mol,
                                         const double* __restrict__ phi_s,
                                         const double* __restrict__ diff_cell,
                                         double& diag_add, double& off_val) {
  const double uf = 0.5 * (prim[1 * nc + c] + prim[1 * nc + nb]);
  const double vf = 0.5 * (prim[2 * nc + c] + prim[2 * nc + nb]);
  const double wf = 0.5 * (prim[3 * nc + c] + prim[3 * nc + nb]);
  const double area = f_area[f];
  const double un = sign * (uf * f_nx[f] + vf * f_ny[f] + wf * f_nz[f]);
  const double dist = fmax(f_do[f] + f_dn[f], 1.0e-30);
  double mdot = 0.0;
  double diff = 0.0;
  if (!is_sst) {
    const double rho_c = fmax(prim[0 * nc + c], 1.0e-12);
    const double rho_n = fmax(prim[0 * nc + nb], 1.0e-12);
    const double nu_f = 0.5 * (mu_mol[c] / rho_c + mu_mol[nb] / rho_n);
    const double nh_f = fmax(0.5 * (phi_s[c] + phi_s[nb]), 0.0);
    mdot = un * area;
    diff = ((nu_f + nh_f) / (2.0 / 3.0)) * (area / dist);
  } else {
    const double rho_f = 0.5 * (fmax(prim[0 * nc + c], 1.0e-12) + fmax(prim[0 * nc + nb], 1.0e-12));
    const double df = 0.5 * (diff_cell[s * nc + c] + diff_cell[s * nc + nb]);
    mdot = rho_f * un * area;
    diff = df * (area / dist);
  }
  diag_add = fmax(mdot, 0.0) + diff;
  off_val = fmin(mdot, 0.0) - diff;
}

__global__ void k_compute_dual_time_hist(int nc, int nv, double alpha1_over_dt,
                                         double alpha2_over_dt, bool has_nm1,
                                         bool turb_density_weighted,
                                         const double* __restrict__ cell_vol,
                                         const double* __restrict__ U_n,
                                         const double* __restrict__ U_nm1,
                                         double* __restrict__ hist_src) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  const int n_dof = nc * nv;
  if (idx >= n_dof) return;
  const int m = idx / nc;
  const int c = idx - m * nc;
  const double wn = (m >= 5 && turb_density_weighted) ? U_n[c] : 1.0;
  double acc = alpha1_over_dt * wn * U_n[idx];
  if (has_nm1 && U_nm1 != nullptr) {
    const double wnm1 = (m >= 5 && turb_density_weighted) ? U_nm1[c] : 1.0;
    acc += alpha2_over_dt * wnm1 * U_nm1[idx];
  }
  hist_src[idx] = cell_vol[c] * acc;
}

__global__ void k_add_dual_time_residual(int nc, int nv, double alpha0_over_dt,
                                         bool turb_density_weighted,
                                         const double* __restrict__ cell_vol,
                                         const double* __restrict__ U,
                                         const double* __restrict__ hist_src,
                                         double* __restrict__ R) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  const int n_dof = nc * nv;
  if (idx >= n_dof) return;
  const int m = idx / nc;
  const int c = idx - m * nc;
  const double w = (m >= 5 && turb_density_weighted) ? U[c] : 1.0;
  R[idx] += cell_vol[c] * alpha0_over_dt * w * U[idx] + hist_src[idx];
}

__global__ void k_add_dual_time_turb_only(int nc, int ns, double alpha0_over_dt,
                                          bool turb_density_weighted,
                                          const double* __restrict__ cell_vol,
                                          const double* __restrict__ rho_base,
                                          const double* __restrict__ phi_probe,
                                          const double* __restrict__ hist_src_turb,
                                          double* __restrict__ R_turb) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  const int n_tot = nc * ns;
  if (idx >= n_tot) return;
  const int s = idx / nc;
  const int c = idx - s * nc;
  const double w = turb_density_weighted ? rho_base[c] : 1.0;
  R_turb[idx] += cell_vol[c] * alpha0_over_dt * w * phi_probe[idx] + hist_src_turb[idx];
}

__global__ void k_build_turb_line_sgs(
    int nc, int s, int nnz_off, bool is_sst, double ptc_scale, double phys_diag,
    const double* __restrict__ cell_vol, const double* __restrict__ dt,
    const double* __restrict__ prim, const double* __restrict__ mu_mol,
    const double* __restrict__ phi_s, const double* __restrict__ lam,
    const double* __restrict__ diff_cell,
    const int* __restrict__ ym_face, const int* __restrict__ ym_nb, const double* __restrict__ ym_sign,
    const int* __restrict__ yp_face, const int* __restrict__ yp_nb, const double* __restrict__ yp_sign,
    const int* __restrict__ off_ptr, const int* __restrict__ off_face,
    const int* __restrict__ off_nb, const double* __restrict__ off_sign,
    const double* __restrict__ f_nx, const double* __restrict__ f_ny,
    const double* __restrict__ f_nz, const double* __restrict__ f_area,
    const double* __restrict__ f_do, const double* __restrict__ f_dn,
    double* __restrict__ diag_out, double* __restrict__ lower_out,
    double* __restrict__ upper_out, double* __restrict__ off_out) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double vol = cell_vol[c];
  const double w_phys = is_sst ? fmax(prim[0 * nc + c], 1.0e-12) : 1.0;
  double d = ptc_scale * (vol / fmax(dt[c], 1.0e-30)) + phys_diag * vol * w_phys;
  if (lam != nullptr) {
    d += vol * fmax(lam[s * nc + c], 0.0);
  }
  double lo = 0.0, hi = 0.0;
  const int fm = ym_face[c];
  if (fm >= 0 && ym_nb[c] >= 0) {
    double da = 0.0, ov = 0.0;
    scalar_face_coeff(c, ym_nb[c], fm, ym_sign[c], nc, s, is_sst, f_nx, f_ny, f_nz, f_area,
                      f_do, f_dn, prim, mu_mol, phi_s, diff_cell, da, ov);
    d += da;
    lo = ov;
  }
  const int fp = yp_face[c];
  if (fp >= 0 && yp_nb[c] >= 0) {
    double da = 0.0, ov = 0.0;
    scalar_face_coeff(c, yp_nb[c], fp, yp_sign[c], nc, s, is_sst, f_nx, f_ny, f_nz, f_area,
                      f_do, f_dn, prim, mu_mol, phi_s, diff_cell, da, ov);
    d += da;
    hi = ov;
  }
  const int o0 = off_ptr[c], o1 = off_ptr[c + 1];
  for (int k = o0; k < o1; ++k) {
    const int nb = off_nb[k];
    if (nb < 0) {
      off_out[static_cast<std::size_t>(s) * nnz_off + k] = 0.0;
      continue;
    }
    double da = 0.0, ov = 0.0;
    scalar_face_coeff(c, nb, off_face[k], off_sign[k], nc, s, is_sst, f_nx, f_ny, f_nz, f_area,
                      f_do, f_dn, prim, mu_mol, phi_s, diff_cell, da, ov);
    d += da;
    off_out[static_cast<std::size_t>(s) * nnz_off + k] = ov;
  }
  diag_out[s * nc + c] = fmax(d, 1.0e-30);
  lower_out[s * nc + c] = lo;
  upper_out[s * nc + c] = hi;
}

__global__ void k_add_turb_fd_src_diag(int nc, int s, double inv_eps,
                                       const double* __restrict__ R0_turb,
                                       const double* __restrict__ R_probe_turb,
                                       double* __restrict__ diag_out) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double dR_du = (R_probe_turb[s * nc + c] - R0_turb[s * nc + c]) * inv_eps;
  if (dR_du > 0.0) {
    diag_out[s * nc + c] += dR_du;
  }
}

__global__ void k_turb_bnd_diag(int n_bf, int nc, int s, bool is_sst,
                                const int* __restrict__ bf_face,
                                const int* __restrict__ bf_has_bc,
                                const int* __restrict__ f_owner,
                                const double* __restrict__ f_nx, const double* __restrict__ f_ny,
                                const double* __restrict__ f_nz, const double* __restrict__ f_area,
                                const double* __restrict__ f_do,
                                const double* __restrict__ prim, const double* __restrict__ mu_mol,
                                const double* __restrict__ phi_s,
                                const double* __restrict__ diff_cell,
                                double* __restrict__ diag_out) {
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n_bf) return;
  if (!bf_has_bc[k]) return;
  const int f = bf_face[k];
  const int c = f_owner[f];
  const double area = f_area[f];
  const double dist = fmax(f_do[f], 1.0e-30);
  const double un = prim[1 * nc + c] * f_nx[f] + prim[2 * nc + c] * f_ny[f] + prim[3 * nc + c] * f_nz[f];
  double add = 0.0;
  if (!is_sst) {
    const double rho = fmax(prim[0 * nc + c], 1.0e-12);
    const double nu = mu_mol[c] / rho;
    const double nh = fmax(phi_s[c], 0.0);
    add = fmax(un, 0.0) * area + ((nu + nh) / (2.0 / 3.0)) * (area / dist);
  } else {
    const double rho = fmax(prim[0 * nc + c], 1.0e-12);
    add = fmax(rho * un, 0.0) * area + diff_cell[s * nc + c] * (area / dist);
  }
  atomicAdd(&diag_out[s * nc + c], add);
}

__global__ void k_turb_line_sgs_color(int c_beg, int c_end, int nc, int s,
                                      const int* __restrict__ color_lines,
                                      const int* __restrict__ line_ptr,
                                      const int* __restrict__ line_cells,
                                      const int* __restrict__ off_ptr,
                                      const int* __restrict__ off_nb,
                                      const double* __restrict__ diag_s,
                                      const double* __restrict__ lower_s,
                                      const double* __restrict__ upper_s,
                                      const double* __restrict__ off_s,
                                      const double* __restrict__ r_hat,
                                      const double* __restrict__ row_scale,
                                      const double* __restrict__ cell_row_scale,
                                      double* __restrict__ work_cp,
                                      double* __restrict__ work_dp,
                                      double* __restrict__ turb_x_s) {
  const int tid = blockIdx.x * blockDim.x + threadIdx.x;
  const int idx = c_beg + tid;
  if (idx >= c_end) return;
  const int li = color_lines[idx];
  const int p0 = line_ptr[li];
  const int p1 = line_ptr[li + 1];
  if (p0 >= p1) return;
  const int m = 5 + s;
  const double inv_rs = 1.0 / row_scale[m];

  // Forward sweep along wall-normal line with cross-line Gauss-Seidel RHS
  int c0 = line_cells[p0];
  double d0 = fmax(diag_s[c0], 1.0e-30);
  double b0 = r_hat[m * nc + c0] * inv_rs / cell_row_scale[c0];
  for (int k = off_ptr[c0]; k < off_ptr[c0 + 1]; ++k) {
    const int nb = off_nb[k];
    if (nb >= 0) b0 -= off_s[k] * turb_x_s[nb];
  }
  work_cp[c0] = upper_s[c0] / d0;
  work_dp[c0] = b0 / d0;

  for (int p = p0 + 1; p < p1; ++p) {
    const int c = line_cells[p];
    const int cm = line_cells[p - 1];
    double rhs = r_hat[m * nc + c] * inv_rs / cell_row_scale[c];
    for (int k = off_ptr[c]; k < off_ptr[c + 1]; ++k) {
      const int nb = off_nb[k];
      if (nb >= 0) rhs -= off_s[k] * turb_x_s[nb];
    }
    const double a = lower_s[c];
    const double denom = diag_s[c] - a * work_cp[cm];
    const double inv_den = (fabs(denom) > 1.0e-30) ? (1.0 / denom) : (1.0 / fmax(diag_s[c], 1.0e-30));
    work_cp[c] = upper_s[c] * inv_den;
    work_dp[c] = (rhs - a * work_dp[cm]) * inv_den;
  }

  // Backward substitution
  int clast = line_cells[p1 - 1];
  double x_next = work_dp[clast];
  turb_x_s[clast] = x_next;
  for (int p = p1 - 2; p >= p0; --p) {
    const int c = line_cells[p];
    x_next = work_dp[c] - work_cp[c] * x_next;
    turb_x_s[c] = x_next;
  }
}

__global__ void k_scale_turb_out(int nc, int s,
                                 const double* __restrict__ turb_x_s,
                                 const double* __restrict__ col_scale,
                                 double* __restrict__ z_hat) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const int m = 5 + s;
  z_hat[m * nc + c] = turb_x_s[c] / col_scale[m];
}

__global__ void k_fill_full_block_col(int nc, int nv, int j, double inv_eps, double ptc_scale,
                                      const double* __restrict__ cell_vol,
                                      const double* __restrict__ dt,
                                      const double* __restrict__ R0,
                                      const double* __restrict__ R_probe,
                                      double* __restrict__ full_blk) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double ptc = ptc_scale * (cell_vol[c] / fmax(dt[c], 1.0e-30));
  const int base = c * nv * nv;
  for (int i = 0; i < nv; ++i) {
    double val = (R_probe[i * nc + c] - R0[i * nc + c]) * inv_eps;
    if (i == j) val += ptc;
    full_blk[base + i * nv + j] = val;
  }
}

__global__ void k_unscale_mean_rhs(int nc, const double* __restrict__ r_hat,
                                   const double* __restrict__ row_scale,
                                   const double* __restrict__ cell_row_scale,
                                   double* __restrict__ mean_rhs) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  if (idx >= 5 * nc) return;
  const int m = idx / nc;
  const int c = idx - m * nc;
  mean_rhs[idx] = r_hat[idx] / (row_scale[m] * cell_row_scale[c]);
}

__global__ void k_unscale_coupled_rhs(int nc, int nv, const double* __restrict__ r_hat,
                                      const double* __restrict__ row_scale,
                                      const double* __restrict__ cell_row_scale,
                                      double* __restrict__ rhs_phys) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  if (idx >= nv * nc) return;
  const int m = idx / nc;
  const int c = idx - m * nc;
  rhs_phys[idx] = r_hat[idx] / (row_scale[m] * cell_row_scale[c]);
}

__global__ void k_scale_coupled_out(int nc, int nv, const double* __restrict__ sol_phys,
                                    const double* __restrict__ col_scale,
                                    double* __restrict__ z_hat) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  if (idx >= nv * nc) return;
  const int m = idx / nc;
  z_hat[idx] = sol_phys[idx] / col_scale[m];
}

__global__ void k_scale_decoupled_out(int nc, int ns,
                                      const double* __restrict__ mean_out,
                                      const double* __restrict__ r_hat,
                                      const double* __restrict__ turb_diag,
                                      const double* __restrict__ row_scale,
                                      const double* __restrict__ cell_row_scale,
                                      const double* __restrict__ col_scale,
                                      double* __restrict__ z_hat) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double crs = cell_row_scale[c];
  for (int m = 0; m < 5; ++m) {
    z_hat[m * nc + c] = mean_out[m * nc + c] / col_scale[m];
  }
  for (int s = 0; s < ns; ++s) {
    const int m = 5 + s;
    const double r_phys = r_hat[m * nc + c] / (row_scale[m] * crs);
    const double d = turb_diag[s * nc + c];
    z_hat[m * nc + c] = (r_phys / d) / col_scale[m];
  }
}

__global__ void k_apply_full_block(int nc, int nv,
                                   const double* __restrict__ full_blk,
                                   const double* __restrict__ r_hat,
                                   const double* __restrict__ row_scale,
                                   const double* __restrict__ cell_row_scale,
                                   const double* __restrict__ col_scale,
                                   double* __restrict__ z_hat) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;

  double a[7][7];
  double b[7];
  const double crs = cell_row_scale[c];
  const double* mat = &full_blk[c * nv * nv];
  for (int i = 0; i < nv; ++i) {
    b[i] = r_hat[i * nc + c] / (row_scale[i] * crs);
    for (int j = 0; j < nv; ++j) {
      a[i][j] = mat[i * nv + j];
    }
  }

  bool ok = true;
  for (int k = 0; k < nv; ++k) {
    int piv = k;
    double max_v = fabs(a[k][k]);
    for (int i = k + 1; i < nv; ++i) {
      const double v = fabs(a[i][k]);
      if (v > max_v) {
        max_v = v;
        piv = i;
      }
    }
    if (max_v < 1.0e-30 || !isfinite(max_v)) {
      ok = false;
      break;
    }
    if (piv != k) {
      for (int j = k; j < nv; ++j) {
        const double tmp = a[k][j];
        a[k][j] = a[piv][j];
        a[piv][j] = tmp;
      }
      const double tb = b[k];
      b[k] = b[piv];
      b[piv] = tb;
    }
    const double inv_p = 1.0 / a[k][k];
    for (int i = k + 1; i < nv; ++i) {
      const double f = a[i][k] * inv_p;
      for (int j = k + 1; j < nv; ++j) {
        a[i][j] -= f * a[k][j];
      }
      b[i] -= f * b[k];
    }
  }

  double sol[7];
  if (ok) {
    for (int i = nv - 1; i >= 0; --i) {
      double s = b[i];
      for (int j = i + 1; j < nv; ++j) s -= a[i][j] * sol[j];
      sol[i] = s / a[i][i];
      if (!isfinite(sol[i])) {
        ok = false;
        break;
      }
    }
  }
  if (!ok) {
    for (int i = 0; i < nv; ++i) {
      const double d = mat[i * nv + i];
      const double rhs_i = r_hat[i * nc + c] / (row_scale[i] * crs);
      sol[i] = (fabs(d) > 1.0e-30) ? (rhs_i / d) : 0.0;
    }
  }
  for (int m = 0; m < nv; ++m) {
    z_hat[m * nc + c] = sol[m] / col_scale[m];
  }
}

__global__ void k_scale_du(int nc, int nv,
                           const double* __restrict__ x_hat,
                           const double* __restrict__ col_scale,
                           double* __restrict__ du) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  if (idx >= nc * nv) return;
  const int m = idx / nc;
  du[idx] = col_scale[m] * x_hat[idx];
}

__global__ void k_trial_update(int nc, int nv, double alpha, bool allow_neg_t0,
                               const double* __restrict__ U_base,
                               const double* __restrict__ du,
                               double* __restrict__ U_cand) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  const int n_dof = nc * nv;
  if (idx >= n_dof) return;
  double v = U_base[idx] + alpha * du[idx];
  const int m = idx / nc;
  if (m == 5 && !allow_neg_t0) {
    // Enforce positivity floor on non-negative turbulence scalar (SST k >= 1e-12, SA nu_hat >= 0)
    const double floor_val = (nv >= 7) ? 1.0e-12 : 0.0;
    if (v < floor_val) v = floor_val;
  }
  U_cand[idx] = v;
}

__global__ void k_check_admissible(int nc, int nv, double gamma, double max_rel_change,
                                   bool allow_neg_t0, bool allow_neg_t1,
                                   const double* __restrict__ U_base,
                                   const double* __restrict__ U_cand,
                                   int* __restrict__ ok_flag) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double rb = U_base[0 * nc + c];
  const double rc = U_cand[0 * nc + c];
  if (!isfinite(rc) || rc <= 0.0) {
    atomicExch(ok_flag, 0);
    return;
  }
  if (fabs(rc - rb) > max_rel_change * fmax(rb, 1.0e-30)) {
    atomicExch(ok_flag, 0);
    return;
  }

  const double ub = U_base[1 * nc + c] / rb;
  const double vb = U_base[2 * nc + c] / rb;
  const double wb = U_base[3 * nc + c] / rb;
  const double pb = (gamma - 1.0) * (U_base[4 * nc + c] - 0.5 * rb * (ub * ub + vb * vb + wb * wb));

  const double uc = U_cand[1 * nc + c] / rc;
  const double vc = U_cand[2 * nc + c] / rc;
  const double wc = U_cand[3 * nc + c] / rc;
  const double e_c = U_cand[4 * nc + c];
  const double pc = (gamma - 1.0) * (e_c - 0.5 * rc * (uc * uc + vc * vc + wc * wc));
  if (!isfinite(uc) || !isfinite(vc) || !isfinite(wc) || !isfinite(pc) || pc <= 0.0) {
    atomicExch(ok_flag, 0);
    return;
  }
  if (fabs(pc - pb) > max_rel_change * fmax(pb, 1.0e-30)) {
    atomicExch(ok_flag, 0);
    return;
  }

  if (nv >= 6) {
    const double t0 = U_cand[5 * nc + c];
    if (!isfinite(t0) || (!allow_neg_t0 && t0 < 0.0)) {
      atomicExch(ok_flag, 0);
      return;
    }
  }
  if (nv >= 7) {
    const double t1 = U_cand[6 * nc + c];
    if (!isfinite(t1) || (!allow_neg_t1 && t1 <= 0.0)) {
      atomicExch(ok_flag, 0);
      return;
    }
  }
}

}  // namespace

// ============================================================================
// CudaCoupledNewtonKrylovSolver lifecycle
// ============================================================================
CudaCoupledNewtonKrylovSolver::CudaCoupledNewtonKrylovSolver(
    CudaResidualEvaluator& residual, CudaLineSgsPreconditioner& mean_precond,
    CudaTurbTransport* turb, CoupledNkConfig cfg)
    : residual_(residual), mean_precond_(mean_precond), turb_(turb), cfg_(cfg) {
  nc_ = residual_.n_cells();
  ns_ = (turb_ != nullptr) ? turb_->n_scalars() : 0;
  nv_ = 5 + ns_;
  n_dof_ = nv_ * nc_;
  basis_vecs_ = std::max(1, cfg_.gmres_restart) + 1;

  cublasHandle_t h = nullptr;
  cublas_check(cublasCreate(&h), "cublasCreate");
  cublas_handle_ = h;
  allocate();
}

CudaCoupledNewtonKrylovSolver::~CudaCoupledNewtonKrylovSolver() {
  release();
  if (cublas_handle_) {
    cublasDestroy(static_cast<cublasHandle_t>(cublas_handle_));
    cublas_handle_ = nullptr;
  }
}

void CudaCoupledNewtonKrylovSolver::allocate() {
  const std::size_t nd = static_cast<std::size_t>(n_dof_);
  const std::size_t nc = static_cast<std::size_t>(nc_);
  d_U_ = dev_alloc<double>(nd);
  d_U_probe_ = dev_alloc<double>(nd);
  d_U_cand_ = dev_alloc<double>(nd);
  d_R0_ = dev_alloc<double>(nd);
  d_R_probe_ = dev_alloc<double>(nd);
  d_R_cand_ = dev_alloc<double>(nd);
  d_rhs_hat_ = dev_alloc<double>(nd);
  d_x_hat_ = dev_alloc<double>(nd);
  d_du_ = dev_alloc<double>(nd);
  d_z_hat_ = dev_alloc<double>(nd);
  d_w_hat_ = dev_alloc<double>(nd);
  d_V_ = dev_alloc<double>(static_cast<std::size_t>(basis_vecs_) * nd);

  d_mean_rhs_ = dev_alloc<double>(nd);
  d_mean_out_ = dev_alloc<double>(nd);
  if (ns_ > 0) {
    const auto& dm = residual_.device_mesh();
    nnz_off_ = 0;
    if (dm.d_off_ptr != nullptr && nc_ > 0) {
      cuda_check(cudaMemcpy(&nnz_off_, dm.d_off_ptr + nc_, sizeof(int), cudaMemcpyDeviceToHost),
                 "read nnz_off");
    }
    d_turb_diag_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * nc);
    d_turb_lower_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * nc);
    d_turb_upper_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * nc);
    d_turb_off_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * std::max(nnz_off_, 1));
    d_turb_x_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * nc);
    d_turb_work_ = dev_alloc<double>(2 * nc);
  }
  if (cfg_.precond_mode == CoupledPrecondKind::FullBlock) {
    d_full_blk_ = dev_alloc<double>(static_cast<std::size_t>(nv_ * nv_) * nc);
  }
  d_col_scale_ = dev_alloc<double>(7);
  d_row_scale_ = dev_alloc<double>(7);
  d_cell_row_scale_ = dev_alloc<double>(nc);
  d_norm_work_ = dev_alloc<double>(7);
  d_admissible_ = dev_alloc<int>(1);
}

void CudaCoupledNewtonKrylovSolver::release() noexcept {
  dev_free(d_U_);
  dev_free(d_U_probe_);
  dev_free(d_U_cand_);
  dev_free(d_R0_);
  dev_free(d_R_probe_);
  dev_free(d_R_cand_);
  dev_free(d_rhs_hat_);
  dev_free(d_x_hat_);
  dev_free(d_du_);
  dev_free(d_z_hat_);
  dev_free(d_w_hat_);
  dev_free(d_V_);
  dev_free(d_mean_rhs_);
  dev_free(d_mean_out_);
  dev_free(d_turb_diag_);
  dev_free(d_turb_lower_);
  dev_free(d_turb_upper_);
  dev_free(d_turb_off_);
  dev_free(d_turb_x_);
  dev_free(d_turb_work_);
  dev_free(d_full_blk_);
  dev_free(d_col_scale_);
  dev_free(d_row_scale_);
  dev_free(d_cell_row_scale_);
  dev_free(d_norm_work_);
  dev_free(d_admissible_);
  dev_free(d_U_hist_n_);
  dev_free(d_U_hist_nm1_);
  dev_free(d_hist_src_);
}

void CudaCoupledNewtonKrylovSolver::prepare_dual_time_on_device(const DualTimeState* dual_time) {
  if (dual_time == nullptr || !dual_time->coeffs.active() || dual_time->u_n == nullptr) {
    dual_time_active_ = false;
    dual_time_turb_density_weighted_ = false;
    dual_time_alpha0_over_dt_ = 0.0;
    return;
  }
  const std::size_t nd = static_cast<std::size_t>(n_dof_);
  if (d_U_hist_n_ == nullptr) d_U_hist_n_ = dev_alloc<double>(nd);
  if (d_U_hist_nm1_ == nullptr) d_U_hist_nm1_ = dev_alloc<double>(nd);
  if (d_hist_src_ == nullptr) d_hist_src_ = dev_alloc<double>(nd);

  upload_coupled_state(*dual_time->u_n, dual_time->turb_n, d_U_hist_n_);
  const bool has_nm1 = (dual_time->u_nm1 != nullptr && dual_time->coeffs.alpha2 != 0.0);
  if (has_nm1) {
    upload_coupled_state(*dual_time->u_nm1, dual_time->turb_nm1, d_U_hist_nm1_);
  }

  dual_time_active_ = true;
  dual_time_turb_density_weighted_ = dual_time->turb_density_weighted;
  dual_time_alpha0_over_dt_ = dual_time->coeffs.alpha0 / dual_time->coeffs.dt_phys;
  const double a1_dt = dual_time->coeffs.alpha1 / dual_time->coeffs.dt_phys;
  const double a2_dt = dual_time->coeffs.alpha2 / dual_time->coeffs.dt_phys;

  const int blk = 256;
  const int grd = (n_dof_ + blk - 1) / blk;
  k_compute_dual_time_hist<<<grd, blk>>>(nc_, nv_, a1_dt, a2_dt, has_nm1,
                                         dual_time_turb_density_weighted_,
                                         residual_.device_mesh().d_cell_vol, d_U_hist_n_,
                                         d_U_hist_nm1_, d_hist_src_);
}

void CudaCoupledNewtonKrylovSolver::upload_coupled_state(const StateField& states,
                                                         const TurbField* turb,
                                                         double* d_U) const {
  residual_.upload_state(states, d_U);
  if (ns_ > 0) {
    if (turb == nullptr || turb->n_scalars() != ns_) {
      throw SolverError(ErrCode::CountMismatch,
                        "CudaCoupledNewtonKrylovSolver: TurbField mismatch with NV");
    }
    const std::size_t nc = static_cast<std::size_t>(nc_);
    for (int s = 0; s < ns_; ++s) {
      const auto sp = turb->scalar(s);
      cuda_check(cudaMemcpy(d_U + static_cast<std::size_t>(5 + s) * nc, sp.data(),
                            nc * sizeof(double), cudaMemcpyHostToDevice),
                 "upload turb scalar");
    }
  }
}

void CudaCoupledNewtonKrylovSolver::download_coupled_state(const double* d_U, StateField& states,
                                                           TurbField* turb) const {
  residual_.download_state(d_U, states);
  if (ns_ > 0 && turb != nullptr) {
    const std::size_t nc = static_cast<std::size_t>(nc_);
    for (int s = 0; s < ns_; ++s) {
      auto sp = turb->scalar(s);
      cuda_check(cudaMemcpy(sp.data(), d_U + static_cast<std::size_t>(5 + s) * nc,
                            nc * sizeof(double), cudaMemcpyDeviceToHost),
                 "download turb scalar");
    }
  }
}

void CudaCoupledNewtonKrylovSolver::eval_coupled_on_device(const double* d_U, double* d_R,
                                                           bool compute_dt,
                                                           double& residual_ms_accum) {
  const auto t0 = Clock::now();
  residual_.prepare_primitives_and_gradients(d_U, /*force_visc_grad=*/ns_ > 0);
  if (turb_ != nullptr && ns_ > 0) {
    turb_->compute_eddy_viscosity(residual_.d_prim(), residual_.d_mu_mol(),
                                  residual_.d_grad_visc(),
                                  d_U + static_cast<std::size_t>(5) * nc_,
                                  residual_.d_mu_t_mut(), residual_.d_kappa_t_mut());
    residual_.update_effective_viscosity();
  }
  residual_.finish_residual_on_device(d_R, compute_dt);
  if (turb_ != nullptr && ns_ > 0) {
    turb_->evaluate_residual_on_device(residual_.d_prim(), residual_.d_mu_mol(),
                                       residual_.d_grad_visc(),
                                       d_U + static_cast<std::size_t>(5) * nc_,
                                       d_R + static_cast<std::size_t>(5) * nc_);
  }
  if (dual_time_active_) {
    const int blk = 256;
    const int grd = (n_dof_ + blk - 1) / blk;
    k_add_dual_time_residual<<<grd, blk>>>(nc_, nv_, dual_time_alpha0_over_dt_,
                                           dual_time_turb_density_weighted_,
                                           residual_.device_mesh().d_cell_vol, d_U, d_hist_src_,
                                           d_R);
  }
  residual_ms_accum += elapsed_ms(t0);
}

void CudaCoupledNewtonKrylovSolver::evaluate_coupled(const StateField& states,
                                                     const TurbField* turb,
                                                     std::vector<Flux5>& mean_res_out,
                                                     std::vector<double>* turb_res_soa_out,
                                                     const DualTimeState* dual_time) {
  prepare_dual_time_on_device(dual_time);
  upload_coupled_state(states, turb, d_U_);
  double dummy_ms = 0.0;
  eval_coupled_on_device(d_U_, d_R0_, /*compute_dt=*/false, dummy_ms);
  cuda_check(cudaDeviceSynchronize(), "evaluate_coupled sync");
  residual_.download_residual(d_R0_, mean_res_out);
  if (ns_ > 0 && turb_res_soa_out != nullptr) {
    const std::size_t count = static_cast<std::size_t>(ns_) * static_cast<std::size_t>(nc_);
    turb_res_soa_out->resize(count);
    cuda_check(cudaMemcpy(turb_res_soa_out->data(),
                          d_R0_ + static_cast<std::size_t>(5) * nc_,
                          count * sizeof(double), cudaMemcpyDeviceToHost),
               "download turb residual");
  }
  dual_time_active_ = false;
}

void CudaCoupledNewtonKrylovSolver::compute_scaling_on_device(const double* d_U) {
  auto h = static_cast<cublasHandle_t>(cublas_handle_);
  const double inv_sqrt_nc = 1.0 / std::sqrt(static_cast<double>(nc_));
  double urms[7] = {0.0};
  for (int m = 0; m < nv_; ++m) {
    double nrm = 0.0;
    cublas_check(cublasDnrm2(h, nc_, d_U + static_cast<std::size_t>(m) * nc_, 1, &nrm),
                 "scaling Dnrm2");
    urms[m] = nrm * inv_sqrt_nc;
  }
  const double mom_u = std::max(
      std::sqrt(urms[1] * urms[1] + urms[2] * urms[2] + urms[3] * urms[3]),
      std::max(urms[0], 1.0e-6));
  col_scale_[0] = std::max(urms[0], 1.0e-6);
  col_scale_[1] = mom_u;
  col_scale_[2] = mom_u;
  col_scale_[3] = mom_u;
  col_scale_[4] = std::max(urms[4], 1.0e-6);
  for (int m = 5; m < nv_; ++m) {
    col_scale_[m] = std::max(urms[m], 1.0e-6);
  }
  for (int m = 0; m < nv_; ++m) {
    row_scale_[m] = 1.0 / col_scale_[m];
  }
  cuda_check(cudaMemcpy(d_col_scale_, col_scale_, 7 * sizeof(double), cudaMemcpyHostToDevice),
             "upload col_scale");
  cuda_check(cudaMemcpy(d_row_scale_, row_scale_, 7 * sizeof(double), cudaMemcpyHostToDevice),
             "upload row_scale");

  // Per-cell geometric/diagonal row equilibration S_r = (dt / (cfl_base * V)), RMS-normalized to 1.0
  const int blk = 256;
  const int grd_c = (nc_ + blk - 1) / blk;
  k_compute_cell_row_scale<<<grd_c, blk>>>(
      nc_, cfg_.cell_row_scaling, residual_.config().cfl,
      residual_.device_mesh().d_cell_vol, residual_.d_dt(), d_cell_row_scale_);
  if (cfg_.cell_row_scaling && nc_ > 0) {
    double nrm = 0.0;
    cublas_check(cublasDnrm2(h, nc_, d_cell_row_scale_, 1, &nrm), "cell_row_scale Dnrm2");
    const double rms = nrm * inv_sqrt_nc;
    if (rms > 1.0e-30 && std::isfinite(rms)) {
      const double inv_rms = 1.0 / rms;
      cublas_check(cublasDscal(h, nc_, &inv_rms, d_cell_row_scale_, 1), "cell_row_scale Dscal");
    }
  }
}

double CudaCoupledNewtonKrylovSolver::scaled_norm_on_device(const double* d_R) const {
  k_scaled_sq_norm<<<nv_, 256>>>(nc_, nv_, d_R, d_row_scale_, d_cell_row_scale_, d_norm_work_);
  double h_sq[7] = {0.0};
  cuda_check(cudaMemcpy(h_sq, d_norm_work_, static_cast<std::size_t>(nv_) * sizeof(double),
                        cudaMemcpyDeviceToHost),
             "read scaled_sq_norm");
  double s2 = 0.0;
  for (int m = 0; m < nv_; ++m) s2 += h_sq[m];
  return std::sqrt(s2 / static_cast<double>(n_dof_));
}

void CudaCoupledNewtonKrylovSolver::build_precond_on_device(const double* d_U, const double* d_R0,
                                                            double cfl_cur,
                                                            double& residual_ms_accum,
                                                            double& precond_ms_accum) {
  if (!cfg_.use_preconditioner) return;
  const auto t0 = Clock::now();
  const double ptc_scale = residual_.config().cfl / std::max(cfl_cur, 1.0e-12);
  const double phys_diag = dual_time_active_ ? dual_time_alpha0_over_dt_ : 0.0;
  const int blk = 256;
  const int grd_c = (nc_ + blk - 1) / blk;
  const auto& dm = residual_.device_mesh();

  if (cfg_.precond_mode == CoupledPrecondKind::Decoupled) {
    // 1. Mean 5x5 FP64 Multicolor Line-SGS (exact 1st-order flux Jacobian + physical time diag)
    mean_precond_.build(residual_.d_prim(), residual_.d_mu_eff(), residual_.d_kappa_eff(),
                        residual_.d_dt(), ptc_scale, static_cast<int>(residual_.config().flux),
                        residual_.config().enable_viscous, phys_diag, residual_.config().mrf);
    // 2. Turbulence scalar wall-normal Line-SGS tridiagonal Jacobian (exact M-matrix)
    if (turb_ != nullptr && ns_ > 0) {
      const bool is_sst = (turb_->config().model == TurbModelKind::Sst);
      const int n_bf = dm.n_bnd_faces_desc;
      for (int s = 0; s < ns_; ++s) {
        const double* phi_s = d_U + static_cast<std::size_t>(5 + s) * nc_;
        k_build_turb_line_sgs<<<grd_c, blk>>>(
            nc_, s, std::max(nnz_off_, 1), is_sst, ptc_scale, is_sst ? 0.0 : phys_diag,
            dm.d_cell_vol, residual_.d_dt(),
            residual_.d_prim(), residual_.d_mu_mol(), phi_s, is_sst ? nullptr : turb_->d_lam(),
            turb_->d_diff(),
            dm.d_y_minus_face, dm.d_y_minus_nb, dm.d_y_minus_sign,
            dm.d_y_plus_face, dm.d_y_plus_nb, dm.d_y_plus_sign,
            dm.d_off_ptr, dm.d_off_face, dm.d_off_nb, dm.d_off_sign,
            dm.d_face_nx, dm.d_face_ny, dm.d_face_nz, dm.d_face_area, dm.d_face_d_owner,
            dm.d_face_d_neighbour, d_turb_diag_, d_turb_lower_, d_turb_upper_, d_turb_off_);
        if (is_sst) {
          const double eps_s = cfg_.fd_eps * col_scale_[5 + s];
          cuda_check(cudaMemcpy(d_U_probe_ + static_cast<std::size_t>(5) * nc_,
                                d_U + static_cast<std::size_t>(5) * nc_,
                                static_cast<std::size_t>(ns_) * nc_ * sizeof(double),
                                cudaMemcpyDeviceToDevice),
                     "copy turb for sst src diag");
          k_perturb_single_var<<<grd_c, blk>>>(nc_, s, eps_s,
                                               d_U_probe_ + static_cast<std::size_t>(5) * nc_);
          turb_->evaluate_residual_on_device(residual_.d_prim(), residual_.d_mu_mol(),
                                             residual_.d_grad_visc(),
                                             d_U_probe_ + static_cast<std::size_t>(5) * nc_,
                                             d_R_probe_ + static_cast<std::size_t>(5) * nc_);
          if (dual_time_active_) {
            k_add_dual_time_turb_only<<<(ns_ * nc_ + blk - 1) / blk, blk>>>(
                nc_, ns_, dual_time_alpha0_over_dt_, dual_time_turb_density_weighted_,
                dm.d_cell_vol, d_U, d_U_probe_ + static_cast<std::size_t>(5) * nc_,
                d_hist_src_ + static_cast<std::size_t>(5) * nc_,
                d_R_probe_ + static_cast<std::size_t>(5) * nc_);
          }
          k_add_turb_fd_src_diag<<<grd_c, blk>>>(
              nc_, s, 1.0 / eps_s, d_R0 + static_cast<std::size_t>(5) * nc_,
              d_R_probe_ + static_cast<std::size_t>(5) * nc_, d_turb_diag_);
        }
        if (n_bf > 0 && !is_sst) {
          const int* bf_has_bc = (s == 0) ? dm.d_bf_turb0_has_bc : dm.d_bf_turb1_has_bc;
          if (bf_has_bc != nullptr) {
            k_turb_bnd_diag<<<(n_bf + blk - 1) / blk, blk>>>(
                n_bf, nc_, s, is_sst, dm.d_bf_face, bf_has_bc, dm.d_face_owner,
                dm.d_face_nx, dm.d_face_ny, dm.d_face_nz, dm.d_face_area, dm.d_face_d_owner,
                residual_.d_prim(), residual_.d_mu_mol(), phi_s, turb_->d_diff(),
                d_turb_diag_);
          }
        }
      }
    }
    precond_ms_accum += elapsed_ms(t0);
  } else if (cfg_.precond_mode == CoupledPrecondKind::CoupledLineSgs) {
    const int turb_kind = (turb_ != nullptr) ? static_cast<int>(turb_->config().model) : 0;
    const bool sa_neg = (turb_ != nullptr) ? turb_->config().sa_neg : false;
    const bool sa_ft2 = (turb_ != nullptr) ? turb_->config().sa_use_ft2 : false;
    const bool sst_log = (turb_ != nullptr) ? turb_->config().sst_use_log_omega : true;
    const double* d_phi = (ns_ > 0) ? (d_U + static_cast<std::size_t>(5) * nc_) : nullptr;
    const double* d_tg = (turb_ != nullptr && ns_ > 0) ? turb_->d_grad_phi() : nullptr;
    mean_precond_.build_coupled(
        nv_, turb_kind, sa_neg, sa_ft2, sst_log, residual_.d_prim(), residual_.d_mu_mol(),
        residual_.d_mu_eff(), residual_.d_kappa_eff(), residual_.d_grad_visc(), d_phi, d_tg,
        residual_.d_dt(), ptc_scale, static_cast<int>(residual_.config().flux),
        residual_.config().enable_viscous, phys_diag, residual_.config().mrf);
    precond_ms_accum += elapsed_ms(t0);
  } else {
    // FullBlock: NV batched column perturbations on GPU
    for (int j = 0; j < nv_; ++j) {
      const double eps_j = cfg_.fd_eps * col_scale_[j];
      cuda_check(cudaMemcpy(d_U_probe_, d_U, static_cast<std::size_t>(n_dof_) * sizeof(double),
                            cudaMemcpyDeviceToDevice),
                 "copy U for FullBlock");
      k_perturb_single_var<<<grd_c, blk>>>(nc_, j, eps_j, d_U_probe_);
      eval_coupled_on_device(d_U_probe_, d_R_probe_, /*compute_dt=*/false, residual_ms_accum);
      k_fill_full_block_col<<<grd_c, blk>>>(nc_, nv_, j, 1.0 / eps_j, ptc_scale, dm.d_cell_vol,
                                            residual_.d_dt(), d_R0, d_R_probe_, d_full_blk_);
    }
    // Restore base primitives/eddy_visc inside residual_ for consistency
    residual_.prepare_primitives_and_gradients(d_U, /*force_visc_grad=*/ns_ > 0);
    if (turb_ != nullptr && ns_ > 0) {
      turb_->compute_eddy_viscosity(residual_.d_prim(), residual_.d_mu_mol(),
                                    residual_.d_grad_visc(),
                                    d_U + static_cast<std::size_t>(5) * nc_,
                                    residual_.d_mu_t_mut(), residual_.d_kappa_t_mut());
      residual_.update_effective_viscosity();
    }
    precond_ms_accum += elapsed_ms(t0);
  }
}

void CudaCoupledNewtonKrylovSolver::apply_precond_on_device(const double* d_r_hat, double* d_z_hat,
                                                            double& precond_ms_accum) {
  if (!cfg_.use_preconditioner) {
    cuda_check(cudaMemcpy(d_z_hat, d_r_hat, static_cast<std::size_t>(n_dof_) * sizeof(double),
                          cudaMemcpyDeviceToDevice),
               "identity precond");
    return;
  }
  const auto t0 = Clock::now();
  const int blk = 256;
  if (cfg_.precond_mode == CoupledPrecondKind::Decoupled) {
    k_unscale_mean_rhs<<<(5 * nc_ + blk - 1) / blk, blk>>>(nc_, d_r_hat, d_row_scale_,
                                                           d_cell_row_scale_, d_mean_rhs_);
    mean_precond_.apply(d_mean_rhs_, d_mean_out_);
    k_scale_decoupled_out<<<(nc_ + blk - 1) / blk, blk>>>(nc_, 0, d_mean_out_, d_r_hat,
                                                          d_turb_diag_, d_row_scale_,
                                                          d_cell_row_scale_, d_col_scale_, d_z_hat);
    if (ns_ > 0) {
      const auto& dm = residual_.device_mesh();
      const int n_colors = dm.n_line_colors;
      const int grd_c = (nc_ + blk - 1) / blk;
      cuda_check(cudaMemset(d_turb_x_, 0, static_cast<std::size_t>(ns_) * nc_ * sizeof(double)),
                 "zero turb_x");
      for (int s = 0; s < ns_; ++s) {
        const std::size_t off = static_cast<std::size_t>(s) * nc_;
        const std::size_t off_nz = static_cast<std::size_t>(s) * std::max(nnz_off_, 1);
        double* x_s = d_turb_x_ + off;
        for (int sweep = 0; sweep < 2; ++sweep) {
          for (int col = 0; col < n_colors; ++col) {
            const int cb = dm.h_color_ptr[col], ce = dm.h_color_ptr[col + 1];
            if (ce <= cb) continue;
            k_turb_line_sgs_color<<<(ce - cb + blk - 1) / blk, blk>>>(
                cb, ce, nc_, s, dm.d_color_lines, dm.d_line_ptr, dm.d_line_cells,
                dm.d_off_ptr, dm.d_off_nb, d_turb_diag_ + off, d_turb_lower_ + off,
                d_turb_upper_ + off, d_turb_off_ + off_nz, d_r_hat, d_row_scale_,
                d_cell_row_scale_, d_turb_work_, d_turb_work_ + nc_, x_s);
          }
          for (int col = n_colors - 1; col >= 0; --col) {
            const int cb = dm.h_color_ptr[col], ce = dm.h_color_ptr[col + 1];
            if (ce <= cb) continue;
            k_turb_line_sgs_color<<<(ce - cb + blk - 1) / blk, blk>>>(
                cb, ce, nc_, s, dm.d_color_lines, dm.d_line_ptr, dm.d_line_cells,
                dm.d_off_ptr, dm.d_off_nb, d_turb_diag_ + off, d_turb_lower_ + off,
                d_turb_upper_ + off, d_turb_off_ + off_nz, d_r_hat, d_row_scale_,
                d_cell_row_scale_, d_turb_work_, d_turb_work_ + nc_, x_s);
          }
        }
        k_scale_turb_out<<<grd_c, blk>>>(nc_, s, x_s, d_col_scale_, d_z_hat);
      }
    }
  } else if (cfg_.precond_mode == CoupledPrecondKind::CoupledLineSgs) {
    k_unscale_coupled_rhs<<<(n_dof_ + blk - 1) / blk, blk>>>(nc_, nv_, d_r_hat, d_row_scale_,
                                                             d_cell_row_scale_, d_mean_rhs_);
    mean_precond_.apply(d_mean_rhs_, d_mean_out_);
    k_scale_coupled_out<<<(n_dof_ + blk - 1) / blk, blk>>>(nc_, nv_, d_mean_out_, d_col_scale_,
                                                           d_z_hat);
  } else {
    k_apply_full_block<<<(nc_ + blk - 1) / blk, blk>>>(nc_, nv_, d_full_blk_, d_r_hat,
                                                       d_row_scale_, d_cell_row_scale_,
                                                       d_col_scale_, d_z_hat);
  }
  precond_ms_accum += elapsed_ms(t0);
}

void CudaCoupledNewtonKrylovSolver::matvec_on_device(const double* d_U, const double* d_R0,
                                                     const double* d_v_hat, double* d_y_hat,
                                                     double ptc_scale, double u_scaled_norm,
                                                     double& residual_ms_accum,
                                                     double& precond_ms_accum) {
  apply_precond_on_device(d_v_hat, d_z_hat_, precond_ms_accum);
  auto h = static_cast<cublasHandle_t>(cublas_handle_);
  double z_norm = 0.0;
  cublas_check(cublasDnrm2(h, n_dof_, d_z_hat_, 1, &z_norm), "matvec z_norm");
  if (z_norm < 1.0e-30) {
    cuda_check(cudaMemset(d_y_hat, 0, static_cast<std::size_t>(n_dof_) * sizeof(double)),
               "matvec zero");
    return;
  }
  const double eps = cfg_.fd_eps * std::sqrt(1.0 + u_scaled_norm) / z_norm;
  const int blk = 256;
  const int grd = (n_dof_ + blk - 1) / blk;
  k_perturb_state<<<grd, blk>>>(nc_, nv_, eps, d_U, d_z_hat_, d_col_scale_, d_U_probe_);
  eval_coupled_on_device(d_U_probe_, d_R_probe_, /*compute_dt=*/false, residual_ms_accum);
  k_matvec_finish<<<grd, blk>>>(nc_, nv_, 1.0 / eps, ptc_scale, residual_.device_mesh().d_cell_vol,
                                residual_.d_dt(), d_R0, d_R_probe_, d_z_hat_, d_col_scale_,
                                d_row_scale_, d_cell_row_scale_, d_y_hat);
}

int CudaCoupledNewtonKrylovSolver::solve_gmres_on_device(
    const double* d_U, const double* d_R0, const double* d_b_hat, double* d_x_hat,
    double ptc_scale, double u_scaled_norm, double& residual_ms_accum, double& precond_ms_accum,
    double& gmres_ms_accum, double& rel_res_out) {
  auto h = static_cast<cublasHandle_t>(cublas_handle_);
  const int m = std::max(1, cfg_.gmres_restart);
  const int max_it = std::max(1, cfg_.gmres_max_iter);
  rel_res_out = 1.0;

  cuda_check(cudaMemset(d_x_hat, 0, static_cast<std::size_t>(n_dof_) * sizeof(double)),
             "gmres zero x");

  double b_norm = 0.0;
  cublas_check(cublasDnrm2(h, n_dof_, d_b_hat, 1, &b_norm), "gmres b_norm");
  if (b_norm < 1.0e-30) {
    rel_res_out = 0.0;
    return 0;
  }

  // Initial residual r0 = b_hat (since x0 = 0)
  cuda_check(cudaMemcpy(d_V_, d_b_hat, static_cast<std::size_t>(n_dof_) * sizeof(double),
                        cudaMemcpyDeviceToDevice),
             "gmres init v0");

  std::vector<double> H(static_cast<std::size_t>(m + 1) * static_cast<std::size_t>(m), 0.0);
  std::vector<double> cs(static_cast<std::size_t>(m), 0.0);
  std::vector<double> sn(static_cast<std::size_t>(m), 0.0);
  std::vector<double> g(static_cast<std::size_t>(m + 1), 0.0);

  int total_mv = 0;
  double beta = b_norm;
  const double tol_abs = cfg_.gmres_tol * b_norm;

  while (total_mv < max_it && beta > tol_abs) {
    const auto tg0 = Clock::now();
    const double inv_beta = 1.0 / beta;
    cublas_check(cublasDscal(h, n_dof_, &inv_beta, d_V_, 1), "gmres scale v0");
    std::fill(g.begin(), g.end(), 0.0);
    g[0] = beta;
    gmres_ms_accum += elapsed_ms(tg0);

    int k_done = 0;
    for (int j = 0; j < m && total_mv < max_it; ++j) {
      const double* d_vj = d_V_ + static_cast<std::size_t>(j) * n_dof_;
      matvec_on_device(d_U, d_R0, d_vj, d_w_hat_, ptc_scale, u_scaled_norm, residual_ms_accum,
                       precond_ms_accum);
      ++total_mv;

      const auto tg1 = Clock::now();
      for (int i = 0; i <= j; ++i) {
        H[static_cast<std::size_t>(i) * m + j] = 0.0;
      }
      for (int pass = 0; pass < std::max(1, cfg_.gmres_reorth); ++pass) {
        for (int i = 0; i <= j; ++i) {
          const double* d_vi = d_V_ + static_cast<std::size_t>(i) * n_dof_;
          double hij = 0.0;
          cublas_check(cublasDdot(h, n_dof_, d_w_hat_, 1, d_vi, 1, &hij), "gmres MGS dot");
          H[static_cast<std::size_t>(i) * m + j] += hij;
          const double neg_hij = -hij;
          cublas_check(cublasDaxpy(h, n_dof_, &neg_hij, d_vi, 1, d_w_hat_, 1), "gmres MGS axpy");
        }
      }

      double h_next = 0.0;
      cublas_check(cublasDnrm2(h, n_dof_, d_w_hat_, 1, &h_next), "gmres w norm");
      if (!std::isfinite(h_next)) break;
      H[static_cast<std::size_t>(j + 1) * m + j] = h_next;

      if (h_next > 1.0e-30) {
        double* d_vnext = d_V_ + static_cast<std::size_t>(j + 1) * n_dof_;
        cuda_check(cudaMemcpy(d_vnext, d_w_hat_, static_cast<std::size_t>(n_dof_) * sizeof(double),
                              cudaMemcpyDeviceToDevice),
                   "gmres copy vnext");
        const double inv_h = 1.0 / h_next;
        cublas_check(cublasDscal(h, n_dof_, &inv_h, d_vnext, 1), "gmres scale vnext");
      }

      // Apply previous Givens rotations
      for (int i = 0; i < j; ++i) {
        const double temp = cs[i] * H[static_cast<std::size_t>(i) * m + j] +
                            sn[i] * H[static_cast<std::size_t>(i + 1) * m + j];
        H[static_cast<std::size_t>(i + 1) * m + j] =
            -sn[i] * H[static_cast<std::size_t>(i) * m + j] +
            cs[i] * H[static_cast<std::size_t>(i + 1) * m + j];
        H[static_cast<std::size_t>(i) * m + j] = temp;
      }

      const double a = H[static_cast<std::size_t>(j) * m + j];
      const double b = H[static_cast<std::size_t>(j + 1) * m + j];
      const double denom = std::hypot(a, b);
      if (denom > 1.0e-30) {
        cs[j] = a / denom;
        sn[j] = b / denom;
      } else {
        cs[j] = 1.0;
        sn[j] = 0.0;
      }
      H[static_cast<std::size_t>(j) * m + j] = cs[j] * a + sn[j] * b;
      H[static_cast<std::size_t>(j + 1) * m + j] = 0.0;

      const double g_next = -sn[j] * g[j];
      g[j] = cs[j] * g[j];
      g[j + 1] = g_next;

      k_done = j + 1;
      beta = std::abs(g[j + 1]);
      gmres_ms_accum += elapsed_ms(tg1);

      if (beta <= tol_abs || h_next <= 1.0e-30) break;
    }

    // Back-substitution for y_k
    const auto tg2 = Clock::now();
    std::vector<double> y(static_cast<std::size_t>(k_done), 0.0);
    for (int i = k_done - 1; i >= 0; --i) {
      double s = g[i];
      for (int j = i + 1; j < k_done; ++j) {
        s -= H[static_cast<std::size_t>(i) * m + j] * y[j];
      }
      const double diag = H[static_cast<std::size_t>(i) * m + i];
      y[i] = (std::abs(diag) > 1.0e-30) ? (s / diag) : 0.0;
    }

    // Form u_k = sum_{j=0}^{k_done-1} y[j] * V_j in d_w_hat_, then x_hat += P^{-1} u_k
    cuda_check(cudaMemset(d_w_hat_, 0, static_cast<std::size_t>(n_dof_) * sizeof(double)),
               "gmres zero y_vec");
    for (int j = 0; j < k_done; ++j) {
      const double* d_vj = d_V_ + static_cast<std::size_t>(j) * n_dof_;
      cublas_check(cublasDaxpy(h, n_dof_, &y[j], d_vj, 1, d_w_hat_, 1), "gmres combine V");
    }
    gmres_ms_accum += elapsed_ms(tg2);

    apply_precond_on_device(d_w_hat_, d_z_hat_, precond_ms_accum);
    const double one = 1.0;
    cublas_check(cublasDaxpy(h, n_dof_, &one, d_z_hat_, 1, d_x_hat, 1), "gmres update x_hat");

    if (beta <= tol_abs || total_mv >= max_it) break;

    // Restart: compute true residual r = b_hat - A x_hat
    // Note: matvec expects un-preconditioned v_hat, so compute A x_hat directly
    double x_norm = 0.0;
    cublas_check(cublasDnrm2(h, n_dof_, d_x_hat, 1, &x_norm), "gmres restart x_norm");
    if (x_norm > 1.0e-30) {
      const double eps = cfg_.fd_eps * std::sqrt(1.0 + u_scaled_norm) / x_norm;
      const int blk = 256;
      const int grd = (n_dof_ + blk - 1) / blk;
      k_perturb_state<<<grd, blk>>>(nc_, nv_, eps, d_U, d_x_hat, d_col_scale_, d_U_probe_);
      eval_coupled_on_device(d_U_probe_, d_R_probe_, /*compute_dt=*/false, residual_ms_accum);
      k_matvec_finish<<<grd, blk>>>(nc_, nv_, 1.0 / eps, ptc_scale,
                                    residual_.device_mesh().d_cell_vol, residual_.d_dt(), d_R0,
                                    d_R_probe_, d_x_hat, d_col_scale_, d_row_scale_,
                                    d_cell_row_scale_, d_w_hat_);
      cuda_check(cudaMemcpy(d_V_, d_b_hat, static_cast<std::size_t>(n_dof_) * sizeof(double),
                            cudaMemcpyDeviceToDevice),
                 "gmres restart b");
      const double neg_one = -1.0;
      cublas_check(cublasDaxpy(h, n_dof_, &neg_one, d_w_hat_, 1, d_V_, 1), "gmres restart r");
      cublas_check(cublasDnrm2(h, n_dof_, d_V_, 1, &beta), "gmres restart beta");
    } else {
      break;
    }
  }
  rel_res_out = (b_norm > 1.0e-30) ? (beta / b_norm) : 0.0;
  return total_mv;
}

bool CudaCoupledNewtonKrylovSolver::check_admissible_on_device(const double* d_U_base,
                                                               const double* d_U_cand) const {
  int h_ok = 1;
  cuda_check(cudaMemcpy(d_admissible_, &h_ok, sizeof(int), cudaMemcpyHostToDevice),
             "init admissible");
  const int blk = 256;
  k_check_admissible<<<(nc_ + blk - 1) / blk, blk>>>(
      nc_, nv_, residual_.config().gamma, cfg_.max_rel_change, cfg_.allow_negative_turb0,
      cfg_.allow_negative_turb1, d_U_base, d_U_cand, d_admissible_);
  cuda_check(cudaMemcpy(&h_ok, d_admissible_, sizeof(int), cudaMemcpyDeviceToHost),
             "read admissible");
  return h_ok != 0;
}

CoupledNkReport CudaCoupledNewtonKrylovSolver::solve(StateField& states, TurbField* turb,
                                                     const DualTimeState* dual_time) {
  const auto t_total = Clock::now();
  CoupledNkReport rep{};

  prepare_dual_time_on_device(dual_time);
  upload_coupled_state(states, turb, d_U_);
  eval_coupled_on_device(d_U_, d_R0_, /*compute_dt=*/true, rep.residual_ms);
  compute_scaling_on_device(d_U_);

  rep.initial_residual = scaled_norm_on_device(d_R0_);
  rep.final_residual = rep.initial_residual;
  double cfl = cfg_.cfl0;
  rep.final_cfl = cfl;

  if (rep.initial_residual <= cfg_.residual_tol) {
    rep.converged = true;
    dual_time_active_ = false;
    rep.total_ms = elapsed_ms(t_total);
    return rep;
  }

  auto h = static_cast<cublasHandle_t>(cublas_handle_);
  const int blk = 256;
  const int grd_dof = (n_dof_ + blk - 1) / blk;

  const double inv_sqrt_nc = 1.0 / std::sqrt(static_cast<double>(nc_));
  int consec_nonmonotone = 0;
  for (int step = 0; step < cfg_.max_steps; ++step) {
    // Refresh Chisholm-Zingg scaling if turbulence amplitude shifts by >4x (e.g. ignition)
    if (ns_ > 0 && step > 0) {
      bool need_rescale = false;
      for (int m = 5; m < nv_; ++m) {
        double nrm = 0.0;
        cublas_check(cublasDnrm2(h, nc_, d_U_ + static_cast<std::size_t>(m) * nc_, 1, &nrm),
                     "rescale check");
        const double rms = std::max(nrm * inv_sqrt_nc, 1.0e-6);
        if (rms > 4.0 * col_scale_[m] || rms < 0.25 * col_scale_[m]) {
          need_rescale = true;
        }
      }
      if (need_rescale) {
        compute_scaling_on_device(d_U_);
      }
    }
    const double ptc_scale = residual_.config().cfl / std::max(cfl, 1.0e-12);

    build_precond_on_device(d_U_, d_R0_, cfl, rep.residual_ms, rep.precond_ms);

    k_make_rhs_and_uscaled<<<grd_dof, blk>>>(nc_, nv_, d_R0_, d_U_, d_row_scale_,
                                             d_cell_row_scale_, d_col_scale_,
                                             d_rhs_hat_, d_w_hat_);
    double u_scaled_norm = 0.0;
    cublas_check(cublasDnrm2(h, n_dof_, d_w_hat_, 1, &u_scaled_norm), "u_scaled_norm");

    double gmres_rel = 1.0;
    const int mv = solve_gmres_on_device(d_U_, d_R0_, d_rhs_hat_, d_x_hat_, ptc_scale,
                                         u_scaled_norm, rep.residual_ms, rep.precond_ms,
                                         rep.gmres_ms, gmres_rel);
    const bool gmres_conv = (gmres_rel <= cfg_.gmres_tol * 1.0001);
    rep.total_matvecs += mv;

    k_scale_du<<<grd_dof, blk>>>(nc_, nv_, d_x_hat_, d_col_scale_, d_du_);

    // Constrained PTC line search (reject severely unconverged Krylov steps to prevent state drift)
    const double cur_norm = scaled_norm_on_device(d_R0_);
    const bool allow_nonmonotone = gmres_conv && (cfg_.ptc_nonmonotone_ratio > 1.0);
    bool accepted = false;
    bool strict_decrease = false;
    bool has_ptc_adm = false;
    double ptc_alpha = 0.0;
    double ptc_norm = 1.0e300;
    double alpha = 1.0;
    double cand_norm = cur_norm;
    if (gmres_rel <= 0.25) {
      for (int ls = 0; ls < cfg_.max_line_search; ++ls) {
        // In PTC, do not backtrack to tiny alpha (< 0.25) chasing negligible strict decrease
        // when the full step (alpha=1) was already admissible within a mild bounded increase.
        if (has_ptc_adm && ptc_alpha >= 0.999 && ptc_norm <= 1.15 * cur_norm && alpha < 0.25) {
          break;
        }
        k_trial_update<<<grd_dof, blk>>>(nc_, nv_, alpha, cfg_.allow_negative_turb0,
                                         d_U_, d_du_, d_U_cand_);
        if (check_admissible_on_device(d_U_, d_U_cand_)) {
          eval_coupled_on_device(d_U_cand_, d_R_cand_, /*compute_dt=*/true, rep.residual_ms);
          cand_norm = scaled_norm_on_device(d_R_cand_);
          if (std::isfinite(cand_norm)) {
            if (cand_norm < cur_norm) {
              accepted = true;
              strict_decrease = true;
              break;
            }
            // Record the LARGEST admissible alpha within bounded non-monotone PTC tolerance
            if (!has_ptc_adm && allow_nonmonotone &&
                cand_norm <= cfg_.ptc_nonmonotone_ratio * cur_norm) {
              has_ptc_adm = true;
              ptc_alpha = alpha;
              ptc_norm = cand_norm;
            }
          }
        }
        alpha *= 0.5;
        ++rep.total_backtracks;
      }
    }

    if (!accepted && has_ptc_adm) {
      alpha = ptc_alpha;
      k_trial_update<<<grd_dof, blk>>>(nc_, nv_, alpha, cfg_.allow_negative_turb0,
                                       d_U_, d_du_, d_U_cand_);
      eval_coupled_on_device(d_U_cand_, d_R_cand_, /*compute_dt=*/true, rep.residual_ms);
      cand_norm = scaled_norm_on_device(d_R_cand_);
      accepted = std::isfinite(cand_norm);
    }

    if (cfg_.trace) {
      std::cerr << "  [GPU-NK] step=" << step << " cfl=" << cfl << " mv=" << mv
                << " rlin=" << gmres_rel << " cur=" << cur_norm
                << " cand=" << (accepted ? cand_norm : ptc_norm) << " alpha=" << alpha
                << " strict=" << strict_decrease << " acc=" << accepted << "\n";
    }
    if (accepted) {
      std::swap(d_U_, d_U_cand_);
      std::swap(d_R0_, d_R_cand_);
      ++rep.steps;
      rep.final_residual = cand_norm;
      consec_nonmonotone = strict_decrease ? 0 : (consec_nonmonotone + 1);

      if (strict_decrease && alpha >= 0.999 && gmres_conv &&
          mv <= (cfg_.gmres_max_iter * 2) / 3) {
        cfl = std::min(cfl * cfg_.cfl_growth, cfg_.cfl_max);
      } else if (!strict_decrease && alpha >= 0.999 && gmres_conv &&
                 mv <= std::max(4, cfg_.gmres_max_iter / 4) && cand_norm <= 1.05 * cur_norm) {
        // Advance CFL during easy bounded PTC transients (e.g., wake/turbulence front marching)
        cfl = std::min(cfl * cfg_.cfl_growth, cfg_.cfl_max);
      } else if (alpha < 0.25 || !gmres_conv) {
        cfl = std::max(cfl * cfg_.cfl_shrink, cfg_.cfl_min);
      }
      rep.final_cfl = cfl;

      const double rel_tol =
          (cfg_.inner_rel_tol > 0.0) ? cfg_.inner_rel_tol : cfg_.residual_tol;
      if (rep.final_residual <= cfg_.residual_tol ||
          rep.final_residual <= rel_tol * rep.initial_residual) {
        rep.converged = true;
        break;
      }
    } else {
      consec_nonmonotone = 0;
      cfl = std::max(cfl * cfg_.cfl_shrink, cfg_.cfl_min);
      rep.final_cfl = cfl;
      // Restore base primitives/eddy_visc inside residual_
      eval_coupled_on_device(d_U_, d_R0_, /*compute_dt=*/true, rep.residual_ms);
      if (cfl <= cfg_.cfl_min * (1.0 + 1.0e-12)) {
        rep.aborted = true;
        break;
      }
    }
  }

  cuda_check(cudaDeviceSynchronize(), "coupled solve final sync");
  download_coupled_state(d_U_, states, turb);
  dual_time_active_ = false;
  rep.total_ms = elapsed_ms(t_total);
  return rep;
}

}  // namespace rans::cuda
