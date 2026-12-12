// ============================================================================
// ① 役割 (Role):
//    CudaCoupledNewtonKrylovSolver の前処理適用（Decoupled / CoupledLineSgs /
//    FullBlock）およびスケーリング変換カーネルを実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CudaCoupledNewtonKrylovSolver::apply_precond_on_device()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3, §5
// ============================================================================
#include "cuda_coupled_nk_common.cuh"

namespace rans::cuda {
using namespace detail;
namespace {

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

}  // namespace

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

}  // namespace rans::cuda
