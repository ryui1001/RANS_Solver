// ============================================================================
// ① 役割 (Role):
//    CudaCoupledNewtonKrylovSolver の行列フリーヤコビアン積（Fréchet 微分）と
//    cuBLAS 右前処理リスタート GMRES(m) を実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CudaCoupledNewtonKrylovSolver::matvec_on_device()
//    - CudaCoupledNewtonKrylovSolver::solve_gmres_on_device()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3, §5
// ============================================================================
#include "cuda_coupled_nk_common.cuh"

namespace rans::cuda {
using namespace detail;
namespace {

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


}  // namespace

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

}  // namespace rans::cuda
