// ============================================================================
// ① 役割 (Role):
//    CudaNewtonKrylovSolver の実装。cuBLAS を用いた完全 GPU 常駐の右前処理付き
//    GMRES(m) と JFNK 方向微分・PTC 時間進行・バックトラックラインサーチを実行する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CudaNewtonKrylovSolver::run(StateField& states)
//    - 線形系: (V/dt_ptc + J) ΔU = -R(U), J v ≈ (R(U + ε v) - R(U)) / ε
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include "rans/cuda/cuda_newton_krylov.hpp"

#include <cublas_v2.h>
#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <string>
#include <vector>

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

inline void check_cublas(cublasStatus_t st, const char* what) {
  if (st != CUBLAS_STATUS_SUCCESS) {
    throw SolverError(ErrCode::InvalidParameter,
                      std::string("cuBLAS error in ") + what + " (status=" + std::to_string(st) + ")");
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

inline double elapsed_ms(std::chrono::steady_clock::time_point t0) {
  return 1000.0 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

__global__ void k_row_weight(int nc, double sign, bool divide,
                             const double* __restrict__ inv_vol,
                             const double* __restrict__ in, double* __restrict__ out) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double rw = sqrt(inv_vol[c]);
  const double fac = divide ? (sign / fmax(rw, 1e-30)) : (sign * rw);
  for (int m = 0; m < 5; ++m) {
    const int idx = m * nc + c;
    out[idx] = fac * in[idx];
  }
}

__global__ void k_axpby(int n, double a, const double* __restrict__ x, double b,
                        const double* __restrict__ y, double* __restrict__ out) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) out[i] = a * x[i] + b * y[i];
}

__global__ void k_jfnk_combine(int nc, double inv_eps, double ptc_scale,
                               const double* __restrict__ vol,
                               const double* __restrict__ inv_vol,
                               const double* __restrict__ dt,
                               const double* __restrict__ v, const double* __restrict__ R0,
                               const double* __restrict__ Rp, double* __restrict__ out) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double rw = sqrt(inv_vol[c]);
  const double diag = ptc_scale * vol[c] / fmax(dt[c], 1e-30);
  for (int m = 0; m < 5; ++m) {
    const int idx = m * nc + c;
    out[idx] = rw * (diag * v[idx] + inv_eps * (Rp[idx] - R0[idx]));
  }
}

__global__ void k_check_admissible(int nc, double gamma, const double* __restrict__ U,
                                   int* __restrict__ bad_flag) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double rho = U[0 * nc + c];
  const double u = U[1 * nc + c] / rho;
  const double v = U[2 * nc + c] / rho;
  const double w = U[3 * nc + c] / rho;
  const double p = (gamma - 1.0) * (U[4 * nc + c] - 0.5 * rho * (u * u + v * v + w * w));
  if (!(rho > 0.0) || !(p > 0.0) || !isfinite(rho) || !isfinite(p)) {
    atomicExch(bad_flag, 1);
  }
}

__global__ void k_weighted_res_sq(int nc, const double* __restrict__ R,
                                  const double* __restrict__ inv_vol, double* __restrict__ out) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double iv = inv_vol[c];
  double s = 0.0;
  for (int m = 0; m < 5; ++m) {
    const double r = R[m * nc + c];
    s += r * r;
  }
  out[c] = s * iv;  // vol * (r / vol)^2 = r^2 / vol
}

inline void givens(double a, double b, double& cs, double& sn) {
  const double r = std::hypot(a, b);
  if (r == 0.0) {
    cs = 1.0;
    sn = 0.0;
  } else {
    cs = a / r;
    sn = b / r;
  }
}

}  // namespace

CudaNewtonKrylovSolver::CudaNewtonKrylovSolver(CudaResidualEvaluator& residual,
                                               CudaLineSgsPreconditioner& precond,
                                               NewtonKrylovConfig cfg)
    : residual_(residual), precond_(precond), cfg_(cfg) {
  cublasHandle_t h = nullptr;
  check_cublas(cublasCreate(&h), "cublasCreate");
  cublas_handle_ = static_cast<void*>(h);
  allocate();
}

CudaNewtonKrylovSolver::~CudaNewtonKrylovSolver() {
  release();
  if (cublas_handle_) {
    cublasDestroy(static_cast<cublasHandle_t>(cublas_handle_));
    cublas_handle_ = nullptr;
  }
}

void CudaNewtonKrylovSolver::allocate() {
  n_unknowns_ = 5 * residual_.n_cells();
  basis_vecs_ = std::max(2, cfg_.gmres_restart) + 1;
  const std::size_t n = static_cast<std::size_t>(n_unknowns_);
  d_U_ = alloc_dev<double>(n);
  d_U_trial_ = alloc_dev<double>(n);
  d_R0_ = alloc_dev<double>(n);
  d_R_pert_ = alloc_dev<double>(n);
  d_rhs_ = alloc_dev<double>(n);
  d_du_ = alloc_dev<double>(n);
  d_z_ = alloc_dev<double>(n);
  d_w_ = alloc_dev<double>(n);
  d_V_ = alloc_dev<double>(static_cast<std::size_t>(basis_vecs_) * n);
}

void CudaNewtonKrylovSolver::release() noexcept {
  free_dev(d_U_);
  free_dev(d_U_trial_);
  free_dev(d_R0_);
  free_dev(d_R_pert_);
  free_dev(d_rhs_);
  free_dev(d_du_);
  free_dev(d_z_);
  free_dev(d_w_);
  free_dev(d_V_);
}

void CudaNewtonKrylovSolver::matvec_on_device(const double* d_U, const double* d_R0,
                                              const double* d_v, double* d_out, double ptc_scale,
                                              double& residual_ms_accum) {
  auto h = static_cast<cublasHandle_t>(cublas_handle_);
  const int nc = residual_.n_cells();
  // Component-wise max-norm scaling (matches CPU NewtonKrylovIntegrator::eval_j_dir)
  double amax = 0.0;
  for (int m = 0; m < 5; ++m) {
    int idx_u = 1, idx_v = 1;
    check_cublas(cublasIdamax(h, nc, d_U + static_cast<std::size_t>(m) * nc, 1, &idx_u), "idamax(U)");
    check_cublas(cublasIdamax(h, nc, d_v + static_cast<std::size_t>(m) * nc, 1, &idx_v), "idamax(v)");
    double u_val = 0.0, v_val = 0.0;
    check_cuda(cudaMemcpy(&u_val, d_U + static_cast<std::size_t>(m) * nc + (idx_u - 1),
                          sizeof(double), cudaMemcpyDeviceToHost),
               "copy u_max");
    check_cuda(cudaMemcpy(&v_val, d_v + static_cast<std::size_t>(m) * nc + (idx_v - 1),
                          sizeof(double), cudaMemcpyDeviceToHost),
               "copy v_max");
    const double sc = (std::fabs(u_val) > 0.0) ? std::fabs(u_val) : 1.0;
    amax = std::max(amax, std::fabs(v_val) / sc);
  }
  if (amax == 0.0) {
    check_cuda(cudaMemset(d_out, 0, static_cast<std::size_t>(n_unknowns_) * sizeof(double)), "zero");
    return;
  }
  const double eps = cfg_.fd_eps / amax;
  k_axpby<<<grid_for(n_unknowns_), kBlock>>>(n_unknowns_, 1.0, d_U, eps, d_v, d_U_trial_);

  const auto t0 = std::chrono::steady_clock::now();
  residual_.evaluate_on_device(d_U_trial_, d_R_pert_, false);
  k_jfnk_combine<<<grid_for(nc), kBlock>>>(nc, 1.0 / eps, ptc_scale, residual_.device_mesh().d_cell_vol,
                                           residual_.device_mesh().d_cell_inv_vol,
                                           residual_.d_dt(), d_v, d_R0, d_R_pert_, d_out);
  check_cuda(cudaDeviceSynchronize(), "matvec sync");
  residual_ms_accum += elapsed_ms(t0);
}

int CudaNewtonKrylovSolver::solve_gmres_on_device(const double* d_U, const double* d_R0,
                                                  const double* d_b, double* d_x, double ptc_scale,
                                                  double& residual_ms_accum,
                                                  double& precond_ms_accum,
                                                  double& gmres_ms_accum) {
  auto h = static_cast<cublasHandle_t>(cublas_handle_);
  const int m = std::max(2, cfg_.gmres_restart);
  const int max_it = std::max(1, cfg_.gmres_max_iter);
  const int reorth = std::max(1, cfg_.gmres_reorth);
  const std::size_t n = static_cast<std::size_t>(n_unknowns_);

  check_cuda(cudaMemset(d_x, 0, n * sizeof(double)), "zero x");
  double beta0 = 0.0;
  check_cublas(cublasDnrm2(h, n_unknowns_, d_b, 1, &beta0), "dnrm2(b)");
  if (beta0 == 0.0) return 0;
  const double target = cfg_.gmres_tol * beta0;

  std::vector<double> H(static_cast<std::size_t>(m + 1) * static_cast<std::size_t>(m), 0.0);
  std::vector<double> cs(static_cast<std::size_t>(m), 0.0), sn(static_cast<std::size_t>(m), 0.0);
  std::vector<double> g(static_cast<std::size_t>(m + 1), 0.0);
  std::vector<double> y(static_cast<std::size_t>(m), 0.0);

  int total_mv = 0;
  // Initial residual r = b (since x = 0)
  check_cuda(cudaMemcpy(d_w_, d_b, n * sizeof(double), cudaMemcpyDeviceToDevice), "copy b");
  double beta = beta0;

  while (total_mv < max_it && beta > target) {
    const double inv_beta = 1.0 / beta;
    check_cuda(cudaMemcpy(d_V_, d_w_, n * sizeof(double), cudaMemcpyDeviceToDevice), "copy v0");
    check_cublas(cublasDscal(h, n_unknowns_, &inv_beta, d_V_, 1), "dscal v0");
    std::fill(H.begin(), H.end(), 0.0);
    std::fill(g.begin(), g.end(), 0.0);
    g[0] = beta;

    int k_done = 0;
    for (int k = 0; k < m && total_mv < max_it; ++k) {
      double* vk = d_V_ + static_cast<std::size_t>(k) * n;
      const double* mv_in = vk;
      if (cfg_.use_preconditioner) {
        const auto tp = std::chrono::steady_clock::now();
        // Unweight from W-space to physical residual space before M^{-1}
        k_row_weight<<<grid_for(residual_.n_cells()), kBlock>>>(
            residual_.n_cells(), 1.0, true, residual_.device_mesh().d_cell_inv_vol, vk, d_w_);
        precond_.apply(d_w_, d_z_);
        check_cuda(cudaDeviceSynchronize(), "precond sync");
        precond_ms_accum += elapsed_ms(tp);
        mv_in = d_z_;
      } else {
        k_row_weight<<<grid_for(residual_.n_cells()), kBlock>>>(
            residual_.n_cells(), 1.0, true, residual_.device_mesh().d_cell_inv_vol, vk, d_z_);
        mv_in = d_z_;
      }
      matvec_on_device(d_U, d_R0, mv_in, d_w_, ptc_scale, residual_ms_accum);
      ++total_mv;

      const auto tg = std::chrono::steady_clock::now();
      for (int pass = 0; pass < reorth; ++pass) {
        for (int i = 0; i <= k; ++i) {
          double* vi = d_V_ + static_cast<std::size_t>(i) * n;
          double hij = 0.0;
          check_cublas(cublasDdot(h, n_unknowns_, d_w_, 1, vi, 1, &hij), "ddot MGS");
          H[static_cast<std::size_t>(i) * static_cast<std::size_t>(m) + static_cast<std::size_t>(k)] += hij;
          const double neg_hij = -hij;
          check_cublas(cublasDaxpy(h, n_unknowns_, &neg_hij, vi, 1, d_w_, 1), "daxpy MGS");
        }
      }
      double hn = 0.0;
      check_cublas(cublasDnrm2(h, n_unknowns_, d_w_, 1, &hn), "dnrm2(w)");
      H[static_cast<std::size_t>(k + 1) * static_cast<std::size_t>(m) + static_cast<std::size_t>(k)] = hn;
      if (hn > 0.0) {
        double* vnext = d_V_ + static_cast<std::size_t>(k + 1) * n;
        const double inv_hn = 1.0 / hn;
        check_cuda(cudaMemcpy(vnext, d_w_, n * sizeof(double), cudaMemcpyDeviceToDevice), "copy vk+1");
        check_cublas(cublasDscal(h, n_unknowns_, &inv_hn, vnext, 1), "dscal vk+1");
      }

      for (int i = 0; i < k; ++i) {
        const double h1 = H[static_cast<std::size_t>(i) * static_cast<std::size_t>(m) + static_cast<std::size_t>(k)];
        const double h2 = H[static_cast<std::size_t>(i + 1) * static_cast<std::size_t>(m) + static_cast<std::size_t>(k)];
        H[static_cast<std::size_t>(i) * static_cast<std::size_t>(m) + static_cast<std::size_t>(k)] =
            cs[static_cast<std::size_t>(i)] * h1 + sn[static_cast<std::size_t>(i)] * h2;
        H[static_cast<std::size_t>(i + 1) * static_cast<std::size_t>(m) + static_cast<std::size_t>(k)] =
            -sn[static_cast<std::size_t>(i)] * h1 + cs[static_cast<std::size_t>(i)] * h2;
      }
      givens(H[static_cast<std::size_t>(k) * static_cast<std::size_t>(m) + static_cast<std::size_t>(k)],
             H[static_cast<std::size_t>(k + 1) * static_cast<std::size_t>(m) + static_cast<std::size_t>(k)],
             cs[static_cast<std::size_t>(k)], sn[static_cast<std::size_t>(k)]);
      H[static_cast<std::size_t>(k) * static_cast<std::size_t>(m) + static_cast<std::size_t>(k)] =
          cs[static_cast<std::size_t>(k)] *
              H[static_cast<std::size_t>(k) * static_cast<std::size_t>(m) + static_cast<std::size_t>(k)] +
          sn[static_cast<std::size_t>(k)] *
              H[static_cast<std::size_t>(k + 1) * static_cast<std::size_t>(m) + static_cast<std::size_t>(k)];
      H[static_cast<std::size_t>(k + 1) * static_cast<std::size_t>(m) + static_cast<std::size_t>(k)] = 0.0;

      const double gk = g[static_cast<std::size_t>(k)];
      g[static_cast<std::size_t>(k)] = cs[static_cast<std::size_t>(k)] * gk;
      g[static_cast<std::size_t>(k + 1)] = -sn[static_cast<std::size_t>(k)] * gk;
      gmres_ms_accum += elapsed_ms(tg);

      k_done = k + 1;
      beta = std::fabs(g[static_cast<std::size_t>(k + 1)]);
      if (beta <= target || hn == 0.0) break;
    }

    // Back-substitution for y
    for (int i = k_done - 1; i >= 0; --i) {
      double s = g[static_cast<std::size_t>(i)];
      for (int j = i + 1; j < k_done; ++j) {
        s -= H[static_cast<std::size_t>(i) * static_cast<std::size_t>(m) + static_cast<std::size_t>(j)] *
             y[static_cast<std::size_t>(j)];
      }
      const double diag = H[static_cast<std::size_t>(i) * static_cast<std::size_t>(m) + static_cast<std::size_t>(i)];
      y[static_cast<std::size_t>(i)] = (std::fabs(diag) > 1e-30) ? (s / diag) : 0.0;
    }

    // Reconstruct update dx = M^{-1} (V * y) on GPU
    const auto tg2 = std::chrono::steady_clock::now();
    check_cuda(cudaMemset(d_w_, 0, n * sizeof(double)), "zero w");
    for (int i = 0; i < k_done; ++i) {
      const double yi = y[static_cast<std::size_t>(i)];
      check_cublas(cublasDaxpy(h, n_unknowns_, &yi, d_V_ + static_cast<std::size_t>(i) * n, 1, d_w_, 1),
                   "daxpy V*y");
    }
    gmres_ms_accum += elapsed_ms(tg2);

    if (cfg_.use_preconditioner) {
      const auto tp = std::chrono::steady_clock::now();
      k_row_weight<<<grid_for(residual_.n_cells()), kBlock>>>(
          residual_.n_cells(), 1.0, true, residual_.device_mesh().d_cell_inv_vol, d_w_, d_R_pert_);
      precond_.apply(d_R_pert_, d_z_);
      check_cuda(cudaDeviceSynchronize(), "precond final sync");
      precond_ms_accum += elapsed_ms(tp);
      const double one = 1.0;
      check_cublas(cublasDaxpy(h, n_unknowns_, &one, d_z_, 1, d_x, 1), "x += M^-1 W^-1 Vy");
    } else {
      k_row_weight<<<grid_for(residual_.n_cells()), kBlock>>>(
          residual_.n_cells(), 1.0, true, residual_.device_mesh().d_cell_inv_vol, d_w_, d_z_);
      const double one = 1.0;
      check_cublas(cublasDaxpy(h, n_unknowns_, &one, d_z_, 1, d_x, 1), "x += W^-1 Vy");
    }

    if (total_mv >= max_it || beta <= target) break;
    // Restart true residual r = b - A*x
    matvec_on_device(d_U, d_R0, d_x, d_w_, ptc_scale, residual_ms_accum);
    k_axpby<<<grid_for(n_unknowns_), kBlock>>>(n_unknowns_, 1.0, d_b, -1.0, d_w_, d_w_);
    check_cublas(cublasDnrm2(h, n_unknowns_, d_w_, 1, &beta), "dnrm2(r)");
  }
  return total_mv;
}

NewtonKrylovReport CudaNewtonKrylovSolver::run(StateField& states) {
  auto h = static_cast<cublasHandle_t>(cublas_handle_);
  const int nc = residual_.n_cells();
  int* d_bad = alloc_dev<int>(1);
  double* d_res_sq = alloc_dev<double>(static_cast<std::size_t>(nc));

  auto compute_res_l2 = [&](const double* d_R) -> double {
    k_weighted_res_sq<<<grid_for(nc), kBlock>>>(nc, d_R, residual_.device_mesh().d_cell_inv_vol, d_res_sq);
    double sum = 0.0;
    check_cublas(cublasDasum(h, nc, d_res_sq, 1, &sum), "dasum res_sq");
    return std::sqrt(sum);
  };

  NewtonKrylovReport rep;
  const auto t_total = std::chrono::steady_clock::now();

  // Single H2D upload at start of run()
  residual_.upload_state(states, d_U_);
  residual_.evaluate_on_device(d_U_, d_R0_, true);
  check_cuda(cudaDeviceSynchronize(), "init res sync");
  rep.initial_res_l2 = compute_res_l2(d_R0_);
  rep.final_res_l2 = rep.initial_res_l2;

  double cfl_cur = cfg_.ptc_cfl;
  for (int step = 0; step < cfg_.max_steps; ++step) {
    if (rep.final_res_l2 <= cfg_.residual_tol) {
      rep.converged = true;
      break;
    }
    const double ptc_scale = residual_.config().cfl / std::max(cfl_cur, 1e-6);

    if (cfg_.use_preconditioner) {
      const auto tp = std::chrono::steady_clock::now();
      precond_.build(residual_.d_prim(), residual_.d_mu_eff(), residual_.d_kappa_eff(),
                     residual_.d_dt(), ptc_scale, static_cast<int>(residual_.config().flux),
                     residual_.config().enable_viscous, 0.0, residual_.config().mrf);
      check_cuda(cudaDeviceSynchronize(), "precond build sync");
      rep.precond_ms += elapsed_ms(tp);
    }

    k_row_weight<<<grid_for(nc), kBlock>>>(nc, -1.0, false, residual_.device_mesh().d_cell_inv_vol,
                                           d_R0_, d_rhs_);
    const int mv = solve_gmres_on_device(d_U_, d_R0_, d_rhs_, d_du_, ptc_scale,
                                         rep.residual_ms, rep.precond_ms, rep.gmres_ms);
    rep.total_matvecs += mv;

    // Backtracking line search completely on GPU (Armijo monotone decrease)
    double alpha = 1.0;
    bool accepted = false;
    for (int ls = 0; ls < 12; ++ls) {
      k_axpby<<<grid_for(n_unknowns_), kBlock>>>(n_unknowns_, 1.0, d_U_, alpha, d_du_, d_U_trial_);
      check_cuda(cudaMemset(d_bad, 0, sizeof(int)), "zero bad");
      k_check_admissible<<<grid_for(nc), kBlock>>>(nc, residual_.config().gamma, d_U_trial_, d_bad);
      int bad = 0;
      check_cuda(cudaMemcpy(&bad, d_bad, sizeof(int), cudaMemcpyDeviceToHost), "copy bad");
      if (bad == 0) {
        const auto tr = std::chrono::steady_clock::now();
        residual_.evaluate_on_device(d_U_trial_, d_R_pert_, true);
        check_cuda(cudaDeviceSynchronize(), "ls res sync");
        rep.residual_ms += elapsed_ms(tr);
        const double trial_l2 = compute_res_l2(d_R_pert_);
        if (std::isfinite(trial_l2) && trial_l2 <= (1.0 - 1e-4 * alpha) * rep.final_res_l2) {
          std::swap(d_U_, d_U_trial_);
          std::swap(d_R0_, d_R_pert_);
          const double ratio = (rep.final_res_l2 > 0.0) ? (trial_l2 / rep.final_res_l2) : 1.0;
          rep.final_res_l2 = trial_l2;
          if (ratio < 0.95) cfl_cur = std::min(cfl_cur * 2.0, 1e8);
          else cfl_cur = std::min(cfl_cur * 1.2, 1e8);
          accepted = true;
          break;
        }
      }
      alpha *= 0.5;
    }
    ++rep.steps;
    if (!accepted) {
      // If low-CFL PTC step was not a descent direction for ||R||_2, jump toward Newton regime
      // (matches CPU NewtonKrylovIntegrator slope >= 0 cfl_override behavior).
      cfl_cur = (cfl_cur < 1e6) ? std::min(cfl_cur * 20.0, 1e8) : std::max(cfl_cur * 0.5, 1.0);
    }
  }

  // Single D2H download at end of run()
  residual_.download_state(d_U_, states);
  rep.total_ms = elapsed_ms(t_total);
  free_dev(d_bad);
  free_dev(d_res_sq);
  return rep;
}

}  // namespace rans::cuda
