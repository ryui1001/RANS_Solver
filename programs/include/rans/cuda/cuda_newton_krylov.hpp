#pragma once
// ============================================================================
// ① 役割 (Role):
//    Newton–Krylov 内側ループ全体（JFNK 方向微分・cuBLAS GMRES(m)・FP32 Line-SGS 前処理・
//    PTC 対角項・バックトラックラインサーチ）を完全 GPU 常駐で実行するソルバ。
//    反復中の PCIe 転送はスカラーノルム・内積のみとし、配列転送をゼロ化する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::cuda::NewtonKrylovConfig: max_steps, gmres_restart, gmres_max_iter, gmres_tol, ptc_cfl 等
//    - struct rans::cuda::NewtonKrylovReport: steps, initial_res_l2, final_res_l2, total_matvecs, elapsed_ms
//    - class rans::cuda::CudaNewtonKrylovSolver::run(StateField& states)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include <cstddef>

#include "rans/core/state.hpp"
#include "rans/cuda/cuda_line_sgs.hpp"
#include "rans/cuda/cuda_residual.hpp"

namespace rans::cuda {

struct NewtonKrylovConfig {
  int max_steps = 10;
  int gmres_restart = 60;
  int gmres_max_iter = 60;
  int gmres_reorth = 2;
  double gmres_tol = 1e-2;
  double residual_tol = 1e-10;
  double ptc_cfl = 8.0;
  double fd_eps = 1e-7;
  bool use_preconditioner = true;
};

struct NewtonKrylovReport {
  int steps = 0;
  int total_matvecs = 0;
  double initial_res_l2 = 0.0;
  double final_res_l2 = 0.0;
  double total_ms = 0.0;
  double residual_ms = 0.0;
  double precond_ms = 0.0;
  double gmres_ms = 0.0;
  bool converged = false;
};

class CudaNewtonKrylovSolver {
 public:
  CudaNewtonKrylovSolver(CudaResidualEvaluator& residual,
                         CudaLineSgsPreconditioner& precond,
                         NewtonKrylovConfig cfg = {});
  ~CudaNewtonKrylovSolver();
  CudaNewtonKrylovSolver(const CudaNewtonKrylovSolver&) = delete;
  CudaNewtonKrylovSolver& operator=(const CudaNewtonKrylovSolver&) = delete;

  NewtonKrylovReport run(StateField& states);

 private:
  void allocate();
  void release() noexcept;

  // GPU-resident matrix-vector product: d_out = (V/dt_ptc)*d_v - J*d_v
  void matvec_on_device(const double* d_U, const double* d_R0, const double* d_v, double* d_out,
                        double ptc_scale, double& residual_ms_accum);

  // GPU-resident right-preconditioned GMRES(m) using cuBLAS
  int solve_gmres_on_device(const double* d_U, const double* d_R0, const double* d_b, double* d_x,
                            double ptc_scale, double& residual_ms_accum, double& precond_ms_accum,
                            double& gmres_ms_accum);

  CudaResidualEvaluator& residual_;
  CudaLineSgsPreconditioner& precond_;
  NewtonKrylovConfig cfg_;
  void* cublas_handle_ = nullptr;

  int n_unknowns_ = 0;
  int basis_vecs_ = 0;

  // GPU-resident FP64 buffers (5 * nc each)
  double* d_U_ = nullptr;
  double* d_U_trial_ = nullptr;
  double* d_R0_ = nullptr;
  double* d_R_pert_ = nullptr;
  double* d_rhs_ = nullptr;
  double* d_du_ = nullptr;
  double* d_z_ = nullptr;
  double* d_w_ = nullptr;
  double* d_V_ = nullptr;  // (restart + 1) * n_unknowns_
};

}  // namespace rans::cuda
