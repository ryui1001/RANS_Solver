#pragma once
// ============================================================================
// ① 役割 (Role):
//    平均流 (5 変数) と乱流輸送 (0/1/2 変数: SA / SA-neg / SST k-ω / k-ln(ω)) を
//    NV = 5 / 6 / 7 の単一 GPU 常駐 SoA 状態ベクトルへ統合し、
//    Chisholm–Zingg スケーリング・cuBLAS 右前処理 GMRES(m)・
//    Decoupled (FP32 5x5 Line-SGS + GPU FD 乱流対角) / FullBlock (NVxNV 密ブロック) 前処理・
//    Ceze–Fidkowski Constrained PTC ラインサーチで完全 GPU 常駐求解する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - enum class rans::cuda::CoupledPrecondKind { Decoupled, FullBlock }
//    - struct rans::cuda::CoupledNkConfig / CoupledNkReport
//    - class rans::cuda::CudaCoupledNewtonKrylovSolver:
//      - evaluate_coupled(): ホスト入出力の連成残差評価（検証・ベンチ用）
//      - solve(): 完全 GPU 常駐の連成 JFNK 求解
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3, §5
// ============================================================================
#include <vector>

#include "rans/core/state.hpp"
#include "rans/cuda/cuda_line_sgs.hpp"
#include "rans/cuda/cuda_residual.hpp"
#include "rans/cuda/cuda_turb_transport.hpp"
#include "rans/time/dual_time.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans::cuda {

enum class CoupledPrecondKind : int {
  Decoupled = 0,
  FullBlock = 1,
  CoupledLineSgs = 2,
};

struct CoupledNkConfig {
  CoupledPrecondKind precond_mode = CoupledPrecondKind::Decoupled;
  double cfl0 = 10.0;
  double cfl_max = 1.0e8;
  double cfl_min = 0.1;
  double cfl_growth = 1.5;
  double cfl_shrink = 0.5;
  double max_rel_change = 0.25;
  double fd_eps = 1.0e-7;
  int max_steps = 40;
  double residual_tol = 1.0e-8;
  // Optional relative tolerance for dual-time inner iterations (<= 0 falls back to residual_tol).
  double inner_rel_tol = 0.0;
  int max_line_search = 10;
  double ptc_nonmonotone_ratio = 2.0;
  bool allow_negative_turb0 = false;
  bool allow_negative_turb1 = true;
  int gmres_restart = 40;
  int gmres_max_iter = 40;
  int gmres_reorth = 2;
  double gmres_tol = 1.0e-2;
  bool use_preconditioner = true;
  bool cell_row_scaling = true;
  bool trace = false;
};

struct CoupledNkReport {
  int steps = 0;
  int total_matvecs = 0;
  int total_backtracks = 0;
  double initial_residual = 0.0;
  double final_residual = 0.0;
  double final_cfl = 0.0;
  double total_ms = 0.0;
  double residual_ms = 0.0;
  double precond_ms = 0.0;
  double gmres_ms = 0.0;
  bool converged = false;
  bool aborted = false;
};

class CudaCoupledNewtonKrylovSolver {
 public:
  CudaCoupledNewtonKrylovSolver(CudaResidualEvaluator& residual,
                                CudaLineSgsPreconditioner& mean_precond,
                                CudaTurbTransport* turb = nullptr,
                                CoupledNkConfig cfg = {});
  ~CudaCoupledNewtonKrylovSolver();
  CudaCoupledNewtonKrylovSolver(const CudaCoupledNewtonKrylovSolver&) = delete;
  CudaCoupledNewtonKrylovSolver& operator=(const CudaCoupledNewtonKrylovSolver&) = delete;

  int n_vars() const { return nv_; }

  // Convenience host wrapper: evaluates strongly coupled mean + turbulence residuals on GPU.
  // turb_res_soa_out (if non-null) receives ns * nc entries in SoA order [s * nc + c].
  void evaluate_coupled(const StateField& states, const TurbField* turb,
                        std::vector<Flux5>& mean_res_out,
                        std::vector<double>* turb_res_soa_out = nullptr,
                        const DualTimeState* dual_time = nullptr);

  // Full GPU-resident coupled JFNK solve for NV = 5 / 6 / 7 (steady or BDF1/BDF2 dual-time).
  CoupledNkReport solve(StateField& states, TurbField* turb = nullptr,
                        const DualTimeState* dual_time = nullptr);

 private:
  void allocate();
  void release() noexcept;
  void prepare_dual_time_on_device(const DualTimeState* dual_time);

  void upload_coupled_state(const StateField& states, const TurbField* turb, double* d_U) const;
  void download_coupled_state(const double* d_U, StateField& states, TurbField* turb) const;

  void eval_coupled_on_device(const double* d_U, double* d_R, bool compute_dt,
                              double& residual_ms_accum);

  void compute_scaling_on_device(const double* d_U);
  double scaled_norm_on_device(const double* d_R) const;

  void build_precond_on_device(const double* d_U, const double* d_R0, double cfl_cur,
                               double& residual_ms_accum, double& precond_ms_accum);
  void apply_precond_on_device(const double* d_r_hat, double* d_z_hat, double& precond_ms_accum);

  void matvec_on_device(const double* d_U, const double* d_R0, const double* d_v_hat,
                        double* d_y_hat, double ptc_scale, double u_scaled_norm,
                        double& residual_ms_accum, double& precond_ms_accum);

  int solve_gmres_on_device(const double* d_U, const double* d_R0, const double* d_b_hat,
                            double* d_x_hat, double ptc_scale, double u_scaled_norm,
                            double& residual_ms_accum, double& precond_ms_accum,
                            double& gmres_ms_accum, double& rel_res_out);

  bool check_admissible_on_device(const double* d_U_base, const double* d_U_cand) const;

  CudaResidualEvaluator& residual_;
  CudaLineSgsPreconditioner& mean_precond_;
  CudaTurbTransport* turb_ = nullptr;
  CoupledNkConfig cfg_;
  void* cublas_handle_ = nullptr;

  int nc_ = 0;
  int ns_ = 0;
  int nv_ = 5;
  int n_dof_ = 0;
  int basis_vecs_ = 0;
  int nnz_off_ = 0;

  double col_scale_[7] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
  double row_scale_[7] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};

  // GPU-resident FP64 working buffers (SoA, n_dof_ = nv_ * nc_)
  double* d_U_ = nullptr;
  double* d_U_probe_ = nullptr;
  double* d_U_cand_ = nullptr;
  double* d_R0_ = nullptr;
  double* d_R_probe_ = nullptr;
  double* d_R_cand_ = nullptr;
  double* d_rhs_hat_ = nullptr;
  double* d_x_hat_ = nullptr;
  double* d_du_ = nullptr;
  double* d_z_hat_ = nullptr;
  double* d_w_hat_ = nullptr;
  double* d_V_ = nullptr;  // (restart + 1) * n_dof_

  // Preconditioner scratch buffers
  double* d_mean_rhs_ = nullptr;   // 5 * nc_
  double* d_mean_out_ = nullptr;   // 5 * nc_
  double* d_turb_diag_ = nullptr;  // ns_ * nc_ (Decoupled Line-SGS)
  double* d_turb_lower_ = nullptr; // ns_ * nc_
  double* d_turb_upper_ = nullptr; // ns_ * nc_
  double* d_turb_off_ = nullptr;   // ns_ * nnz_off_
  double* d_turb_x_ = nullptr;     // ns_ * nc_
  double* d_turb_work_ = nullptr;  // 2 * nc_ (Thomas c', d' scratch)
  double* d_full_blk_ = nullptr;   // nv_ * nv_ * nc_ (FullBlock)
  double* d_col_scale_ = nullptr;  // 7
  double* d_row_scale_ = nullptr;  // 7
  double* d_cell_row_scale_ = nullptr;  // nc_ (geometric/diagonal row equilibration S_r)
  double* d_norm_work_ = nullptr;       // 7 (per-var squared norm reduction)
  int* d_admissible_ = nullptr;    // 1

  // Dual-time stepping (BDF1 / BDF2) GPU-resident state (allocated lazily on first unsteady use)
  bool dual_time_active_ = false;
  bool dual_time_turb_density_weighted_ = false;
  double dual_time_alpha0_over_dt_ = 0.0;
  double* d_U_hist_n_ = nullptr;    // n_dof_
  double* d_U_hist_nm1_ = nullptr;  // n_dof_
  double* d_hist_src_ = nullptr;    // n_dof_
};

}  // namespace rans::cuda
