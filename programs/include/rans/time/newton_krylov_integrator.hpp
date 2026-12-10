#pragma once
// ============================================================================
// ① 役割 (Role):
//    Matrix-free Newton-Krylov 陰的時間進行部品（PTC + SER + Eisenstat-Walker + 線探索）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::NewtonKrylovConfig
//    - class rans::NewtonKrylovIntegrator : TimeIntegrator
//    - ser_next_cfl(), eisenstat_walker_eta()
//    - S(J + D_ptc) D_col P^{-1} y = -S R(Q), J v ≈ (R(Q + ε v) - R(Q)) / ε
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.5
// ============================================================================
#include <memory>
#include <vector>

#include "rans/time/gmres_solver.hpp"
#include "rans/time/newton_preconditioner.hpp"
#include "rans/time/time_integrator.hpp"

namespace rans {

struct NewtonKrylovConfig {
  double ptc_cfl0 = 15.0;
  double ptc_fix = 0.0;
  double ser_power = 1.5;
  double ser_max_growth = 2.0;
  double cfl_max = 1e12;
  GmresConfig gmres{};
  // 既定 ON（2026-11-19 方針転換: 数値 PASS 優先・ビット一致契約解除）。
  // GMRES の dot/axpy を並列化する。丸め順が変わるため Arnoldi の収束経路が
  // 変わりうるが、Gate の相対許容差判定（1e-12 級）で PASS を担保する。
  // 無効化: perf_bench では RANS_GMRES_PARALLEL=0。
  bool gmres_parallel = true;
  // 既定 ON（2026-11-19）。LineSgsPreconditioner の build（列組立・Block-Thomas
  // 分解）と streamwise でない apply の列求解を列単位並列化する。列間独立・
  // 列内演算順不変なので ON/OFF でビット一致。streamwise（既定）の x 方向
  // Line-GS は列が結合するため逐次のまま（B3 却下実測: バリアオーバーヘッド勝り）。
  bool line_parallel = true;
  bool use_eisenstat_walker = true;
  int cd_mode = -1;  // -1: auto hybrid FD/CD, 0: FD only, 1: CD only
  double eps_rel_fd = 1e-7;
  double eps_rel_cd = 5e-6;
  int max_rejects = 8;
  int max_line_search = 12;
  bool trace = false;
};

double ser_next_cfl(double residual0, double norm, double prev_norm,
                    double cfl0, double last_alpha, double& damping,
                    double power = 1.5, double cfl_max = 1e12,
                    double prev_cfl = 0.0, double max_growth = 2.0);

double eisenstat_walker_eta(double norm, double prev_norm, double gamma = 0.9,
                            double alpha_ew = 1.5, double eta_min = 1e-4,
                            double eta_max = 0.02);

class NewtonKrylovIntegrator final : public TimeIntegrator {
 public:
  explicit NewtonKrylovIntegrator(
      NewtonKrylovConfig cfg = {},
      std::unique_ptr<NewtonPreconditioner> precond = nullptr);

  void begin_run() override;

  StepStatus step(const Mesh& mesh, const IdealGas& gas,
                  ResidualEvaluator& eq, StateField& states,
                  ResidualWorkspace& ws) override;

  const NewtonKrylovConfig& config() const { return cfg_; }
  int last_gmres_matvecs() const { return last_gmres_matvecs_; }
  // run 累計の GMRES matvec 数（restart スキャンなどの性能観測専用。数値経路不変）。
  long long total_gmres_matvecs() const { return total_gmres_matvecs_; }
  double last_linear_residual() const { return last_lin_res_; }
  double last_cfl_used() const { return prev_cfl_; }
  // S5.5 前処理スキャン観測（数値経路不変・begin_run でリセット）。
  int matvecs_max_step() const { return matvecs_max_step_; }
  double ew_eta_min() const { return ew_eta_min_; }
  double ew_eta_max() const { return ew_eta_max_; }
  double ew_eta_median() const;
  double precond_apply_s() const { return precond_apply_s_; }
  const NewtonPreconditioner* preconditioner() const { return precond_.get(); }

 private:
  NewtonKrylovConfig cfg_;
  std::unique_ptr<NewtonPreconditioner> precond_;
  GmresSolver gmres_;

  const Mesh* cached_mesh_ = nullptr;
  long long cached_cells_ = -1;
  double residual0_ = -1.0;
  double prev_norm_ = 0.0;
  double last_alpha_ = 1.0;
  double ser_damping_ = 1.0;
  double prev_cfl_ = 0.0;
  double last_lin_res_ = 0.0;
  int last_gmres_matvecs_ = 0;
  long long total_gmres_matvecs_ = 0;
  // S5.5 観測: run 中最大 matvec/step・EW eta 分布・前処理 apply 累計時間。
  int matvecs_max_step_ = 0;
  std::vector<double> ew_etas_;
  double ew_eta_min_ = 0.0;
  double ew_eta_max_ = 0.0;
  double precond_apply_s_ = 0.0;

  std::vector<Primitive> prim_;
  std::vector<double> row_w_, rbase_, b_, dx_, pv_, dxx_, jdx_, pre_scratch_, rp_, rm_;
  StateField trial_p_, trial_m_, best_states_;
  ResidualWorkspace probe_ws_;
};

}  // namespace rans
