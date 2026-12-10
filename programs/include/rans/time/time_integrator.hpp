#pragma once
// ============================================================================
// ① 役割 (Role):
//    時間進行法（TimeIntegrator）の抽象 API、ステップ制御設定および実行結果構造体。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::StepControl, struct rans::StepStatus, struct rans::StepReport
//    - class rans::ResidualEvaluator (EquationSystem との疎結合インターフェース)
//    - class rans::TimeIntegrator: step()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.5
// ============================================================================
#include <string>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/mesh/mesh.hpp"

namespace rans {

struct StepControl {
  long long max_steps = 100000;
  double residual_tol = 1e-8;
  double t_final = 0.0;
  bool stop_on_t_final = false;
  long long report_every = 0;
  bool reset_integrator = true;
};

struct StepStatus {
  double dt_min = 0.0;
  double dt_max = 0.0;
  double residual_l2 = 0.0;
  double post_residual_l2 = -1.0;
  Flux5 boundary_integral{};
  double heat_integral = 0.0;
  double work_integral = 0.0;
  bool last_step_adjusted = false;
  bool local_time = false;
  bool aborted = false;
  long long abort_cell = -1;
  std::string abort_detail;
};

struct StepReport {
  long long steps = 0;
  double dt_min = 0.0;
  double dt_max = 0.0;
  double last_dt = 0.0;
  double final_time = 0.0;
  double initial_residual_l2 = 0.0;
  double final_residual_l2 = 0.0;
  Flux5 boundary_integral{};
  double heat_integral = 0.0;
  double work_integral = 0.0;
  bool last_step_adjusted = false;
  bool local_time = false;
  bool converged = false;
  bool aborted = false;
  long long abort_step = -1;
  long long abort_cell = -1;
  std::string abort_detail;
};

class ResidualEvaluator {
 public:
  virtual ~ResidualEvaluator() = default;
  virtual void evaluate(const Mesh& mesh, const IdealGas& gas,
                        const StateField& states, ResidualWorkspace& ws) = 0;
  // Evaluates spatial residual only (skips TimeTerm dt/diag computation).
  // Used by matrix-free Jacobian directional derivatives where ws.cell_dt is unused.
  virtual void evaluate_residual_only(const Mesh& mesh, const IdealGas& gas,
                                      const StateField& states, ResidualWorkspace& ws) {
    evaluate(mesh, gas, states, ws);
  }
  virtual bool is_local_time() const = 0;
  virtual const std::vector<double>* cell_mu_eff() const { return nullptr; }
  virtual const std::vector<double>* cell_kappa_eff() const { return nullptr; }
};

class TimeIntegrator {
 public:
  virtual ~TimeIntegrator() = default;
  virtual void begin_run() {}
  virtual void set_max_dt_clip(double /*dt_clip*/) {}
  virtual StepStatus step(const Mesh& mesh, const IdealGas& gas,
                          ResidualEvaluator& eq, StateField& states,
                          ResidualWorkspace& ws) = 0;
};

void validate_step_control(const StepControl& control);

}  // namespace rans
