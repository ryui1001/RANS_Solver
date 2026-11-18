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
};

struct StepStatus {
  double dt_min = 0.0;
  double dt_max = 0.0;
  double residual_l2 = 0.0;
  bool local_time = false;
  bool aborted = false;
  long long abort_cell = -1;
  std::string abort_detail;
};

struct StepReport {
  long long steps = 0;
  double dt_min = 0.0;
  double dt_max = 0.0;
  double final_time = 0.0;
  double initial_residual_l2 = 0.0;
  double final_residual_l2 = 0.0;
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
  virtual bool is_local_time() const = 0;
};

class TimeIntegrator {
 public:
  virtual ~TimeIntegrator() = default;
  virtual StepStatus step(const Mesh& mesh, const IdealGas& gas,
                          ResidualEvaluator& eq, StateField& states,
                          ResidualWorkspace& ws) = 0;
};

void validate_step_control(const StepControl& control);

}  // namespace rans
