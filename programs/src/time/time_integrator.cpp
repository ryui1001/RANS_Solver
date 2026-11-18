// ============================================================================
// ① 役割 (Role):
//    StepControl 妥当性検査および時間積分インターフェース共通補助処理の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::validate_step_control()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §7.1
//    - docs/refactoring_implementation_plan.md Task 2
// ============================================================================
#include "rans/time/time_integrator.hpp"

#include <cmath>

namespace rans {

void validate_step_control(const StepControl& control) {
  if (control.max_steps < 0) {
    throw SolverError(ErrCode::InvalidParameter, "StepControl max_steps must be >= 0");
  }
  if (!std::isfinite(control.residual_tol) || control.residual_tol < 0.0) {
    throw SolverError(ErrCode::InvalidParameter, "StepControl residual_tol must be >= 0");
  }
  if (!std::isfinite(control.t_final) || control.t_final < 0.0) {
    throw SolverError(ErrCode::InvalidParameter, "StepControl t_final must be >= 0");
  }
}

}  // namespace rans
