#pragma once
// ============================================================================
// ① 役割 (Role):
//    強安定性保存2次ルンゲクッタ法 (SSP-RK2 / Heun) 陽的時間積分部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::SspRk2Integrator : TimeIntegrator
//      Q^(1) = Q^n - (Δt/ΔV) R(Q^n)
//      Q^(n+1) = 1/2 Q^n + 1/2 (Q^(1) - (Δt/ΔV) R(Q^(1)))
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §5, §6.2, §7.1
//    - docs/refactoring_implementation_plan.md Task 2
// ============================================================================
#include "rans/time/time_integrator.hpp"

namespace rans {

class SspRk2Integrator final : public TimeIntegrator {
 public:
  explicit SspRk2Integrator(double max_dt_clip = 0.0);

  void set_max_dt_clip(double dt_clip) override { max_dt_clip_ = dt_clip; }

  StepStatus step(const Mesh& mesh, const IdealGas& gas,
                  ResidualEvaluator& eq, StateField& states,
                  ResidualWorkspace& ws) override;

 private:
  double max_dt_clip_ = 0.0;
  StateField u1_;
  StateField u2_;
};

}  // namespace rans
