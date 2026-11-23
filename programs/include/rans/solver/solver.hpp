#pragma once
// ============================================================================
// ① 役割 (Role):
//    EquationSystem と TimeIntegrator を結合して時間進行・定常収束を実行するソルバ部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::Solver: run(StateField&, StepControl) -> StepReport
//    - workspace(), equation(), gas()（外側連成の原始変数変換用・値は不変）
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §4.3, §7.1
//    - docs/refactoring_implementation_plan.md Task 3
// ============================================================================
#include <memory>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/time/time_integrator.hpp"

namespace rans {

class Solver {
 public:
  Solver(const Mesh& mesh, const IdealGas& gas, EquationSystem eq,
         std::unique_ptr<TimeIntegrator> integrator);

  StepReport run(StateField& states, const StepControl& control);

  const ResidualWorkspace& workspace() const { return ws_; }
  const EquationSystem& equation() const { return eq_; }
  const IdealGas& gas() const { return gas_; }

 private:
  const Mesh& mesh_;
  IdealGas gas_;
  EquationSystem eq_;
  std::unique_ptr<TimeIntegrator> integrator_;
  ResidualWorkspace ws_;
};

}  // namespace rans
