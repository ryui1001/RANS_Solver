#pragma once
// ============================================================================
// ① 役割 (Role):
//    EquationSystem と TimeIntegrator を結合して時間進行・定常収束を実行するソルバ部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::Solver: run(StateField&, StepControl) -> StepReport
//    - evaluate_residual_l2(): 状態を進めずに生残差 ||R||_2 を評価（連成診断専用）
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

  // 現在の状態に対する生残差 ||R||_2 を、状態を進めずに評価する（連成診断専用）。
  // 副作用として ws_ と ViscousTerm の μ_t / κ_t が評価時点の値で更新される。
  // 収束判定には使わず、診断フラグで有効化したときだけ呼ぶ（既定経路の値は不変）。
  double evaluate_residual_l2(const StateField& states);

  const ResidualWorkspace& workspace() const { return ws_; }
  const EquationSystem& equation() const { return eq_; }
  const IdealGas& gas() const { return gas_; }
  const Mesh& mesh() const { return mesh_; }

 private:
  const Mesh& mesh_;
  IdealGas gas_;
  EquationSystem eq_;
  std::unique_ptr<TimeIntegrator> integrator_;
  ResidualWorkspace ws_;
};

}  // namespace rans
