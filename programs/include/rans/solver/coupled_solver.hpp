#pragma once
// ============================================================================
// ① 役割 (Role):
//    平均流 Solver と乱流スカラー ScalarTransport を外側ループで往復させ、
//    収束判定と残差履歴を返す連成ソルバ部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::OuterControl: max_outer, transport_rel_tol,
//      transport_steps_per_outer
//    - struct rans::CoupledReport: mean_flow, transport_l2, outer_iterations,
//      converged
//    - class rans::CoupledSolver:
//      run(StateField&, TurbField&, const StepControl&, const OuterControl&)
//      -> CoupledReport
//    - 各外側反復: 平均流 run（μ_t は残差評価ごとに現在の ν̂ から再計算される
//      既存配線）→ 平均流を凍結して輸送 step × N → L2 を記録 →
//      mean_flow.converged && |L_k − L_{k−1}| / max(|L_1|, ε) < tol で収束。
//      ν̂ スカラー 0 本は層流パス（平均流 run のみ）。上限到達でも例外を投げず
//      converged=false と履歴を返す。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 4
//    - openspec/changes/s6-turbulence-2d/design.md D1 / D2
// ============================================================================
#include <vector>

#include "rans/solver/solver.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans {

struct OuterControl {
  int max_outer = 20;
  double transport_rel_tol = 1e-3;
  int transport_steps_per_outer = 20;
};

struct CoupledReport {
  StepReport mean_flow;
  std::vector<double> transport_l2;
  int outer_iterations = 0;
  bool converged = false;
};

class CoupledSolver {
 public:
  CoupledSolver(Solver& mean_flow, ScalarTransport& transport);

  CoupledReport run(StateField& states, TurbField& field,
                    const StepControl& mean_ctrl, const OuterControl& outer);

 private:
  Solver& mean_flow_;
  ScalarTransport& transport_;
  // 1 外側反復で 1 回だけ作り、輸送 step と残差評価で同じ値を使う。
  std::vector<Primitive> prim_;
};

}  // namespace rans
