#pragma once
// ============================================================================
// ① 役割 (Role):
//    平均流 Solver と乱流スカラー ScalarTransport を外側ループで往復させ、
//    収束判定と残差履歴を返す連成ソルバ部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::OuterControl: max_outer, transport_rel_tol,
//      transport_steps_per_outer, transport_spec, residual_probe
//    - struct rans::OuterResidualProbe: 平均流生残差 ||R||_2 の 3 時点記録
//    - struct rans::CoupledReport: mean_flow, transport_l2, outer_iterations,
//      converged, residual_probes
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
  // 輸送 step に渡す設定（既定は ScalarTransportSpec 既定の cfl=5.0）。
  ScalarTransportSpec transport_spec{};
  // true のとき各外側反復で平均流の生残差 ||R||_2 を 3 時点（平均流更新前／
  // 更新後・輸送更新前／輸送更新後）評価して CoupledReport に残す（診断専用）。
  // 状態を進めないため解は不変だが、残差評価 3 回ぶんの追加コストがかかる。
  bool residual_probe = false;
};

// 外側 1 反復における平均流生残差 ||R||_2 の 3 時点記録（外部照合 2026-11-25 §7）。
// before_mean[k] と after_transport[k-1] は同じ状態・同じ ν̂ を評価するので一致する。
struct OuterResidualProbe {
  int iteration = 0;
  double before_mean = 0.0;       // 平均流更新前（この反復の入口状態・ν̂ は前反復まで）
  double after_mean = 0.0;        // 平均流更新後・輸送更新前（ν̂ は同じ）
  double after_transport = 0.0;   // 輸送更新後（新しい ν̂ による μ_t で再評価）
};

struct CoupledReport {
  StepReport mean_flow;
  std::vector<double> transport_l2;
  int outer_iterations = 0;
  bool converged = false;
  // OuterControl::residual_probe が true のときだけ outer_iterations 本埋まる。
  std::vector<OuterResidualProbe> residual_probes;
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
