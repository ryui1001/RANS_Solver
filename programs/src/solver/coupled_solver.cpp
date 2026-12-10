// ============================================================================
// ① 役割 (Role):
//    CoupledSolver の外側連成ループ実装。平均流 run と輸送 step の往復、
//    残差履歴の記録、上限到達時の正直な未収束報告を担う。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CoupledSolver::run(): 層流パスは Solver::run へ委譲して状態をビット一致で保つ。
//      乱流パスは各外側反復で平均流 run → prim 一括変換 → 輸送 step × N →
//      residual_l2 を記録し、平均流収束かつ
//      |L_k − L_{k−1}| / max(|L_1|, ε) < transport_rel_tol で収束とする。
//      μ_t の更新は書かない（ViscousTerm が注入済み乱流モデルを呼ぶ既存配線に任せる）。
//      residual_probe が true のとき、各反復で平均流生残差 ||R||_2 を
//      平均流更新前／更新後・輸送更新前／輸送更新後の 3 時点評価して
//      residual_probes に残す（状態を進めない評価なので解は不変）。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 4
//    - openspec/changes/s6-turbulence-2d/design.md D1 / D2
// ============================================================================
#include "rans/solver/coupled_solver.hpp"

#include <cmath>

#include "rans/core/profiler.hpp"
#include "rans/core/state.hpp"

namespace rans {
namespace {

// 初回残差が 0 でも 0 除算にならないための下限。
constexpr double kRelativeFloor = 1.0e-300;

}  // namespace

CoupledSolver::CoupledSolver(Solver& mean_flow, ScalarTransport& transport)
    : mean_flow_(mean_flow), transport_(transport) {}

CoupledReport CoupledSolver::run(StateField& states, TurbField& field,
                                 const StepControl& mean_ctrl,
                                 const OuterControl& outer) {
  if (outer.max_outer < 1 || outer.transport_steps_per_outer < 1 ||
      !std::isfinite(outer.transport_rel_tol) || outer.transport_rel_tol <= 0.0) {
    throw SolverError(ErrCode::InvalidParameter, "CoupledSolver: 外側ループ設定が不正");
  }

  CoupledReport report;

  // 層流パス: 乱流場が無いときは平均流 run だけを行い、状態を一切触らない。
  if (field.n_scalars() == 0) {
    report.mean_flow = mean_flow_.run(states, mean_ctrl);
    report.converged = report.mean_flow.converged;
    return report;
  }

  const ViscousTerm* viscous = mean_flow_.equation().viscous();
  if (viscous == nullptr) {
    throw SolverError(ErrCode::InvalidParameter,
                      "CoupledSolver: 乱流連成には粘性項が必要");
  }
  const IdealGas& gas = mean_flow_.gas();
  const ScalarTransportSpec& transport_spec = outer.transport_spec;

  double reference_l2 = 0.0;
  double previous_l2 = 0.0;
  for (int iteration = 1; iteration <= outer.max_outer; ++iteration) {
    // 平均流の残差評価ごとに注入済み乱流モデルが現在の ν̂ を読むため、
    // μ_t をここで更新する必要はない。
    OuterResidualProbe probe;
    probe.iteration = iteration;
    if (outer.residual_probe) {
      probe.before_mean = mean_flow_.evaluate_residual_l2(states);
    }
    {
      ScopedPhaseTimer t("coupled.mean_flow");
      report.mean_flow = mean_flow_.run(states, mean_ctrl);
    }
    if (outer.residual_probe) {
      probe.after_mean = mean_flow_.evaluate_residual_l2(states);
    }

    // 輸送は平均流凍結。mu_mol と 3D 速度勾配バンクは外側反復ごとに 1 回だけ同期して共有する。
    const std::vector<double>& mu_mol = viscous->mu_mol();
    gas.to_primitive_batch(states, prim_);
    const GradientBank& shared_grad = viscous->update_gradients(mean_flow_.mesh(), prim_);
    transport_.set_shared_gradients(&shared_grad);
    {
      ScopedPhaseTimer t("coupled.turb_transport");
      for (int step = 0; step < outer.transport_steps_per_outer; ++step) {
        transport_.step(field, prim_, mu_mol, transport_spec);
      }
    }
    if (outer.residual_probe) {
      // 新しい ν̂ に対する μ_t で平均流残差を評価し直す（evaluate は μ_t を再計算する）。
      probe.after_transport = mean_flow_.evaluate_residual_l2(states);
      report.residual_probes.push_back(probe);
    }

    const std::vector<double> current = transport_.residual_l2(field, prim_, mu_mol);
    transport_.set_shared_gradients(nullptr);
    // 1 スカラー（SA）は current[0] とビット一致、2 スカラー（SST）はユークリッド合成。
    double current_l2 = 0.0;
    if (current.size() == 1) {
      current_l2 = current[0];
    } else {
      double sq = 0.0;
      for (double v : current) sq += v * v;
      current_l2 = std::sqrt(sq);
    }
    report.transport_l2.push_back(current_l2);
    report.outer_iterations = iteration;

    if (iteration == 1) {
      reference_l2 = current_l2;
    } else if (report.mean_flow.converged) {
      const double relative_change =
          std::abs(current_l2 - previous_l2) /
          std::fmax(std::abs(reference_l2), kRelativeFloor);
      if (relative_change < outer.transport_rel_tol) {
        report.converged = true;
        break;
      }
    }
    previous_l2 = current_l2;
  }

  // max_outer 到達時は例外を投げず、履歴と converged=false をそのまま返す。
  return report;
}

}  // namespace rans
