// ============================================================================
// ① 役割 (Role):
//    EquationSystem による4項・境界条件の検証および残差一括評価の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - EquationSystem::validate_mesh(), EquationSystem::evaluate()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - docs/refactoring_implementation_plan.md Review Focus #2, Task 3
// ============================================================================
#include "rans/solver/equation_system.hpp"

#include <atomic>
#include <span>

#include "rans/core/parallel_for.hpp"
#include "rans/core/profiler.hpp"

namespace rans {

namespace {

// セル残差の有限性チェック。セル別の書き込みはなく、例外発生時に最小セルインデックス
// のものだけを後で再送出する（直列版の先頭失敗セルと同じ意味論を維持）。
struct FiniteCheck {
  std::atomic<long long> min_bad = std::atomic<long long>{-1};
  void check(const ResidualWorkspace& ws, long long c) {
    try {
      check_finite_flux(ws.residual[static_cast<std::size_t>(c)], c);
    } catch (...) {
      // 最小セルインデックスの失敗を保持する
      long long cur = min_bad.load();
      while (cur < 0 || c < cur) {
        if (min_bad.compare_exchange_weak(cur, c)) return;
      }
    }
  }
};

}  // namespace

EquationSystem::EquationSystem(std::unique_ptr<InviscidTerm> inviscid,
                               std::unique_ptr<ViscousTerm> viscous,
                               std::unique_ptr<SourceTerm> source,
                               BoundarySet bcs,
                               std::unique_ptr<TimeTerm> time_term)
    : inviscid_(std::move(inviscid)),
      viscous_(std::move(viscous)),
      source_(std::move(source)),
      bcs_(std::move(bcs)),
      time_term_(std::move(time_term)) {
  if (!inviscid_ || !time_term_) {
    throw SolverError(ErrCode::InvalidParameter,
                      "EquationSystem requires non-null InviscidTerm and TimeTerm");
  }
}

void EquationSystem::validate_mesh(const Mesh& mesh) const {
  bcs_.validate_against_mesh(mesh);
}

void EquationSystem::evaluate(const Mesh& mesh, const IdealGas& gas,
                              const StateField& states, ResidualWorkspace& ws) {
  evaluate_impl(mesh, gas, states, ws, true);
}

void EquationSystem::evaluate_residual_only(const Mesh& mesh, const IdealGas& gas,
                                            const StateField& states,
                                            ResidualWorkspace& ws) {
  evaluate_impl(mesh, gas, states, ws, false);
}

void EquationSystem::evaluate_impl(const Mesh& mesh, const IdealGas& gas,
                                   const StateField& states, ResidualWorkspace& ws,
                                   bool include_time_term) {
  if (static_cast<long long>(states.size()) != mesh.n_cells) {
    throw SolverError(ErrCode::CountMismatch, "EquationSystem state count mismatch");
  }
  ws.resize(mesh.n_cells, static_cast<long long>(mesh.faces.size()));
  ws.clear();

  // セルの保存量→基本状態量の変換は 1 残差評価につきここ 1 回だけ行う。
  // 非粘性項・境界条件・粘性項は同じ prim_ を span で受け取る（docs/s5_perf_design.md §5 A3）。
  {
    ScopedPhaseTimer t("eq.to_primitive");
    gas.to_primitive_batch(states, prim_);
  }
  const std::span<const Primitive> prim{prim_};

  {
    ScopedPhaseTimer t("eq.inviscid");
    inviscid_->accumulate(mesh, gas, states, prim, ws);
  }
  {
    ScopedPhaseTimer t("eq.bc_inviscid");
    bcs_.apply_inviscid(mesh, gas, inviscid_->flux(), prim, states, ws);
  }

  if (viscous_) {
    ScopedPhaseTimer t("eq.viscous");
    viscous_->accumulate(mesh, gas, states, prim, bcs_, ws);
  }
  if (source_) {
    ScopedPhaseTimer t("eq.source");
    source_->accumulate(mesh, gas, states, ws);
  }
  if (include_time_term) {
    ScopedPhaseTimer t("eq.time_term");
    (void)time_term_->accumulate_rhs_and_diag(mesh, gas, states, ws);
  }

  // セル残差の有限性チェック（並列・失敗時は最小セルインデックスを再送出）。
  {
    ScopedPhaseTimer t("eq.finite_check");
    FiniteCheck fk;
    parallel_for(0, mesh.n_cells, [&](long long c) { fk.check(ws, c); });
    const long long bad = fk.min_bad.load();
    if (bad >= 0) {
      check_finite_flux(ws.residual[static_cast<std::size_t>(bad)], bad);
    }
  }
}

}  // namespace rans
