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

#include <span>

namespace rans {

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
  if (static_cast<long long>(states.size()) != mesh.n_cells) {
    throw SolverError(ErrCode::CountMismatch, "EquationSystem state count mismatch");
  }
  ws.resize(mesh.n_cells, static_cast<long long>(mesh.faces.size()));
  ws.clear();

  // セルの保存量→基本状態量の変換は 1 残差評価につきここ 1 回だけ行う。
  // 非粘性項・境界条件・粘性項は同じ prim_ を span で受け取る（docs/s5_perf_design.md §5 A3）。
  gas.to_primitive_batch(states, prim_);
  const std::span<const Primitive> prim{prim_};

  inviscid_->accumulate(mesh, gas, states, prim, ws);
  bcs_.apply_inviscid(mesh, gas, inviscid_->flux(), prim, states, ws);

  if (viscous_) {
    viscous_->accumulate(mesh, gas, states, prim, bcs_, ws);
  }
  if (source_) {
    source_->accumulate(mesh, gas, states, ws);
  }
  (void)time_term_->accumulate_rhs_and_diag(mesh, gas, states, ws);

  for (long long c = 0; c < mesh.n_cells; ++c) {
    check_finite_flux(ws.residual[static_cast<std::size_t>(c)], c);
  }
}

}  // namespace rans
