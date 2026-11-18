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

  inviscid_->accumulate(mesh, gas, states, ws);
  gas.to_primitive_batch(states, prim_);
  bcs_.apply_inviscid(mesh, gas, inviscid_->flux(), prim_, states, ws);

  if (viscous_) {
    viscous_->accumulate(mesh, gas, states, bcs_, ws);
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
