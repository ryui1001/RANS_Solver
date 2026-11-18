// ============================================================================
// ① 役割 (Role):
//    解析的外力・生成項 AnalyticSourceTerm のセル一括積算および有限性検査の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - AnalyticSourceTerm::accumulate(): ws.residual[c] -= V_c * S_c
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - docs/refactoring_implementation_plan.md Task 2
// ============================================================================
#include "rans/terms/source_term.hpp"

#include <string>

namespace rans {

AnalyticSourceTerm::AnalyticSourceTerm(Callback fn) : fn_(std::move(fn)) {
  if (!fn_) {
    throw SolverError(ErrCode::InvalidParameter,
                      "AnalyticSourceTerm requires a valid callback");
  }
}

void AnalyticSourceTerm::accumulate(const Mesh& mesh, const IdealGas&,
                                    const StateField& states,
                                    ResidualWorkspace& ws) const {
  if (static_cast<long long>(states.size()) != mesh.n_cells ||
      static_cast<long long>(ws.residual.size()) != mesh.n_cells) {
    throw SolverError(ErrCode::CountMismatch, "AnalyticSourceTerm size mismatch");
  }
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    const Flux5 src = fn_(c, states[idx]);
    check_finite_flux(src, c);
    ws.residual[idx] -= src;
  }
}

}  // namespace rans
