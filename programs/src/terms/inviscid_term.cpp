// ============================================================================
// ① 役割 (Role):
//    InviscidTerm による面状態再構成と数値流束一括評価のオーケストレーション実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - InviscidTerm::InviscidTerm(), InviscidTerm::accumulate()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2
// ============================================================================
#include "rans/core/profiler.hpp"
#include "rans/terms/inviscid_term.hpp"

namespace rans {

InviscidTerm::InviscidTerm(std::unique_ptr<Reconstructor> recon,
                           std::unique_ptr<InviscidFlux> flux)
    : recon_(std::move(recon)), flux_(std::move(flux)) {
  if (!recon_ || !flux_) {
    throw SolverError(ErrCode::InvalidParameter,
                      "InviscidTerm requires non-null Reconstructor and InviscidFlux");
  }
}

void InviscidTerm::accumulate(const Mesh& mesh, const IdealGas& gas,
                              const StateField& states, std::span<const Primitive> prim,
                              ResidualWorkspace& ws) {
  {
    ScopedPhaseTimer t("inv.reconstruct");
    recon_->reconstruct_faces(mesh, gas, states, prim, qL_, qR_, wL_, wR_);
  }
  {
    ScopedPhaseTimer t("inv.flux");
    flux_->compute_faces(mesh, gas, qL_, qR_, wL_, wR_, ws);
  }
}

}  // namespace rans
