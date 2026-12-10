// ============================================================================
// ① 役割 (Role):
//    GradientBank の実装。GradientEvaluator 経由で 3D 速度・温度勾配を更新する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - GradientBank::update()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/redesign_traceability.md W2-01
// ============================================================================
#include "rans/grad/gradient_bank.hpp"

namespace rans {

void GradientBank::update(const GradientEvaluator& evaluator, const Mesh& mesh,
                          std::span<const Primitive> prim) {
  evaluator.compute_gradients(mesh, prim, grad_u_, grad_v_, grad_w_, grad_T_);
  n_cells_ = mesh.n_cells;
}

}  // namespace rans
