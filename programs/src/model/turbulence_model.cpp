// ============================================================================
// ① 役割 (Role):
//    乱流モデル部品（LaminarModel: 渦粘性・乱流熱伝導率ゼロ設定）の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - LaminarModel::compute_eddy_viscosity(): μ_t = 0, κ_t = 0（∇v は無視）
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §7.1
//    - docs/refactoring_implementation_plan.md Task 3
// ============================================================================
#include "rans/model/turbulence_model.hpp"

#include <algorithm>

namespace rans {

void LaminarModel::compute_eddy_viscosity(
    const Mesh& mesh, const IdealGas&, std::span<const Primitive> prim,
    std::span<const double> grad_u, std::span<const double> grad_v,
    std::span<const double> grad_w, std::span<const double> mu_mol,
    std::span<double> mu_t_out, std::span<double> kappa_t_out) const {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (prim.size() != nc || grad_u.size() != 3 * nc || grad_v.size() != 3 * nc ||
      grad_w.size() != 3 * nc || mu_mol.size() != nc ||
      mu_t_out.size() != nc || kappa_t_out.size() != nc) {
    throw SolverError(ErrCode::CountMismatch, "LaminarModel span size mismatch");
  }
  std::fill(mu_t_out.begin(), mu_t_out.end(), 0.0);
  std::fill(kappa_t_out.begin(), kappa_t_out.end(), 0.0);
}

}  // namespace rans
