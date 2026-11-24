// ============================================================================
// ① 役割 (Role):
//    ScalarLineSgs の実装。係数をループ外で受け取り、ステンシル順の隣接だけを
//    使って前進・後退スイープを回す。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - ScalarLineSgs::ScalarLineSgs(): 隣接表を build_ls_stencils から構築。
//    - ScalarLineSgs::solve():
//      前進 x*[c] = (rhs[c] + Σ_k lower[c][k]·x*[nb_k]) / diag[c]
//      後退 x[c]  = x*[c]  + Σ_k upper[c][k]·x[nb_k]   / diag[c]
//      （nb_k = stencils_[c].neighbours[k]。lusgs_integrator.cpp:199-240 と同じ
//        前進は star 値・後退は更新済み値を参照する順序。）
//      sweeps < 1 は SolverError。無言 return で「解いたふり」しないための入口検証。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 2
//    - openspec/changes/s6-turbulence-2d/design.md D1 / D2
// ============================================================================
#include "rans/turb/scalar_line_sgs.hpp"

#include <algorithm>
#include <cstddef>
#include <string>

#include "rans/core/state.hpp"

namespace rans {

ScalarLineSgs::ScalarLineSgs(const Mesh& mesh) : n_cells_(mesh.n_cells) {
  mesh.validate();
  stencils_ = build_ls_stencils(mesh);
}

void ScalarLineSgs::solve(std::span<const double> diag, std::span<const double> rhs,
                          const std::vector<std::vector<double>>& lower,
                          const std::vector<std::vector<double>>& upper,
                          std::span<double> x, int sweeps) const {
  const std::size_t nc = static_cast<std::size_t>(n_cells_);
  if (diag.size() != nc || rhs.size() != nc || x.size() != nc ||
      lower.size() != nc || upper.size() != nc) {
    throw SolverError(ErrCode::CountMismatch,
                      "ScalarLineSgs::solve: 配列長がセル数と一致しない");
  }
  for (std::size_t c = 0; c < nc; ++c) {
    const std::size_t n = stencils_[c].neighbours.size();
    if (lower[c].size() != n || upper[c].size() != n) {
      throw SolverError(ErrCode::CountMismatch,
                        "ScalarLineSgs::solve: 係数配列が隣接数と一致しない",
                        std::to_string(c));
    }
    if (!(diag[c] > 0.0)) {
      throw SolverError(ErrCode::InvalidParameter,
                        "ScalarLineSgs::solve: 対角が正でない", std::to_string(c));
    }
  }
  if (sweeps < 1) {
    throw SolverError(ErrCode::InvalidParameter,
                      "ScalarLineSgs::solve: sweeps は 1 以上が必要",
                      std::to_string(sweeps));
  }

  std::vector<double> x_star(nc);
  for (int sweep = 0; sweep < sweeps; ++sweep) {
    // 前進 (D+L)x* = rhs。添字の小さい隣接は今スイープの star 値を参照する。
    for (std::size_t c = 0; c < nc; ++c) {
      const LsStencil& st = stencils_[c];
      double value = rhs[c];
      for (std::size_t k = 0; k < st.neighbours.size(); ++k) {
        value += lower[c][k] * x_star[static_cast<std::size_t>(st.neighbours[k])];
      }
      x_star[c] = value / diag[c];
    }
    // 後退 (D+U)x = D x*。添字の大きい隣接は今スイープの更新済み値を参照する。
    for (long long ci = n_cells_ - 1; ci >= 0; --ci) {
      const std::size_t c = static_cast<std::size_t>(ci);
      const LsStencil& st = stencils_[c];
      double correction = 0.0;
      for (std::size_t k = 0; k < st.neighbours.size(); ++k) {
        correction += upper[c][k] * x[static_cast<std::size_t>(st.neighbours[k])];
      }
      // (D+U)x = D x* なので x* 自身は対角で割らない（割るのは補正項だけ）。
      x[c] = x_star[c] + correction / diag[c];
    }
  }
}

}  // namespace rans
