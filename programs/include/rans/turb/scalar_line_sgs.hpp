#pragma once
// ============================================================================
// ① 役割 (Role):
//    乱流スカラー 1 本用の LU-SGS 前進・後退スイープ。平均流 5×5 の
//    LusgsIntegrator と同じ構造を double へ置き換えた交換可能部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::ScalarLineSgs: コンストラクタで build_ls_stencils と同一順の
//      隣接表を保持する。
//    - solve(diag, rhs, lower, upper, x, sweeps):
//      前進 (D+L)x* = rhs → 後退 (D+U)x = D x* を sweeps 回反復し、解ベクトル x を直接更新。
//      lower[c][k] は前進時に x*[nb] へ掛けて rhs に加える凍結係数、
//      upper[c][k] は後退時に x[nb] へ掛けて x*[c] に加える凍結係数。
//      nb は stencils_[c].neighbours[k]（内面昇順 → 周期ペア出現順）。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 2
//    - openspec/changes/s6-turbulence-2d/design.md D1 / D2
// ============================================================================
#include <cstddef>
#include <span>
#include <vector>

#include "rans/grad/ls_stencil.hpp"
#include "rans/mesh/mesh.hpp"

namespace rans {

class ScalarLineSgs {
 public:
  explicit ScalarLineSgs(const Mesh& mesh);

  // (D+L)x*=rhs → (D+U)x=Dx* を sweeps 回。係数配列はセル別・ステンシル隣接順。
  void solve(std::span<const double> diag, std::span<const double> rhs,
             const std::vector<std::vector<double>>& lower,
             const std::vector<std::vector<double>>& upper,
             std::span<double> x, int sweeps) const;

 private:
  long long n_cells_ = 0;
  std::vector<LsStencil> stencils_;
};

}  // namespace rans
