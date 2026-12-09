#pragma once
// ============================================================================
// ① 役割 (Role):
//    乱流スカラー 1 本用の LU-SGS 前進・後退スイープ。平均流 5×5 の
//    LusgsIntegrator と同じ構造を double へ置き換えた交換可能部品。
//    増分量形とし、残差零なら全セルが 1 ビットも動かないことを保証する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::ScalarLineSgs: コンストラクタで build_ls_stencils と同一順の
//      隣接表を保持する。
//    - solve(diag, residual, lower, upper, x, sweeps):
//      陰行列 A = D − lower − upper に対する増分量 LU-SGS。
//      前進 (D−L)Δ* = residual → 後退 (D−U)Δ = DΔ* → x += Δ。
//      lower[c][k] は前進で Δ*[nb] へ掛ける、upper[c][k] は後退で Δ[nb] へ
//      掛ける凍結係数（A のオフ要素は −lower −upper）。
//      nb は stencils_[c].neighbours[k]（内面昇順 → 周期ペア出現順）。
//      residual = 0 なら Δ* = Δ = 0 なので x は不変。すなわち不動点は
//      線形系残差零と構造的に一致する（絶対値形のラグ・因子分解誤差を除く）。
//      sweeps != 1 は SolverError。1 sweep 固定（増分量形では sweeps>1 は同一残差の多重加算）。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 2
//    - docs/superpowers/plans/s6-ch5-second-order-mms.md Task 6b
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

  // 増分量形: (D−L)Δ*=residual → (D−U)Δ=DΔ* → x+=Δ。1 sweep 固定。
  void solve(std::span<const double> diag, std::span<const double> residual,
             const std::vector<std::vector<double>>& lower,
             const std::vector<std::vector<double>>& upper,
             std::span<double> x, int sweeps) const;

  // 壁法線ライン陰解法（増分量形スカラー三重対角 Thomas + 列対称 Gauss-Seidel）。
  // 壁法線鎖を抽出できない格子では solve(..., 1) へフォールバック。
  void solve_line(std::span<const double> diag, std::span<const double> residual,
                  const std::vector<std::vector<double>>& lower,
                  const std::vector<std::vector<double>>& upper,
                  std::span<double> x, int sweeps = 2) const;

  bool has_wall_normal_lines() const { return line_ok_; }
  int num_lines() const { return n_cols_; }

 private:
  long long n_cells_ = 0;
  std::vector<LsStencil> stencils_;
  bool line_ok_ = false;
  bool rb_safe_ = false;
  int n_cols_ = 0;
  std::vector<int> col_offsets_;
  std::vector<long long> col_cells_;
  std::vector<int> cell_col_;
  std::vector<int> y_minus_k_;
  std::vector<int> y_plus_k_;
  mutable std::vector<double> delta_buf_;
};

}  // namespace rans
