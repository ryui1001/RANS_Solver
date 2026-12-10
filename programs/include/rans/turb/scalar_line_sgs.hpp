#pragma once
// ============================================================================
// ① 役割 (Role):
//    乱流スカラー 1 本用の LU-SGS 前進・後退スイープ（solve）および
//    Mavriplis 重み付きグラフ LineTopology 共有ライン陰解法（solve_line）。
//    全オフ対角係数は平坦 CSR スパン（ジャグ配列ゼロ）で受け取る。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::ScalarLineSgs:
//      - stencil_csr(): build_ls_stencils_csr(mesh) と同一順の平坦 CSR 隣接表
//      - solve(diag, residual, lower, upper, x, sweeps): 増分量 LU-SGS（1 sweep 固定）
//      - solve_line(diag, residual, lower, upper, x, sweeps):
//        LineTopology によるマルチカラー並列ライン Thomas 直接法（長さ 1 ライン混在対応）
// ③ 対応する設計書セクション (Design Reference):
//    - docs/redesign_traceability.md W3-01, W3-02
// ============================================================================
#include <cstddef>
#include <span>
#include <vector>

#include "rans/grad/ls_stencil.hpp"
#include "rans/mesh/line_topology.hpp"
#include "rans/mesh/mesh.hpp"

namespace rans {

class ScalarLineSgs {
 public:
  explicit ScalarLineSgs(const Mesh& mesh);

  const LsStencilCsr& stencil_csr() const { return stencils_; }

  // 増分量形: (D−L)Δ*=residual → (D−U)Δ=DΔ* → x+=Δ。1 sweep 固定。
  // lower / upper は stencils_.nnz() 長の平坦 CSR 配列。
  void solve(std::span<const double> diag, std::span<const double> residual,
             std::span<const double> lower, std::span<const double> upper,
             std::span<double> x, int sweeps) const;

  // ライン陰解法（LineTopology 共有、マルチカラー並列スカラー三重対角 Thomas）。
  // マルチセルラインが存在しない格子では solve(..., 1) へフォールバック。
  void solve_line(std::span<const double> diag, std::span<const double> residual,
                  std::span<const double> lower, std::span<const double> upper,
                  std::span<double> x, int sweeps = 2) const;

  bool has_wall_normal_lines() const { return line_ok_; }
  int num_lines() const { return lines_.n_lines; }
  const LineTopology& line_topology() const { return lines_; }

 private:
  long long n_cells_ = 0;
  LsStencilCsr stencils_;
  LineTopology lines_;
  bool line_ok_ = false;
  // 平坦 CSR 直接スロット添字（-1 なら無し）。
  std::vector<int> y_minus_slot_;
  std::vector<int> y_plus_slot_;
  mutable std::vector<double> delta_buf_;
};

}  // namespace rans
