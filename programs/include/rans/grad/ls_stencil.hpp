#pragma once
// ============================================================================
// ① 役割 (Role):
//    最小二乗セル勾配のステンシル（幾何部分）を共通化する部品。
//    MUSCL 制限関数用勾配と粘性項用勾配で重複していた隣接列挙・オフセット計算・
//    対称 3x3 擬似逆行列の実装を 1 本に統合する（docs/s5_perf_design.md §6 Task 5）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::LsStencil: neighbours / offsets / inv(9) / rank
//    - int rans::sym3_pseudoinverse(a, inv): Jacobi 回転による対称擬似逆
//      （特異値 tol = 1e-12 * max|対角| でランク判定、a = (A^T A) の対称 3x3）
//    - std::vector<LsStencil> rans::build_ls_stencils(mesh):
//      内面→周期面の順で 1 回隣接走査。オフセット
//      d = (x_face - x_cell) + (x_other_cell - x_other_face)（周期対応 face 使用）
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §7.1
//    - docs/superpowers/plans/2026-11-19-s5-performance.md Task 5
//    - 立石敦 博士論文 (2015) 第4章 §4.1.3
// ============================================================================
#include <array>
#include <vector>

#include "rans/mesh/mesh.hpp"

namespace rans {

struct LsStencil {
  std::vector<long long> neighbours;
  std::vector<std::array<double, 3>> offsets;
  std::array<double, 9> inv{};
  int rank = 0;
};

// Contiguous CSR representation of LsStencil (zero per-cell heap allocations).
struct LsStencilCsr {
  std::vector<std::size_t> row_ptr;  // size n_cells + 1
  std::vector<long long> neighbours; // size nnz
  std::vector<double> dx;            // size 3 * nnz, packed [dx, dy, dz]
  std::vector<double> wdx;           // size 3 * nnz, inverse-distance-squared weighted dx / |dx|^2
  std::vector<double> inv;           // size 9 * n_cells, pseudoinverse of sum (dx/|dx|)(dx/|dx|)^T
  std::vector<int> rank;             // size n_cells
};

// 対称 3x3 の Jacobi 対角化擬似逆。戻り値は有効ランク。
// 丸め順序は旧 LeastSquaresGradient::jacobi_sym3_pinv と同一（ビット一致契約）。
int sym3_pseudoinverse(const double a[3][3], double inv[3][3]);

// 全セルの最小二乗ステンシルを 1 回の隣接走査で構築する。
// 隣接の列挙順序は旧 build_cell_adj / add_edge と同一順（内面 fi 昇順で owner→neighbour、
// neighbour→owner、その後に周期ペア昇順で cell_a→cell_b、cell_b→cell_a）。
// cell_a == cell_b の周期ペア（自己隣接）は除外する。
std::vector<LsStencil> build_ls_stencils(const Mesh& mesh);

// Same geometry/ordering as build_ls_stencils, stored in flat CSR arrays.
LsStencilCsr build_ls_stencils_csr(const Mesh& mesh);

}  // namespace rans
