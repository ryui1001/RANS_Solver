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
  std::vector<double> wdx;           // size 3 * nnz, MUSCL Householder-QR WLSQ weights (w = 1/sqrt(|dx|)) or fallback w^2*dx
  std::vector<double> weights;       // size 3 * nnz, viscous/turb Householder-QR WLSQ weights (w = 1/|dx|)
  std::vector<double> inv;           // size 9 * n_cells, identity when MUSCL QR succeeds, else pseudoinverse fallback
  std::vector<int> rank;             // size n_cells
  // Rotational periodicity vector transform: rot_id[p] indexes 3x3 row-major matrix in rot_mats
  // (0 = identity; for rotational edges, transforms neighbor vector into cell's frame).
  std::vector<int> rot_id;           // size nnz
  std::vector<double> rot_mats;      // size 9 * n_rot (index 0 is 3x3 identity)
};

// 対称 3x3 の Jacobi 対角化擬似逆。戻り値は有効ランク。
int sym3_pseudoinverse(const double a[3][3], double inv[3][3]);

// 境界拘束付き WLSQ 勾配（White, Nishikawa & Baurle 2019, AIAA-2019-0127）:
// Dirichlet 拘束 g · dx_b = dq_b を厳密に満たした上で、接線 2 自由度を
// m x 2 Householder QR で最小二乗解する。
bool solve_constrained_wlsq_qr(const double dx_b[3], double dq_b,
                               const double* nb_dx, const double* nb_dq,
                               std::size_t n_nb, double grad_out[3]);

// 全セルの最小二乗ステンシルを 1 回の隣接走査で構築する。
std::vector<LsStencil> build_ls_stencils(const Mesh& mesh);

// Same geometry/ordering as build_ls_stencils, stored in flat CSR arrays
// with direct Householder-QR WLSQ weights (avoiding A^T A condition squaring).
LsStencilCsr build_ls_stencils_csr(const Mesh& mesh);

}  // namespace rans
