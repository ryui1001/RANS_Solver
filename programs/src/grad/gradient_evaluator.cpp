// ============================================================================
// ① 役割 (Role):
//    粘性流束・乱流項が使用するセル中心空間勾配 (∇u, ∇v, ∇w, ∇T) のセル一括評価。
//    幾何ステンシル（隣接列挙・オフセット・擬似逆行列）は ls_stencil.cpp の
//    build_ls_stencils を共有し、MUSCL 制限関数用勾配と同一部品を使用する
//    （docs/superpowers/plans/2026-11-19-s5-performance.md Task 5・ビット一致契約）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - LeastSquaresGradient::LeastSquaresGradient(): 共通部品で幾何を一括前計算
//    - LeastSquaresGradient::compute_gradients(): ∇u, ∇v, ∇w, ∇T の一括評価
//      grad = (A^T A)^+ A^T Δq、Δq = q_nb - q_c、オフセットは ls_stencil 参照
//    - LeastSquaresGradient::compute_scalar_gradients(): スカラー 1 本の ∇q
//      grad3[3c+k] = Σ_j inv[3k+j]·Σ_nb Δq·offsets_nb[j]（既存版と同じ丸め順）
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.3
// ============================================================================
#include "rans/grad/gradient_evaluator.hpp"

#include <algorithm>

#include "rans/core/parallel_for.hpp"

namespace rans {

LeastSquaresGradient::LeastSquaresGradient(const Mesh& mesh) : n_cells_(mesh.n_cells) {
  mesh.validate();
  stencils_ = build_ls_stencils_csr(mesh);
}

void LeastSquaresGradient::compute_gradients(const Mesh& mesh, std::span<const Primitive> prim,
                                             std::vector<double>& grad_u,
                                             std::vector<double>& grad_v,
                                             std::vector<double>& grad_w,
                                             std::vector<double>& grad_T) const {
  if (mesh.n_cells != n_cells_ || static_cast<long long>(prim.size()) != n_cells_) {
    throw SolverError(ErrCode::CountMismatch, "LeastSquaresGradient mesh/state size mismatch");
  }
  const std::size_t nc = static_cast<std::size_t>(n_cells_);
  // resize: ランク<=0 のセルは 0.0 を明示的に書く（assign のゼロ埋めを並列ループ内に内製）
  grad_u.resize(3 * nc);
  grad_v.resize(3 * nc);
  grad_w.resize(3 * nc);
  grad_T.resize(3 * nc);

  // セルごとの出力（grad_*[3c..3c+2]）が一意なのでスレッド数非依存・ビット一致。
  parallel_for(0, nc, [&](std::size_t c) {
    if (stencils_.rank[c] <= 0) {
      for (int i = 0; i < 3; ++i) {
        grad_u[3 * c + static_cast<std::size_t>(i)] = 0.0;
        grad_v[3 * c + static_cast<std::size_t>(i)] = 0.0;
        grad_w[3 * c + static_cast<std::size_t>(i)] = 0.0;
        grad_T[3 * c + static_cast<std::size_t>(i)] = 0.0;
      }
      return;
    }
    const Primitive& qc = prim[c];
    const std::size_t pb = stencils_.row_ptr[c];
    const std::size_t pe = stencils_.row_ptr[c + 1];
    double b[3][4] = {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}};
    for (std::size_t p = pb; p < pe; ++p) {
      const Primitive& qn = prim[static_cast<std::size_t>(stencils_.neighbours[p])];
      const double dq[4] = {qn.u - qc.u, qn.v - qc.v, qn.w - qc.w, qn.T - qc.T};
      const double* d = &stencils_.wdx[3 * p];
      for (int i = 0; i < 3; ++i)
        for (int m = 0; m < 4; ++m) b[i][m] += d[i] * dq[m];
    }
    const double* inv = &stencils_.inv[9 * c];
    double* dst[4] = {&grad_u[3 * c], &grad_v[3 * c], &grad_w[3 * c], &grad_T[3 * c]};
    for (int m = 0; m < 4; ++m) {
      for (int i = 0; i < 3; ++i) {
        dst[m][i] = inv[3 * i + 0] * b[0][m] +
                    inv[3 * i + 1] * b[1][m] +
                    inv[3 * i + 2] * b[2][m];
      }
    }
  });
}

// 引数 q（入力）と grad3（出力）は役割が異なり、計画書 Task 1 固定の署名を維持する。
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
void LeastSquaresGradient::compute_scalar_gradients(std::span<const double> q,
                                                    std::span<double> grad3) const {
  if (static_cast<long long>(q.size()) != n_cells_ ||
      static_cast<long long>(grad3.size()) != 3 * n_cells_) {
    throw SolverError(ErrCode::CountMismatch,
                      "LeastSquaresGradient scalar gradient size mismatch");
  }
  const std::size_t nc = static_cast<std::size_t>(n_cells_);

  // セルごとの出力（grad3[3c..3c+2]）が一意なのでスレッド数非依存・ビット一致。
  // ランク 0 のセルでは inv が零行列のため、既存版の早期 return と同じ零が入る。
  parallel_for(0, nc, [&](std::size_t c) {
    const std::size_t pb = stencils_.row_ptr[c];
    const std::size_t pe = stencils_.row_ptr[c + 1];
    double b[3] = {0.0, 0.0, 0.0};
    const double qc = q[c];
    for (std::size_t p = pb; p < pe; ++p) {
      const double dq = q[static_cast<std::size_t>(stencils_.neighbours[p])] - qc;
      const double* d = &stencils_.wdx[3 * p];
      for (int i = 0; i < 3; ++i) b[i] += d[i] * dq;
    }
    const double* inv = &stencils_.inv[9 * c];
    for (int i = 0; i < 3; ++i) {
      const std::size_t row = 3U * static_cast<std::size_t>(i);
      grad3[3 * c + static_cast<std::size_t>(i)] =
          inv[row] * b[0] + inv[row + 1] * b[1] + inv[row + 2] * b[2];
    }
  });
}

}  // namespace rans
