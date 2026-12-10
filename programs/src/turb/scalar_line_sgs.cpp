// ============================================================================
// ① 役割 (Role):
//    ScalarLineSgs の実装。平坦 CSR 隣接表と共有 LineTopology を用い、
//    増分量 LU-SGS（solve）およびマルチカラー並列ライン Thomas 陰緩和（solve_line）を行う。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - ScalarLineSgs::ScalarLineSgs(): build_ls_stencils_csr + LineTopology::build
//    - ScalarLineSgs::solve(): 増分量 LU-SGS（1 sweep 固定）
//    - ScalarLineSgs::solve_line(): ライン単位マルチカラー並列 Thomas 直接法
// ③ 対応する設計書セクション (Design Reference):
//    - docs/redesign_traceability.md W3-01, W3-02
// ============================================================================
#include "rans/turb/scalar_line_sgs.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>

#include "rans/core/parallel_for.hpp"
#include "rans/core/state.hpp"

namespace rans {
namespace {

struct ScalarLineScratch {
  std::vector<double> a_sub, b_diag, c_sup, rhs_col, c_prime, d_prime;
};

inline ScalarLineScratch& scalar_line_scratch() {
  static thread_local ScalarLineScratch s;
  return s;
}

}  // namespace

ScalarLineSgs::ScalarLineSgs(const Mesh& mesh) : n_cells_(mesh.n_cells) {
  mesh.validate();
  stencils_ = build_ls_stencils_csr(mesh);

  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (nc < 2) return;

  lines_ = LineTopology::build(mesh);
  if (lines_.n_multi_cell_lines < 1) return;

  y_minus_slot_.assign(nc, -1);
  y_plus_slot_.assign(nc, -1);
  delta_buf_.assign(nc, 0.0);

  for (int l = 0; l < lines_.n_lines; ++l) {
    const int off = lines_.line_ptr[static_cast<std::size_t>(l)];
    const int len = lines_.line_ptr[static_cast<std::size_t>(l + 1)] - off;
    for (int j = 0; j < len; ++j) {
      const std::size_t c = static_cast<std::size_t>(lines_.line_cells[static_cast<std::size_t>(off + j)]);
      const long long prev_y =
          (j > 0) ? lines_.line_cells[static_cast<std::size_t>(off + j - 1)] : -1;
      const long long next_y =
          (j + 1 < len) ? lines_.line_cells[static_cast<std::size_t>(off + j + 1)] : -1;
      const std::size_t pb = stencils_.row_ptr[c];
      const std::size_t pe = stencils_.row_ptr[c + 1];
      for (std::size_t p = pb; p < pe; ++p) {
        if (stencils_.neighbours[p] == prev_y) y_minus_slot_[c] = static_cast<int>(p);
        else if (stencils_.neighbours[p] == next_y) y_plus_slot_[c] = static_cast<int>(p);
      }
    }
  }
  line_ok_ = true;
}

void ScalarLineSgs::solve(std::span<const double> diag, std::span<const double> residual,
                          std::span<const double> lower, std::span<const double> upper,
                          std::span<double> x, int sweeps) const {
  const std::size_t nc = static_cast<std::size_t>(n_cells_);
  const std::size_t nnz = stencils_.neighbours.size();
  if (diag.size() != nc || residual.size() != nc || x.size() != nc ||
      lower.size() != nnz || upper.size() != nnz) {
    throw SolverError(ErrCode::CountMismatch,
                      "ScalarLineSgs::solve: 配列長がセル数または CSR nnz と一致しない");
  }
  for (std::size_t c = 0; c < nc; ++c) {
    if (!(diag[c] > 0.0)) {
      throw SolverError(ErrCode::InvalidParameter,
                        "ScalarLineSgs::solve: 対角が正でない", std::to_string(c));
    }
  }
  if (sweeps != 1) {
    throw SolverError(ErrCode::InvalidParameter,
                      "ScalarLineSgs::solve: 増分量 LU-SGS は sweeps == 1 固定",
                      std::to_string(sweeps));
  }

  std::vector<double> delta_star(nc, 0.0);
  std::vector<double> delta(nc, 0.0);
  for (std::size_t c = 0; c < nc; ++c) {
    double value = residual[c];
    const std::size_t pb = stencils_.row_ptr[c];
    const std::size_t pe = stencils_.row_ptr[c + 1];
    for (std::size_t p = pb; p < pe; ++p) {
      value += lower[p] * delta_star[static_cast<std::size_t>(stencils_.neighbours[p])];
    }
    delta_star[c] = value / diag[c];
  }
  for (long long ci = n_cells_ - 1; ci >= 0; --ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    double correction = 0.0;
    const std::size_t pb = stencils_.row_ptr[c];
    const std::size_t pe = stencils_.row_ptr[c + 1];
    for (std::size_t p = pb; p < pe; ++p) {
      correction += upper[p] * delta[static_cast<std::size_t>(stencils_.neighbours[p])];
    }
    delta[c] = delta_star[c] + correction / diag[c];
    x[c] += delta[c];
  }
}

void ScalarLineSgs::solve_line(std::span<const double> diag, std::span<const double> residual,
                               std::span<const double> lower, std::span<const double> upper,
                               std::span<double> x, int sweeps) const {
  if (!line_ok_) {
    solve(diag, residual, lower, upper, x, 1);
    return;
  }
  const std::size_t nc = static_cast<std::size_t>(n_cells_);
  const std::size_t nnz = stencils_.neighbours.size();
  if (diag.size() != nc || residual.size() != nc || x.size() != nc ||
      lower.size() != nnz || upper.size() != nnz) {
    throw SolverError(ErrCode::CountMismatch,
                      "ScalarLineSgs::solve_line: 配列長がセル数または CSR nnz と一致しない");
  }
  if (sweeps < 1) {
    throw SolverError(ErrCode::InvalidParameter,
                      "ScalarLineSgs::solve_line: sweeps は 1 以上", std::to_string(sweeps));
  }
  for (std::size_t c = 0; c < nc; ++c) {
    if (!(diag[c] > 0.0)) {
      throw SolverError(ErrCode::InvalidParameter,
                        "ScalarLineSgs::solve_line: 対角が正でない", std::to_string(c));
    }
  }

  delta_buf_.resize(nc);
  parallel_for(0, n_cells_, [&](long long ci) {
    delta_buf_[static_cast<std::size_t>(ci)] = 0.0;
  });

  auto solve_column = [&](int col, bool skip_off_line) {
    const int off = lines_.line_ptr[static_cast<std::size_t>(col)];
    const int len = lines_.line_ptr[static_cast<std::size_t>(col + 1)] - off;
    if (len == 1) {
      const std::size_t c = static_cast<std::size_t>(lines_.line_cells[static_cast<std::size_t>(off)]);
      double r = residual[c];
      if (!skip_off_line) {
        const std::size_t pb = stencils_.row_ptr[c];
        const std::size_t pe = stencils_.row_ptr[c + 1];
        for (std::size_t p = pb; p < pe; ++p) {
          r += (lower[p] + upper[p]) * delta_buf_[static_cast<std::size_t>(stencils_.neighbours[p])];
        }
      }
      delta_buf_[c] = r / diag[c];
      return;
    }

    const std::size_t ulen = static_cast<std::size_t>(len);
    ScalarLineScratch& sc = scalar_line_scratch();
    if (sc.a_sub.size() < ulen) {
      sc.a_sub.resize(ulen);
      sc.b_diag.resize(ulen);
      sc.c_sup.resize(ulen);
      sc.rhs_col.resize(ulen);
      sc.c_prime.resize(ulen);
      sc.d_prime.resize(ulen);
    }
    for (int j = 0; j < len; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c =
          static_cast<std::size_t>(lines_.line_cells[static_cast<std::size_t>(off + j)]);
      const int pm = y_minus_slot_[c];
      const int pp = y_plus_slot_[c];
      sc.a_sub[uj] = (pm >= 0) ? -(lower[static_cast<std::size_t>(pm)] +
                                   upper[static_cast<std::size_t>(pm)])
                               : 0.0;
      sc.b_diag[uj] = diag[c];
      sc.c_sup[uj] = (pp >= 0) ? -(lower[static_cast<std::size_t>(pp)] +
                                   upper[static_cast<std::size_t>(pp)])
                               : 0.0;
      double r = residual[c];
      if (!skip_off_line) {
        const std::size_t pb = stencils_.row_ptr[c];
        const std::size_t pe = stencils_.row_ptr[c + 1];
        for (std::size_t p = pb; p < pe; ++p) {
          if (static_cast<int>(p) == pm || static_cast<int>(p) == pp) continue;
          r += (lower[p] + upper[p]) * delta_buf_[static_cast<std::size_t>(stencils_.neighbours[p])];
        }
      }
      sc.rhs_col[uj] = r;
    }

    double piv = sc.b_diag[0];
    if (std::fabs(piv) <= 1e-300) piv = 1e-300;
    sc.c_prime[0] = sc.c_sup[0] / piv;
    sc.d_prime[0] = sc.rhs_col[0] / piv;
    for (int j = 1; j < len; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const double denom = sc.b_diag[uj] - sc.a_sub[uj] * sc.c_prime[uj - 1];
      const double safe =
          (std::fabs(denom) > 1e-300) ? denom : (denom >= 0.0 ? 1e-300 : -1e-300);
      sc.c_prime[uj] = (j + 1 < len) ? (sc.c_sup[uj] / safe) : 0.0;
      sc.d_prime[uj] = (sc.rhs_col[uj] - sc.a_sub[uj] * sc.d_prime[uj - 1]) / safe;
    }
    delta_buf_[static_cast<std::size_t>(lines_.line_cells[static_cast<std::size_t>(off + len - 1)])] =
        sc.d_prime[ulen - 1];
    for (int j = len - 2; j >= 0; --j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c_cur =
          static_cast<std::size_t>(lines_.line_cells[static_cast<std::size_t>(off + j)]);
      const std::size_t c_nxt =
          static_cast<std::size_t>(lines_.line_cells[static_cast<std::size_t>(off + j + 1)]);
      delta_buf_[c_cur] = sc.d_prime[uj] - sc.c_prime[uj] * delta_buf_[c_nxt];
    }
  };

  // ライン単位マルチカラー並列スイープ（全色・全非構造/O-grid/ハイブリッド格子で無競合）。
  for (int sw = 0; sw < sweeps; ++sw) {
    for (int color = 0; color < lines_.n_colors; ++color) {
      const int cb = lines_.color_ptr[static_cast<std::size_t>(color)];
      const int ce = lines_.color_ptr[static_cast<std::size_t>(color + 1)];
      const bool skip_off = (sw == 0 && color == 0);
      parallel_for_heavy(0, static_cast<long long>(ce - cb), [&](long long k) {
        const int col = lines_.color_lines[static_cast<std::size_t>(cb + static_cast<int>(k))];
        solve_column(col, skip_off);
      });
    }
  }
  parallel_for(0, n_cells_, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    x[c] += delta_buf_[c];
  });
}

}  // namespace rans
