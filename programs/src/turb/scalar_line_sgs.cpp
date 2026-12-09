// ============================================================================
// ① 役割 (Role):
//    ScalarLineSgs の実装。係数をループ外で受け取り、ステンシル順の隣接だけを
//    使って増分量の前進・後退スイープ（solve）および壁法線三重対角ライン陰解法
//    （solve_line）を回す。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - ScalarLineSgs::ScalarLineSgs(): 隣接表を build_ls_stencils から構築し、
//      非周期内面の壁法線鎖（|n_y| > |n_x|, |n_y| >= |n_z|）を抽出して CSR 保持する。
//    - ScalarLineSgs::solve(): 陰行列 A = D − lower − upper に対する増分量 LU-SGS（1 sweep 固定）。
//    - ScalarLineSgs::solve_line(): 壁法線鎖ごとのスカラー三重対角 Thomas 直接法＋
//      列対称 Gauss-Seidel（増分量形、residual=0 なら Δ=0）。鎖未検出時は solve へフォールバック。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 2
//    - docs/superpowers/plans/s6-ch5-second-order-mms.md Task 6b
//    - docs/superpowers/specs/2026-11-26-unstructured-mesh-support-design.md §6.5, §7.5
//    - openspec/changes/s6-turbulence-2d/design.md D1 / D2
// ============================================================================
#include "rans/turb/scalar_line_sgs.hpp"

#include <algorithm>
#include <array>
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
  stencils_ = build_ls_stencils(mesh);

  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (nc < 2) return;

  // 非周期内面から壁法線面（|n_y| > |n_x|, |n_y| >= |n_z|）の単純鎖を抽出。
  std::vector<std::array<long long, 2>> wn_nb(nc, {-1, -1});
  std::vector<int> wn_deg(nc, 0);
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    const double ax = std::fabs(f.normal[0]);
    const double ay = std::fabs(f.normal[1]);
    const double az = std::fabs(f.normal[2]);
    if (!(ay > ax && ay >= az)) continue;
    const std::size_t a = static_cast<std::size_t>(f.owner);
    const std::size_t b = static_cast<std::size_t>(f.neighbour);
    if (wn_deg[a] >= 2 || wn_deg[b] >= 2) return;
    wn_nb[a][static_cast<std::size_t>(wn_deg[a]++)] = f.neighbour;
    wn_nb[b][static_cast<std::size_t>(wn_deg[b]++)] = f.owner;
  }

  std::vector<unsigned char> visited(nc, 0);
  std::vector<std::vector<long long>> chains;
  chains.reserve(nc / 2);
  for (std::size_t start = 0; start < nc; ++start) {
    if (visited[start] || wn_deg[start] > 1) continue;
    std::vector<long long> chain;
    long long cur = static_cast<long long>(start);
    long long prev = -1;
    while (cur >= 0) {
      const std::size_t uc = static_cast<std::size_t>(cur);
      if (visited[uc]) return;
      visited[uc] = 1;
      chain.push_back(cur);
      long long next = -1;
      for (int k = 0; k < wn_deg[uc]; ++k) {
        if (wn_nb[uc][static_cast<std::size_t>(k)] != prev) {
          next = wn_nb[uc][static_cast<std::size_t>(k)];
          break;
        }
      }
      prev = cur;
      cur = next;
    }
    if (chain.size() < 2) return;
    const double y_front = mesh.cell_centroid[3 * static_cast<std::size_t>(chain.front()) + 1];
    const double y_back = mesh.cell_centroid[3 * static_cast<std::size_t>(chain.back()) + 1];
    if (y_front > y_back) std::reverse(chain.begin(), chain.end());
    chains.push_back(std::move(chain));
  }
  for (std::size_t c = 0; c < nc; ++c) {
    if (!visited[c]) return;
  }
  if (chains.empty()) return;

  struct ChainMeta {
    std::size_t idx = 0;
    double mean_x = 0.0;
    long long first_cell = 0;
  };
  std::vector<ChainMeta> meta(chains.size());
  for (std::size_t i = 0; i < chains.size(); ++i) {
    double sx = 0.0;
    for (long long c : chains[i]) sx += mesh.cell_centroid[3 * static_cast<std::size_t>(c)];
    meta[i] = ChainMeta{i, sx / static_cast<double>(chains[i].size()), chains[i].front()};
  }
  std::sort(meta.begin(), meta.end(), [](const ChainMeta& a, const ChainMeta& b) {
    if (std::fabs(a.mean_x - b.mean_x) > 1e-12) return a.mean_x < b.mean_x;
    return a.first_cell < b.first_cell;
  });

  n_cols_ = static_cast<int>(chains.size());
  col_offsets_.resize(static_cast<std::size_t>(n_cols_) + 1, 0);
  col_cells_.resize(nc);
  cell_col_.assign(nc, -1);
  y_minus_k_.assign(nc, -1);
  y_plus_k_.assign(nc, -1);
  delta_buf_.assign(nc, 0.0);

  int offset = 0;
  for (int col = 0; col < n_cols_; ++col) {
    const std::vector<long long>& ch = chains[meta[static_cast<std::size_t>(col)].idx];
    const int len = static_cast<int>(ch.size());
    col_offsets_[static_cast<std::size_t>(col)] = offset;
    for (int j = 0; j < len; ++j) {
      const long long cell_id = ch[static_cast<std::size_t>(j)];
      col_cells_[static_cast<std::size_t>(offset + j)] = cell_id;
      cell_col_[static_cast<std::size_t>(cell_id)] = col;
    }
    for (int j = 0; j < len; ++j) {
      const std::size_t c = static_cast<std::size_t>(ch[static_cast<std::size_t>(j)]);
      const long long prev_y = (j > 0) ? ch[static_cast<std::size_t>(j - 1)] : -1;
      const long long next_y = (j + 1 < len) ? ch[static_cast<std::size_t>(j + 1)] : -1;
      const LsStencil& st = stencils_[c];
      for (std::size_t k = 0; k < st.neighbours.size(); ++k) {
        if (st.neighbours[k] == prev_y) y_minus_k_[c] = static_cast<int>(k);
        else if (st.neighbours[k] == next_y) y_plus_k_[c] = static_cast<int>(k);
      }
    }
    offset += len;
  }
  col_offsets_[static_cast<std::size_t>(n_cols_)] = offset;

  // Check if all off-line stencil neighbours belong to opposite-parity columns.
  rb_safe_ = true;
  for (int col = 0; col < n_cols_ && rb_safe_; ++col) {
    const int off = col_offsets_[static_cast<std::size_t>(col)];
    const int len = col_offsets_[static_cast<std::size_t>(col + 1)] - off;
    for (int j = 0; j < len && rb_safe_; ++j) {
      const std::size_t c = static_cast<std::size_t>(col_cells_[static_cast<std::size_t>(off + j)]);
      const int km = y_minus_k_[c];
      const int kp = y_plus_k_[c];
      const LsStencil& st = stencils_[c];
      for (std::size_t k = 0; k < st.neighbours.size(); ++k) {
        if (static_cast<int>(k) == km || static_cast<int>(k) == kp) continue;
        const int nb_col = cell_col_[static_cast<std::size_t>(st.neighbours[k])];
        if (nb_col < 0 || (nb_col & 1) == (col & 1)) {
          rb_safe_ = false;
          break;
        }
      }
    }
  }
  line_ok_ = true;
}

void ScalarLineSgs::solve(std::span<const double> diag, std::span<const double> residual,
                          const std::vector<std::vector<double>>& lower,
                          const std::vector<std::vector<double>>& upper,
                          std::span<double> x, int sweeps) const {
  const std::size_t nc = static_cast<std::size_t>(n_cells_);
  if (diag.size() != nc || residual.size() != nc || x.size() != nc ||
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
  if (sweeps != 1) {
    throw SolverError(ErrCode::InvalidParameter,
                      "ScalarLineSgs::solve: 増分量 LU-SGS は sweeps == 1 固定",
                      std::to_string(sweeps));
  }

  std::vector<double> delta_star(nc, 0.0);
  std::vector<double> delta(nc, 0.0);
  // 前進 (D−L)Δ* = residual。添字の小さい隣接は今スイープの star 値を参照する。
  for (std::size_t c = 0; c < nc; ++c) {
    const LsStencil& st = stencils_[c];
    double value = residual[c];
    for (std::size_t k = 0; k < st.neighbours.size(); ++k) {
      value += lower[c][k] * delta_star[static_cast<std::size_t>(st.neighbours[k])];
    }
    delta_star[c] = value / diag[c];
  }
  // 後退 (D−U)Δ = DΔ*。添字の大きい隣接は今スイープの更新済み増分を参照する。
  for (long long ci = n_cells_ - 1; ci >= 0; --ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    const LsStencil& st = stencils_[c];
    double correction = 0.0;
    for (std::size_t k = 0; k < st.neighbours.size(); ++k) {
      correction += upper[c][k] * delta[static_cast<std::size_t>(st.neighbours[k])];
    }
    // Δ* 自身は対角で割らない（割るのは補正項だけ）。
    delta[c] = delta_star[c] + correction / diag[c];
    x[c] += delta[c];  // 増分量形: residual 零ならここで 0 が足されるだけ
  }
}

void ScalarLineSgs::solve_line(std::span<const double> diag, std::span<const double> residual,
                               const std::vector<std::vector<double>>& lower,
                               const std::vector<std::vector<double>>& upper,
                               std::span<double> x, int sweeps) const {
  if (!line_ok_) {
    solve(diag, residual, lower, upper, x, 1);
    return;
  }
  const std::size_t nc = static_cast<std::size_t>(n_cells_);
  if (diag.size() != nc || residual.size() != nc || x.size() != nc ||
      lower.size() != nc || upper.size() != nc) {
    throw SolverError(ErrCode::CountMismatch,
                      "ScalarLineSgs::solve_line: 配列長がセル数と一致しない");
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
    const int off = col_offsets_[static_cast<std::size_t>(col)];
    const int len = col_offsets_[static_cast<std::size_t>(col + 1)] - off;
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
      const std::size_t c = static_cast<std::size_t>(col_cells_[static_cast<std::size_t>(off + j)]);
      const int km = y_minus_k_[c];
      const int kp = y_plus_k_[c];
      sc.a_sub[uj] = (km >= 0) ? -(lower[c][static_cast<std::size_t>(km)] +
                                   upper[c][static_cast<std::size_t>(km)])
                               : 0.0;
      sc.b_diag[uj] = diag[c];
      sc.c_sup[uj] = (kp >= 0) ? -(lower[c][static_cast<std::size_t>(kp)] +
                                   upper[c][static_cast<std::size_t>(kp)])
                               : 0.0;
      double r = residual[c];
      if (!skip_off_line) {
        const LsStencil& st = stencils_[c];
        for (std::size_t k = 0; k < st.neighbours.size(); ++k) {
          if (static_cast<int>(k) == km || static_cast<int>(k) == kp) continue;
          r += (lower[c][k] + upper[c][k]) * delta_buf_[static_cast<std::size_t>(st.neighbours[k])];
        }
      }
      sc.rhs_col[uj] = r;
    }

    // Thomas 三重対角直接法: (a_sub, b_diag, c_sup) * sol = rhs_col
    double piv = sc.b_diag[0];
    if (std::fabs(piv) <= 1e-300) piv = 1e-300;
    sc.c_prime[0] = sc.c_sup[0] / piv;
    sc.d_prime[0] = sc.rhs_col[0] / piv;
    for (int j = 1; j < len; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const double denom = sc.b_diag[uj] - sc.a_sub[uj] * sc.c_prime[uj - 1];
      const double safe = (std::fabs(denom) > 1e-300) ? denom : (denom >= 0.0 ? 1e-300 : -1e-300);
      sc.c_prime[uj] = (j + 1 < len) ? (sc.c_sup[uj] / safe) : 0.0;
      sc.d_prime[uj] = (sc.rhs_col[uj] - sc.a_sub[uj] * sc.d_prime[uj - 1]) / safe;
    }
    delta_buf_[static_cast<std::size_t>(col_cells_[static_cast<std::size_t>(off + len - 1)])] =
        sc.d_prime[ulen - 1];
    for (int j = len - 2; j >= 0; --j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c_cur =
          static_cast<std::size_t>(col_cells_[static_cast<std::size_t>(off + j)]);
      const std::size_t c_nxt =
          static_cast<std::size_t>(col_cells_[static_cast<std::size_t>(off + j + 1)]);
      delta_buf_[c_cur] = sc.d_prime[uj] - sc.c_prime[uj] * delta_buf_[c_nxt];
    }
  };

  if (rb_safe_) {
    const long long n_even = (static_cast<long long>(n_cols_) + 1) / 2;
    const long long n_odd = static_cast<long long>(n_cols_) / 2;
    for (int sw = 0; sw < sweeps; ++sw) {
      const bool first_even = (sw == 0);
      parallel_for_heavy(0, n_even, [&](long long il) {
        solve_column(2 * static_cast<int>(il), first_even);
      });
      parallel_for_heavy(0, n_odd, [&](long long il) {
        solve_column(1 + 2 * static_cast<int>(il), false);
      });
    }
  } else {
    for (int sw = 0; sw < sweeps; ++sw) {
      for (int col = 0; col < n_cols_; ++col) solve_column(col, false);
      for (int col = n_cols_ - 1; col >= 0; --col) solve_column(col, false);
    }
  }
  parallel_for(0, n_cells_, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    x[c] += delta_buf_[c];
  });
}

}  // namespace rans
