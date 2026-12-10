// ============================================================================
// ① 役割 (Role):
//    壁法線 Block-Thomas + 主流方向対称 Line-SGS 前処理器の構築・LU 分解・前後進スイープ実装。
//    非構造格子対応 v2 として、壁法線鎖ベース検出＋CSR 列格納により構造格子（ビット一致維持）と
//    曲壁・段差マルチブロック非構造 .rmesh の両方で壁法線 Line-SGS を適用する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - LineSgsPreconditioner::ensure_line_cache(): 壁法線面（|n_y| > |n_x|, |n_y| >= |n_z|、
//      周期面除外）から単純鎖を抽出し、(cell_col, cell_y_slot) と CSR 列配列を構築。
//      分岐・ループ・鎖長 < 2 時は structured_ok_ = false（block_jacobi_fallback）。
//    - LineSgsPreconditioner::build(): 5x5 対角・オフ対角ブロック組立および列ごとの Block-Thomas LU 分解
//    - LineSgsPreconditioner::apply_raw(): (D_x + L_x) D_x^{-1} (D_x + U_x) 前進・後退スイープ
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §6.2, §7.1
//    - docs/superpowers/specs/2026-11-26-unstructured-mesh-support-design.md §6.5, §7.5
//    - 立石敦 博士論文 (2015) 第4章 §4.1.5
// ============================================================================
#include "rans/time/line_sgs_preconditioner.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

#include "rans/core/parallel_for.hpp"

namespace rans {
namespace {
// Task 9: 列求解スクラッチ。従来は LineSgsPreconditioner の mutable メンバで、
// 列並列化するとスレッド間データ競合になるため thread_local（スレッド別）へ移行。
// 1 列の中の演算順序は従来と完全に同じ → ON/OFF・スレッド数に関係しなくビット一致。
struct LineScratch {
  std::vector<M5> b, l, u;                    // 5x5 ブロック三重対角の組立（build）
  std::vector<std::array<double, 5>> work;    // Block-Thomas 求(work)（solve）
  std::vector<double> rhs, sol;               // streamwise スイープの列ベクトル
};
inline LineScratch& line_scratch() {
  static thread_local LineScratch s;
  return s;
}

inline void compute_off_diag_block(const Primitive& w_nb, const double no[3],
                                   double area, double lc_f, double lv_f,
                                   double omega, const IdealGas& gas, M5& T) {
  M5 M;
  euler_flux_jacobian_matrix(w_nb, no, gas, M);
  for (std::size_t q = 0; q < 25; ++q) T[q] = 0.5 * area * M[q];
  const double off_shift = -(0.5 * omega * lc_f + lv_f);
  for (int r = 0; r < 5; ++r) {
    T[static_cast<std::size_t>(r * 5 + r)] += off_shift;
  }
}

}  // namespace

LineSgsPreconditioner::LineSgsPreconditioner(PrecondOptions opt, bool streamwise_sgs)
    : BlockJacobiPreconditioner(opt),
      streamwise_sgs_(streamwise_sgs),
      nsweeps_(opt.nsweeps > 1 ? opt.nsweeps : 1),
      scheme_(opt.scheme) {}

void LineSgsPreconditioner::ensure_line_cache(const Mesh& mesh) {
  if (line_cached_mesh_ == &mesh) return;
  line_cached_mesh_ = &mesh;
  structured_ok_ = false;
  rb_safe_ = false;
  uniform_x_fast_ = false;
  nx_ = 0;
  ny_ = 0;
  col_offsets_.clear();
  col_cells_.clear();
  cell_col_.clear();
  cell_y_slot_.clear();

  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (nc == 0) return;

  // 1) 非周期内面から壁法線面（|n_y| > |n_x| かつ |n_y| >= |n_z|）の無向隣接を構築。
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
    if (wn_deg[a] >= 2 || wn_deg[b] >= 2) return;  // 分岐あり → fallback
    wn_nb[a][static_cast<std::size_t>(wn_deg[a]++)] = f.neighbour;
    wn_nb[b][static_cast<std::size_t>(wn_deg[b]++)] = f.owner;
  }

  // 2) 端点（次数 <= 1）から単純鎖を抽出。孤立ループ（O グリッド等）は未訪問で検出して fallback。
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
    if (chain.size() < 2) return;  // ny <= 1 相当 → fallback
    // y 昇順（壁最寄り / 下端が y_slot = 0）に整列。
    const double y_front = mesh.cell_centroid[3 * static_cast<std::size_t>(chain.front()) + 1];
    const double y_back = mesh.cell_centroid[3 * static_cast<std::size_t>(chain.back()) + 1];
    if (y_front > y_back) std::reverse(chain.begin(), chain.end());
    chains.push_back(std::move(chain));
  }
  for (std::size_t c = 0; c < nc; ++c) {
    if (!visited[c]) return;  // 周期ループ等の閉鎖鎖あり → fallback
  }
  if (chains.size() < 2) return;

  // 3) 鎖を (z 層, 平均 x, 先頭セル ID) 昇順に並べ、構造格子の col = 0..nx-1 と一致させる。
  struct ChainMeta {
    std::size_t idx = 0;
    double mean_x = 0.0;
    double mean_z = 0.0;
    long long first_cell = 0;
  };
  std::vector<ChainMeta> meta(chains.size());
  double z_min = 0.0, z_max = 0.0, x_min = 0.0, x_max = 0.0;
  for (std::size_t i = 0; i < chains.size(); ++i) {
    double sx = 0.0, sz = 0.0;
    for (long long c : chains[i]) {
      sx += mesh.cell_centroid[3 * static_cast<std::size_t>(c)];
      sz += mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 2];
    }
    const double inv_n = 1.0 / static_cast<double>(chains[i].size());
    meta[i] = ChainMeta{i, sx * inv_n, sz * inv_n, chains[i].front()};
    if (i == 0) {
      x_min = x_max = meta[i].mean_x;
      z_min = z_max = meta[i].mean_z;
    } else {
      x_min = std::fmin(x_min, meta[i].mean_x);
      x_max = std::fmax(x_max, meta[i].mean_x);
      z_min = std::fmin(z_min, meta[i].mean_z);
      z_max = std::fmax(z_max, meta[i].mean_z);
    }
  }
  const double z_tol = 1e-9 * std::fmax(1.0, std::fmax(x_max - x_min, z_max - z_min));
  const bool multi_z = (z_max - z_min) > z_tol;
  std::sort(meta.begin(), meta.end(), [&](const ChainMeta& a, const ChainMeta& b) {
    if (multi_z && std::fabs(a.mean_z - b.mean_z) > z_tol) return a.mean_z < b.mean_z;
    if (std::fabs(a.mean_x - b.mean_x) > z_tol) return a.mean_x < b.mean_x;
    return a.first_cell < b.first_cell;
  });

  // 4) CSR 列配列と (cell_col_, cell_y_slot_) を確定。
  nx_ = static_cast<int>(chains.size());
  col_offsets_.resize(static_cast<std::size_t>(nx_) + 1, 0);
  col_cells_.resize(nc);
  cell_col_.assign(nc, -1);
  cell_y_slot_.assign(nc, -1);

  int max_len = 0;
  bool all_same_len = true;
  const std::size_t first_len = chains[meta[0].idx].size();
  int offset = 0;
  for (int col = 0; col < nx_; ++col) {
    const std::vector<long long>& ch = chains[meta[static_cast<std::size_t>(col)].idx];
    const int len = static_cast<int>(ch.size());
    if (ch.size() != first_len) all_same_len = false;
    if (len > max_len) max_len = len;
    col_offsets_[static_cast<std::size_t>(col)] = offset;
    for (int j = 0; j < len; ++j) {
      const long long c = ch[static_cast<std::size_t>(j)];
      col_cells_[static_cast<std::size_t>(offset + j)] = c;
      cell_col_[static_cast<std::size_t>(c)] = col;
      cell_y_slot_[static_cast<std::size_t>(c)] = j;
    }
    offset += len;
  }
  col_offsets_[static_cast<std::size_t>(nx_)] = offset;
  ny_ = max_len;

  // 構造 x-fast 矩形格子か判定（!streamwise_sgs_ の stride 高速経路判定用）。
  if (all_same_len) {
    uniform_x_fast_ = true;
    const std::size_t unx = static_cast<std::size_t>(nx_);
    const std::size_t uny = static_cast<std::size_t>(ny_);
    for (std::size_t i = 0; i < unx && uniform_x_fast_; ++i) {
      for (std::size_t j = 0; j < uny; ++j) {
        if (col_cells_[i * uny + j] != static_cast<long long>(i + unx * j)) {
          uniform_x_fast_ = false;
          break;
        }
      }
    }
  }

  // 5) y_minus_/y_plus_/x_minus_/x_plus_ を鎖・列情報から構築（添字算術なし）。
  y_minus_.assign(nc, LineEdge{});
  y_plus_.assign(nc, LineEdge{});
  x_minus_.assign(nc, LineEdge{});
  x_plus_.assign(nc, LineEdge{});

  for (int col = 0; col < nx_; ++col) {
    const int off = col_offsets_[static_cast<std::size_t>(col)];
    const int len = col_offsets_[static_cast<std::size_t>(col + 1)] - off;
    for (int j = 0; j < len; ++j) {
      const std::size_t c = static_cast<std::size_t>(col_cells_[static_cast<std::size_t>(off + j)]);
      const long long prev_y =
          (j > 0) ? col_cells_[static_cast<std::size_t>(off + j - 1)] : -1;
      const long long next_y =
          (j + 1 < len) ? col_cells_[static_cast<std::size_t>(off + j + 1)] : -1;
      for (std::size_t p = topo_->cell_face_ptr[c]; p < topo_->cell_face_ptr[c + 1]; ++p) {
        const CellFaceEdge& e = topo_->cell_face_edges[p];
        if (e.other < 0) continue;
        if (e.face >= mesh.n_interior_faces) continue;  // 周期面は鎖・x 掃引から除外
        if (e.other == prev_y) {
          y_minus_[c] = LineEdge{e.face, e.other, e.sign};
        } else if (e.other == next_y) {
          y_plus_[c] = LineEdge{e.face, e.other, e.sign};
        } else {
          const int nb_col = cell_col_[static_cast<std::size_t>(e.other)];
          if (nb_col < col) {
            if (x_minus_[c].face < 0 || nb_col == col - 1) {
              x_minus_[c] = LineEdge{e.face, e.other, e.sign};
            }
          } else if (nb_col > col) {
            if (x_plus_[c].face < 0 || nb_col == col + 1) {
              x_plus_[c] = LineEdge{e.face, e.other, e.sign};
            }
          }
        }
      }
    }
  }
  rb_safe_ = true;
  for (int col = 0; col < nx_ && rb_safe_; ++col) {
    const int off = col_offsets_[static_cast<std::size_t>(col)];
    const int len = col_offsets_[static_cast<std::size_t>(col + 1)] - off;
    for (int j = 0; j < len; ++j) {
      const std::size_t c = static_cast<std::size_t>(col_cells_[static_cast<std::size_t>(off + j)]);
      if (x_minus_[c].other >= 0 &&
          (cell_col_[static_cast<std::size_t>(x_minus_[c].other)] & 1) == (col & 1)) {
        rb_safe_ = false;
        break;
      }
      if (x_plus_[c].other >= 0 &&
          (cell_col_[static_cast<std::size_t>(x_plus_[c].other)] & 1) == (col & 1)) {
        rb_safe_ = false;
        break;
      }
    }
  }
  structured_ok_ = true;
}

void LineSgsPreconditioner::build(const Mesh& mesh, const IdealGas& gas,
                                  const StateField&, std::span<const Primitive> prim,
                                  const std::vector<double>* mu_eff,
                                  const std::vector<double>* kappa_eff,
                                  double ptc_diag) {
  build_scalar_diags(mesh, gas, prim, mu_eff, kappa_eff, ptc_diag);
  ensure_line_cache(mesh);
  // 鎖検出に成功した列は line_Bp_inv_ を使うため bdiag_inv_ の逆行列は
  // 不要。blocks 組立と逆行列計算の分岐は列分解直後に line_ok_ で振り分ける。
  build_block_diags(mesh, gas, prim, ptc_diag, !structured_ok_);

  if (!structured_ok_) {
    line_ok_.clear();
    return;
  }

  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const std::size_t unx = static_cast<std::size_t>(nx_);
  line_K_.resize(nc);
  line_U_.resize(nc);
  line_Bp_inv_.resize(nc);
  if (streamwise_sgs_) {
    line_Lx_.resize(nc);
    line_Ux_.resize(nc);
    const bool need_ly = scheme_ == StreamScheme::RedBlackGS || nsweeps_ > 1;
    if (need_ly) line_Ly_.resize(nc);
  } else {
    line_Lx_.clear();
    line_Ux_.clear();
    line_Ly_.clear();
  }
  line_ok_.assign(unx, 0);

  auto eval_edge = [&](const LineEdge& ed, M5& out_blk) {
    m5_zero(out_blk);
    if (ed.face < 0) return;
    const std::size_t fi = static_cast<std::size_t>(ed.face);
    const FaceGeom& f = mesh.faces[fi];
    const double no[3] = {ed.sign * f.normal[0], ed.sign * f.normal[1], ed.sign * f.normal[2]};
    compute_off_diag_block(prim[static_cast<std::size_t>(ed.other)], no, f.area,
                           lc_[fi], lv_[fi], opt_.omega, gas, out_blk);
  };

  // Task 9: 列 i が書くのは自列範囲（col_offsets_[i]..col_offsets_[i+1] と line_ok_[i]）だけ。
  // 組立・分解は thread_local scratch を使い、列内の演算順序も従来と同一 → ビット一致。
  auto build_col = [&](int i) {
    const std::size_t col_off = static_cast<std::size_t>(col_offsets_[static_cast<std::size_t>(i)]);
    const int len = col_offsets_[static_cast<std::size_t>(i + 1)] -
                    col_offsets_[static_cast<std::size_t>(i)];
    const std::size_t ulen = static_cast<std::size_t>(len);
    LineScratch& sc = line_scratch();
    if (sc.b.size() < ulen) {
      sc.b.resize(ulen);
      sc.l.resize(ulen);
      sc.u.resize(ulen);
    }
    for (int j = 0; j < len; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = static_cast<std::size_t>(col_cells_[col_off + uj]);
      sc.b[uj] = bdiag_[c];
      eval_edge(y_minus_[c], sc.l[uj]);
      eval_edge(y_plus_[c], sc.u[uj]);
      line_U_[col_off + uj] = sc.u[uj];
      if (streamwise_sgs_) {
        eval_edge(x_minus_[c], line_Lx_[col_off + uj]);
        eval_edge(x_plus_[c], line_Ux_[col_off + uj]);
        if (scheme_ == StreamScheme::RedBlackGS || nsweeps_ > 1)
          eval_edge(y_minus_[c], line_Ly_[col_off + uj]);
      }
    }
    line_ok_[static_cast<std::size_t>(i)] =
        factor_block_tridiagonal(len, sc.b.data(), sc.l.data(), sc.u.data(), &line_K_[col_off],
                                 &line_Bp_inv_[col_off])
            ? 1
            : 0;
  };
  if (parallel_columns_) {
    parallel_for_heavy(0, static_cast<long long>(nx_),
                       [&](long long i) { build_col(static_cast<int>(i)); });
  } else {
    for (int i = 0; i < nx_; ++i) build_col(i);
  }

  // 列分解に失敗した列（line_ok_[i] == 0）のみ、フォールバック経路で使う bdiag_inv_ を計算する。
  for (int i = 0; i < nx_; ++i) {
    if (line_ok_[static_cast<std::size_t>(i)]) continue;
    const std::size_t col_off = static_cast<std::size_t>(col_offsets_[static_cast<std::size_t>(i)]);
    const int len = col_offsets_[static_cast<std::size_t>(i + 1)] -
                    col_offsets_[static_cast<std::size_t>(i)];
    for (int j = 0; j < len; ++j) {
      const std::size_t c =
          static_cast<std::size_t>(col_cells_[col_off + static_cast<std::size_t>(j)]);
      if (!m5_inverse(bdiag_[c], bdiag_inv_[c])) {
        m5_zero(bdiag_inv_[c]);
        for (int r = 0; r < 5; ++r) {
          bdiag_inv_[c][static_cast<std::size_t>(r * 5 + r)] = diag_inv_[c];
        }
      }
    }
  }
}

void LineSgsPreconditioner::solve_col(int i, const double* col_rhs, double* col_out) const {
  constexpr int NV = 5;
  const std::size_t ui = static_cast<std::size_t>(i);
  const std::size_t col_off = static_cast<std::size_t>(col_offsets_[ui]);
  const int len = col_offsets_[ui + 1] - col_offsets_[ui];
  const std::size_t ulen = static_cast<std::size_t>(len);
  if (line_ok_[ui]) {
    LineScratch& sc = line_scratch();
    if (sc.work.size() < ulen) sc.work.resize(ulen);
    solve_block_tridiagonal(len, &line_K_[col_off], &line_U_[col_off],
                            &line_Bp_inv_[col_off], col_rhs, NV, col_out,
                            sc.work.data());
  } else {
    for (int j = 0; j < len; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = static_cast<std::size_t>(col_cells_[col_off + uj]);
      m5_vec(bdiag_inv_[c], &col_rhs[NV * uj], &col_out[NV * uj]);
    }
  }
}

void LineSgsPreconditioner::apply_raw(std::span<const double> rhs,
                                      std::vector<double>& out) const {
  if (!structured_ok_ || line_Bp_inv_.size() != diag_.size()) {
    BlockJacobiPreconditioner::apply_raw(rhs, out);
    return;
  }
  out.resize(rhs.size());
  constexpr int NV = 5;
  const std::size_t unx = static_cast<std::size_t>(nx_);
  const std::size_t uny = static_cast<std::size_t>(ny_);

  if (!streamwise_sgs_ || line_Lx_.size() != diag_.size() || line_Ux_.size() != diag_.size()) {
    const std::size_t stride = static_cast<std::size_t>(NV) * unx;
    auto apply_col = [&](long long il) {
      const std::size_t ui = static_cast<std::size_t>(il);
      const std::size_t col_off = static_cast<std::size_t>(col_offsets_[ui]);
      const int len = col_offsets_[ui + 1] - col_offsets_[ui];
      const std::size_t ulen = static_cast<std::size_t>(len);
      if (uniform_x_fast_ && line_ok_[ui]) {
        LineScratch& sc = line_scratch();
        if (sc.work.size() < ulen) sc.work.resize(ulen);
        solve_block_tridiagonal(len, &line_K_[col_off], &line_U_[col_off],
                                &line_Bp_inv_[col_off], &rhs[NV * ui], stride,
                                &out[NV * ui], sc.work.data());
      } else if (line_ok_[ui]) {
        LineScratch& sc = line_scratch();
        if (sc.rhs.size() < ulen * NV) {
          sc.rhs.resize(ulen * NV);
          sc.sol.resize(ulen * NV);
        }
        if (sc.work.size() < ulen) sc.work.resize(ulen);
        for (int j = 0; j < len; ++j) {
          const std::size_t uj = static_cast<std::size_t>(j);
          const std::size_t c = static_cast<std::size_t>(col_cells_[col_off + uj]);
          for (int k = 0; k < NV; ++k) sc.rhs[NV * uj + k] = rhs[NV * c + k];
        }
        solve_block_tridiagonal(len, &line_K_[col_off], &line_U_[col_off],
                                &line_Bp_inv_[col_off], sc.rhs.data(), NV,
                                sc.sol.data(), sc.work.data());
        for (int j = 0; j < len; ++j) {
          const std::size_t uj = static_cast<std::size_t>(j);
          const std::size_t c = static_cast<std::size_t>(col_cells_[col_off + uj]);
          for (int k = 0; k < NV; ++k) out[NV * c + k] = sc.sol[NV * uj + k];
        }
      } else {
        for (int j = 0; j < len; ++j) {
          const std::size_t c =
              static_cast<std::size_t>(col_cells_[col_off + static_cast<std::size_t>(j)]);
          m5_vec(bdiag_inv_[c], &rhs[NV * c], &out[NV * c]);
        }
      }
    };
    if (parallel_columns_) {
      parallel_for_heavy(0, static_cast<long long>(nx_), apply_col);
    } else {
      for (int i = 0; i < nx_; ++i) apply_col(static_cast<long long>(i));
    }
    return;
  }

  if (scheme_ == StreamScheme::RedBlackGS && rb_safe_) {
    rbgs_sweep_first(rhs.data(), out.data());
    for (int s = 1; s < nsweeps_; ++s) rbgs_sweep(rhs.data(), out.data());
    return;
  }

  LineScratch& sc = line_scratch();
  if (sc.rhs.size() < uny * NV) {
    sc.rhs.resize(uny * NV);
    sc.sol.resize(uny * NV);
  }

  // Forward sweep (col = 0 .. nx-1): solve (D_x + L_x) x^* = rhs
  for (int i = 0; i < nx_; ++i) {
    const std::size_t ui = static_cast<std::size_t>(i);
    const std::size_t col_off = static_cast<std::size_t>(col_offsets_[ui]);
    const int len = col_offsets_[ui + 1] - col_offsets_[ui];
    for (int j = 0; j < len; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = static_cast<std::size_t>(col_cells_[col_off + uj]);
      const double* rj = &rhs[NV * c];
      double* dst = &sc.rhs[NV * uj];
      const long long c_prev = x_minus_[c].other;
      if (c_prev >= 0) {
        double tmp[5];
        m5_vec(line_Lx_[col_off + uj], &out[NV * static_cast<std::size_t>(c_prev)], tmp);
        for (int k = 0; k < NV; ++k) dst[k] = rj[k] - tmp[k];
      } else {
        for (int k = 0; k < NV; ++k) dst[k] = rj[k];
      }
    }
    solve_col(i, sc.rhs.data(), sc.sol.data());
    for (int j = 0; j < len; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = static_cast<std::size_t>(col_cells_[col_off + uj]);
      for (int k = 0; k < NV; ++k) out[NV * c + k] = sc.sol[NV * uj + k];
    }
  }

  // Backward sweep (col = nx-2 .. 0): x_i = x^*_i - D_{x,i}^{-1} (U_{x,i} x_{other})
  for (int i = nx_ - 2; i >= 0; --i) {
    const std::size_t ui = static_cast<std::size_t>(i);
    const std::size_t col_off = static_cast<std::size_t>(col_offsets_[ui]);
    const int len = col_offsets_[ui + 1] - col_offsets_[ui];
    for (int j = 0; j < len; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = static_cast<std::size_t>(col_cells_[col_off + uj]);
      const long long c_next = x_plus_[c].other;
      if (c_next >= 0) {
        m5_vec(line_Ux_[col_off + uj], &out[NV * static_cast<std::size_t>(c_next)],
               &sc.rhs[NV * uj]);
      } else {
        for (int k = 0; k < NV; ++k) sc.rhs[NV * uj + k] = 0.0;
      }
    }
    solve_col(i, sc.rhs.data(), sc.sol.data());
    for (int j = 0; j < len; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = static_cast<std::size_t>(col_cells_[col_off + uj]);
      for (int k = 0; k < NV; ++k) out[NV * c + k] -= sc.sol[NV * uj + k];
    }
  }

  // S5.5 P2: 追加 SGS スイープ（nsweeps>1 のときのみ・既定 1 では既存コードと同一実行）。
  if (nsweeps_ > 1 && line_Ly_.size() == diag_.size()) {
    for (int s = 1; s < nsweeps_; ++s) {
      for (int i = 0; i < nx_; ++i) gs_col_full(i, rhs.data(), out.data());
      for (int i = nx_ - 2; i >= 0; --i) gs_col_full(i, rhs.data(), out.data());
    }
  }
}

void LineSgsPreconditioner::gs_col_full(int i, const double* rhs, double* out) const {
  constexpr int NV = 5;
  const std::size_t ui = static_cast<std::size_t>(i);
  const std::size_t col_off = static_cast<std::size_t>(col_offsets_[ui]);
  const int len = col_offsets_[ui + 1] - col_offsets_[ui];
  const std::size_t ulen = static_cast<std::size_t>(len);
  LineScratch& sc = line_scratch();
  if (sc.rhs.size() < ulen * NV) {
    sc.rhs.resize(ulen * NV);
    sc.sol.resize(ulen * NV);
  }
  for (int j = 0; j < len; ++j) {
    const std::size_t uj = static_cast<std::size_t>(j);
    const std::size_t c = static_cast<std::size_t>(col_cells_[col_off + uj]);
    double* dst = &sc.rhs[NV * uj];
    for (int k = 0; k < NV; ++k) dst[k] = rhs[NV * c + k];
    double tmp[NV];
    const long long c_prev = x_minus_[c].other;
    if (c_prev >= 0) {
      m5_vec(line_Lx_[col_off + uj], &out[NV * static_cast<std::size_t>(c_prev)], tmp);
      for (int k = 0; k < NV; ++k) dst[k] -= tmp[k];
    }
    const long long c_next = x_plus_[c].other;
    if (c_next >= 0) {
      m5_vec(line_Ux_[col_off + uj], &out[NV * static_cast<std::size_t>(c_next)], tmp);
      for (int k = 0; k < NV; ++k) dst[k] -= tmp[k];
    }
    m5_vec(bdiag_[c], &out[NV * c], tmp);
    for (int k = 0; k < NV; ++k) dst[k] -= tmp[k];
    if (j > 0) {
      const std::size_t c_ym = static_cast<std::size_t>(col_cells_[col_off + uj - 1]);
      m5_vec(line_Ly_[col_off + uj], &out[NV * c_ym], tmp);
      for (int k = 0; k < NV; ++k) dst[k] -= tmp[k];
    }
    if (j + 1 < len) {
      const std::size_t c_yp = static_cast<std::size_t>(col_cells_[col_off + uj + 1]);
      m5_vec(line_U_[col_off + uj], &out[NV * c_yp], tmp);
      for (int k = 0; k < NV; ++k) dst[k] -= tmp[k];
    }
  }
  solve_col(i, sc.rhs.data(), sc.sol.data());
  for (int j = 0; j < len; ++j) {
    const std::size_t uj = static_cast<std::size_t>(j);
    const std::size_t c = static_cast<std::size_t>(col_cells_[col_off + uj]);
    for (int k = 0; k < NV; ++k) out[NV * c + k] += sc.sol[NV * uj + k];
  }
}

void LineSgsPreconditioner::rbgs_sweep_first(const double* rhs, double* out) const {
  constexpr int NV = 5;
  // Color 0 (even columns): initial out == 0, so solve D_y x_i = rhs_i directly.
  const long long n_even = (static_cast<long long>(nx_) + 1) / 2;
  parallel_for_heavy(0, n_even, [&](long long il) {
    const int i = 2 * static_cast<int>(il);
    const std::size_t ui = static_cast<std::size_t>(i);
    const std::size_t col_off = static_cast<std::size_t>(col_offsets_[ui]);
    const int len = col_offsets_[ui + 1] - col_offsets_[ui];
    const std::size_t ulen = static_cast<std::size_t>(len);
    LineScratch& sc = line_scratch();
    if (sc.rhs.size() < ulen * NV) {
      sc.rhs.resize(ulen * NV);
      sc.sol.resize(ulen * NV);
    }
    for (int j = 0; j < len; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = static_cast<std::size_t>(col_cells_[col_off + uj]);
      for (int k = 0; k < NV; ++k) sc.rhs[NV * uj + k] = rhs[NV * c + k];
    }
    solve_col(i, sc.rhs.data(), sc.sol.data());
    for (int j = 0; j < len; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = static_cast<std::size_t>(col_cells_[col_off + uj]);
      for (int k = 0; k < NV; ++k) out[NV * c + k] = sc.sol[NV * uj + k];
    }
  });
  // Color 1 (odd columns): self-column out == 0, only x-neighbours (even columns) are nonzero.
  const long long n_odd = static_cast<long long>(nx_) / 2;
  parallel_for_heavy(0, n_odd, [&](long long il) {
    const int i = 1 + 2 * static_cast<int>(il);
    const std::size_t ui = static_cast<std::size_t>(i);
    const std::size_t col_off = static_cast<std::size_t>(col_offsets_[ui]);
    const int len = col_offsets_[ui + 1] - col_offsets_[ui];
    const std::size_t ulen = static_cast<std::size_t>(len);
    LineScratch& sc = line_scratch();
    if (sc.rhs.size() < ulen * NV) {
      sc.rhs.resize(ulen * NV);
      sc.sol.resize(ulen * NV);
    }
    for (int j = 0; j < len; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = static_cast<std::size_t>(col_cells_[col_off + uj]);
      double* dst = &sc.rhs[NV * uj];
      for (int k = 0; k < NV; ++k) dst[k] = rhs[NV * c + k];
      double tmp[NV];
      const long long c_prev = x_minus_[c].other;
      if (c_prev >= 0) {
        m5_vec(line_Lx_[col_off + uj], &out[NV * static_cast<std::size_t>(c_prev)], tmp);
        for (int k = 0; k < NV; ++k) dst[k] -= tmp[k];
      }
      const long long c_next = x_plus_[c].other;
      if (c_next >= 0) {
        m5_vec(line_Ux_[col_off + uj], &out[NV * static_cast<std::size_t>(c_next)], tmp);
        for (int k = 0; k < NV; ++k) dst[k] -= tmp[k];
      }
    }
    solve_col(i, sc.rhs.data(), sc.sol.data());
    for (int j = 0; j < len; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = static_cast<std::size_t>(col_cells_[col_off + uj]);
      for (int k = 0; k < NV; ++k) out[NV * c + k] = sc.sol[NV * uj + k];
    }
  });
}

void LineSgsPreconditioner::rbgs_sweep(const double* rhs, double* out) const {
  for (int color = 0; color < 2; ++color) {
    const long long ncol = (static_cast<long long>(nx_) - color + 1) / 2;
    parallel_for_heavy(0, ncol, [&](long long il) {
      gs_col_full(color + 2 * static_cast<int>(il), rhs, out);
    });
  }
}

}  // namespace rans
