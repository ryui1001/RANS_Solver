// ============================================================================
// ① 役割 (Role):
//    壁法線 Block-Thomas + 主流方向対称 Line-SGS 前処理器の構築・LU 分解・前後進スイープ実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - LineSgsPreconditioner::build(): 5x5 対角・オフ対角ブロック組立および列ごとの Block-Thomas LU 分解
//    - LineSgsPreconditioner::apply_raw(): (D_x + L_x) D_x^{-1} (D_x + U_x) 前進・後退スイープ
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.5
// ============================================================================
#include "rans/time/line_sgs_preconditioner.hpp"

#include <cmath>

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
  nx_ = 0;
  ny_ = 0;

  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (nc == 0) return;

  double ymin = mesh.cell_centroid[1];
  double ymax = ymin;
  for (std::size_t c = 0; c < nc; ++c) {
    ymin = std::fmin(ymin, mesh.cell_centroid[3 * c + 1]);
    ymax = std::fmax(ymax, mesh.cell_centroid[3 * c + 1]);
  }
  const double tol = 1e-9 * std::fmax(1.0, ymax - ymin);
  int count = 0;
  for (std::size_t c = 0; c < nc; ++c) {
    if (std::fabs(mesh.cell_centroid[3 * c + 1] - ymin) <= tol) ++count;
  }
  if (count <= 1 || nc % static_cast<std::size_t>(count) != 0) return;
  nx_ = count;
  ny_ = static_cast<int>(nc / static_cast<std::size_t>(count));
  if (ny_ <= 1) return;

  y_minus_.assign(nc, LineEdge{});
  y_plus_.assign(nc, LineEdge{});
  x_minus_.assign(nc, LineEdge{});
  x_plus_.assign(nc, LineEdge{});

  const long long lnx = static_cast<long long>(nx_);
  for (std::size_t c = 0; c < nc; ++c) {
    const long long lc_id = static_cast<long long>(c);
    for (const CellFace& e : cf_[c]) {
      if (e.other < 0) continue;
      const FaceGeom& f = mesh.faces[static_cast<std::size_t>(e.face)];
      const double ax = std::fabs(f.normal[0]);
      const double ay = std::fabs(f.normal[1]);
      if (ay > ax) {
        if (e.other == lc_id - lnx) y_minus_[c] = LineEdge{e.face, e.other, e.sign};
        else if (e.other == lc_id + lnx) y_plus_[c] = LineEdge{e.face, e.other, e.sign};
      } else if (ax > ay) {
        if (e.other == lc_id - 1) x_minus_[c] = LineEdge{e.face, e.other, e.sign};
        else if (e.other == lc_id + 1) x_plus_[c] = LineEdge{e.face, e.other, e.sign};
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
  // 構造格子で列分解に成功したセルは line_Bp_inv_ を使うため bdiag_inv_ の逆行列は
  // 不要。blocks 組立と逆行列計算の分岐は列分解直後に line_ok_ で振り分ける。
  build_block_diags(mesh, gas, prim, ptc_diag, !structured_ok_);

  if (!structured_ok_) {
    line_ok_.clear();
    return;
  }

  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const std::size_t unx = static_cast<std::size_t>(nx_);
  const std::size_t uny = static_cast<std::size_t>(ny_);
  line_K_.resize(nc);
  line_U_.resize(nc);
  line_Bp_inv_.resize(nc);
  if (streamwise_sgs_) {
    line_Lx_.resize(nc);
    line_Ux_.resize(nc);
    // 残差評価（gs_col_full）は元の y 対下ブロックが必要（既存 SGS の既定 nsweeps=1 では
    // 高速経路のみなのでメモリ確保しない）。対上是 line_U_ が factor 非変性の元ブロック
    // なので流用可。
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

  // Task 9: 列 i が書くのは自列範囲（line_K_/U_/Bp_inv_/Lx_/Ux_ の col_off 領域と
  // line_ok_[i]）だけ。組立・分解は thread_local（スレッド別）scratch を使い、
  // 列内の演算順序も従来と同一 → 列並列でもビット一致・スレッド数非依存。
  auto build_col = [&](int i) {
    LineScratch& sc = line_scratch();
    if (sc.b.size() < uny) {
      sc.b.resize(uny);
      sc.l.resize(uny);
      sc.u.resize(uny);
    }
    const std::size_t col_off = static_cast<std::size_t>(i) * uny;
    for (int j = 0; j < ny_; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = static_cast<std::size_t>(i) + unx * uj;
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
        factor_block_tridiagonal(ny_, sc.b.data(), sc.l.data(), sc.u.data(), &line_K_[col_off],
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

  // 列分解に失敗した列（line_ok_[i] == 0）のみ、フォールバック経路で使う bdiag_inv_ を
  // 計算する（成功列は line_Bp_inv_ を使うため不要）。
  for (int i = 0; i < nx_; ++i) {
    if (line_ok_[static_cast<std::size_t>(i)]) continue;
    for (int j = 0; j < ny_; ++j) {
      const std::size_t c = static_cast<std::size_t>(i) + unx * static_cast<std::size_t>(j);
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
  const std::size_t unx = static_cast<std::size_t>(nx_);
  const std::size_t uny = static_cast<std::size_t>(ny_);
  const std::size_t col_off = ui * uny;
  if (line_ok_[ui]) {
    LineScratch& sc = line_scratch();
    if (sc.work.size() < uny) sc.work.resize(uny);
    solve_block_tridiagonal(ny_, &line_K_[col_off], &line_U_[col_off],
                            &line_Bp_inv_[col_off], col_rhs, NV, col_out,
                            sc.work.data());
  } else {
    for (int j = 0; j < ny_; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = ui + unx * uj;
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
    // Task 9: 壁法線列求解のみ（列間結合なし）→ 列単位で並列化できる。
    // 列 i は out の自分専用の範囲だけ書き、列内 Block-Thomas の演算順も不変なので
    // ON/OFF・スレッド数に関係なくビット一致。
    const std::size_t stride = static_cast<std::size_t>(NV) * unx;
    auto apply_col = [&](long long il) {
      const std::size_t ui = static_cast<std::size_t>(il);
      if (line_ok_[ui]) {
        LineScratch& sc = line_scratch();
        if (sc.work.size() < uny) sc.work.resize(uny);
        const std::size_t col_off = ui * uny;
        solve_block_tridiagonal(ny_, &line_K_[col_off], &line_U_[col_off],
                                &line_Bp_inv_[col_off], &rhs[NV * ui], stride,
                                &out[NV * ui], sc.work.data());
      } else {
        for (int j = 0; j < ny_; ++j) {
          const std::size_t c = ui + unx * static_cast<std::size_t>(j);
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

  // S5.5 P3: RedBlackGS（x 列 2 色・同色列独立で列並列・TCPGS 系）。既存 SGS とは
  // 選択式で併存（既定 SymmetricLineGS のみ既存コード経路）。
  if (scheme_ == StreamScheme::RedBlackGS) {
    out.assign(rhs.size(), 0.0);
    for (int s = 0; s < nsweeps_; ++s) rbgs_sweep(rhs.data(), out.data());
    return;
  }

  LineScratch& sc = line_scratch();
  if (sc.rhs.size() < uny * NV) {
    sc.rhs.resize(uny * NV);
    sc.sol.resize(uny * NV);
  }

  // Forward sweep (i = 0 .. nx-1): solve (D_x + L_x) x^* = rhs
  for (int i = 0; i < nx_; ++i) {
    const std::size_t ui = static_cast<std::size_t>(i);
    const std::size_t col_off = ui * uny;
    for (int j = 0; j < ny_; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = ui + unx * uj;
      const double* rj = &rhs[NV * c];
      double* dst = &sc.rhs[NV * uj];
      if (i > 0) {
        double tmp[5];
        const std::size_t c_prev = (ui - 1) + unx * uj;
        m5_vec(line_Lx_[col_off + uj], &out[NV * c_prev], tmp);
        for (int k = 0; k < NV; ++k) dst[k] = rj[k] - tmp[k];
      } else {
        for (int k = 0; k < NV; ++k) dst[k] = rj[k];
      }
    }
    solve_col(i, sc.rhs.data(), sc.sol.data());
    for (int j = 0; j < ny_; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = ui + unx * uj;
      for (int k = 0; k < NV; ++k) out[NV * c + k] = sc.sol[NV * uj + k];
    }
  }

  // Backward sweep (i = nx-2 .. 0): x_i = x^*_i - D_{x,i}^{-1} (U_{x,i} x_{i+1})
  for (int i = nx_ - 2; i >= 0; --i) {
    const std::size_t ui = static_cast<std::size_t>(i);
    const std::size_t col_off = ui * uny;
    for (int j = 0; j < ny_; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c_next = (ui + 1) + unx * uj;
      m5_vec(line_Ux_[col_off + uj], &out[NV * c_next], &sc.rhs[NV * uj]);
    }
    solve_col(i, sc.rhs.data(), sc.sol.data());
    for (int j = 0; j < ny_; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = ui + unx * uj;
      for (int k = 0; k < NV; ++k) out[NV * c + k] -= sc.sol[NV * uj + k];
    }
  }

  // S5.5 P2: 追加 SGS スイープ（nsweeps>1 のときのみ・既定 1 では既存コードと同一実行）。
  // 各スイープは現在の x に対する完全残差の Gauss-Seidel 更新で、sweep 0（上の高速経路）と
  // 同じ A x = rhs（A = 列の y 三重対角 + L_x/U_x 結合）への反復の続き。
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
  const std::size_t unx = static_cast<std::size_t>(nx_);
  const std::size_t uny = static_cast<std::size_t>(ny_);
  const std::size_t col_off = ui * uny;
  LineScratch& sc = line_scratch();
  if (sc.rhs.size() < uny * NV) {
    sc.rhs.resize(uny * NV);
    sc.sol.resize(uny * NV);
  }
  for (int j = 0; j < ny_; ++j) {
    const std::size_t uj = static_cast<std::size_t>(j);
    const std::size_t c = ui + unx * uj;
    double* dst = &sc.rhs[NV * uj];
    for (int k = 0; k < NV; ++k) dst[k] = rhs[NV * c + k];
    double tmp[NV];
    if (i > 0) {
      m5_vec(line_Lx_[col_off + uj], &out[NV * ((ui - 1) + unx * uj)], tmp);
      for (int k = 0; k < NV; ++k) dst[k] -= tmp[k];
    }
    if (i + 1 < nx_) {
      m5_vec(line_Ux_[col_off + uj], &out[NV * ((ui + 1) + unx * uj)], tmp);
      for (int k = 0; k < NV; ++k) dst[k] -= tmp[k];
    }
    m5_vec(bdiag_[c], &out[NV * c], tmp);
    for (int k = 0; k < NV; ++k) dst[k] -= tmp[k];
    if (j > 0) {
      m5_vec(line_Ly_[col_off + uj], &out[NV * (ui + unx * (uj - 1))], tmp);
      for (int k = 0; k < NV; ++k) dst[k] -= tmp[k];
    }
    if (j + 1 < ny_) {
      m5_vec(line_U_[col_off + uj], &out[NV * (ui + unx * (uj + 1))], tmp);
      for (int k = 0; k < NV; ++k) dst[k] -= tmp[k];
    }
  }
  solve_col(i, sc.rhs.data(), sc.sol.data());
  for (int j = 0; j < ny_; ++j) {
    const std::size_t uj = static_cast<std::size_t>(j);
    const std::size_t c = ui + unx * uj;
    for (int k = 0; k < NV; ++k) out[NV * c + k] += sc.sol[NV * uj + k];
  }
}

void LineSgsPreconditioner::rbgs_sweep(const double* rhs, double* out) const {
  // 列求解は SGS と同一の gs_col_full（完全残差の Gauss-Seidel 更新）。違いは走査順だけで、
  // i ≡ color (mod 2) の列のみ更新するため隣接列（i±1）は同一 phase 中不変 → 同色列が
  // 互いに独立 → phase 内を並列化しても決定論的・スレッド数非依存。
  for (int color = 0; color < 2; ++color) {
    const long long ncol = (static_cast<long long>(nx_) - color + 1) / 2;
    parallel_for_heavy(0, ncol, [&](long long il) {
      gs_col_full(color + 2 * static_cast<int>(il), rhs, out);
    });
  }
}

}  // namespace rans
