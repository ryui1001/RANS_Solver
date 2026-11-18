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

namespace rans {
namespace {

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
    : BlockJacobiPreconditioner(opt), streamwise_sgs_(streamwise_sgs) {}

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
  build_block_diags(mesh, gas, prim, ptc_diag);
  ensure_line_cache(mesh);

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
    line_rhs_scratch_.resize(uny * 5);
    line_sol_scratch_.resize(uny * 5);
  } else {
    line_Lx_.clear();
    line_Ux_.clear();
  }
  line_ok_.assign(unx, 0);
  line_work_.resize(uny);
  b_scratch_.resize(uny);
  l_scratch_.resize(uny);
  u_scratch_.resize(uny);

  auto eval_edge = [&](const LineEdge& ed, M5& out_blk) {
    m5_zero(out_blk);
    if (ed.face < 0) return;
    const std::size_t fi = static_cast<std::size_t>(ed.face);
    const FaceGeom& f = mesh.faces[fi];
    const double no[3] = {ed.sign * f.normal[0], ed.sign * f.normal[1], ed.sign * f.normal[2]};
    compute_off_diag_block(prim[static_cast<std::size_t>(ed.other)], no, f.area,
                           lc_[fi], lv_[fi], opt_.omega, gas, out_blk);
  };

  for (int i = 0; i < nx_; ++i) {
    const std::size_t col_off = static_cast<std::size_t>(i) * uny;
    for (int j = 0; j < ny_; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = static_cast<std::size_t>(i) + unx * uj;
      b_scratch_[uj] = bdiag_[c];
      eval_edge(y_minus_[c], l_scratch_[uj]);
      eval_edge(y_plus_[c], u_scratch_[uj]);
      line_U_[col_off + uj] = u_scratch_[uj];
      if (streamwise_sgs_) {
        eval_edge(x_minus_[c], line_Lx_[col_off + uj]);
        eval_edge(x_plus_[c], line_Ux_[col_off + uj]);
      }
    }
    line_ok_[static_cast<std::size_t>(i)] =
        factor_block_tridiagonal(ny_, b_scratch_.data(), l_scratch_.data(),
                                 u_scratch_.data(), &line_K_[col_off],
                                 &line_Bp_inv_[col_off])
            ? 1
            : 0;
  }
}

void LineSgsPreconditioner::solve_col(int i, const double* col_rhs, double* col_out) const {
  constexpr int NV = 5;
  const std::size_t ui = static_cast<std::size_t>(i);
  const std::size_t unx = static_cast<std::size_t>(nx_);
  const std::size_t uny = static_cast<std::size_t>(ny_);
  const std::size_t col_off = ui * uny;
  if (line_ok_[ui]) {
    solve_block_tridiagonal(ny_, &line_K_[col_off], &line_U_[col_off],
                            &line_Bp_inv_[col_off], col_rhs, NV, col_out,
                            line_work_.data());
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
    const std::size_t stride = static_cast<std::size_t>(NV) * unx;
    for (int i = 0; i < nx_; ++i) {
      const std::size_t ui = static_cast<std::size_t>(i);
      if (line_ok_[ui]) {
        const std::size_t col_off = ui * uny;
        solve_block_tridiagonal(ny_, &line_K_[col_off], &line_U_[col_off],
                                &line_Bp_inv_[col_off], &rhs[NV * ui], stride,
                                &out[NV * ui], line_work_.data());
      } else {
        for (int j = 0; j < ny_; ++j) {
          const std::size_t c = ui + unx * static_cast<std::size_t>(j);
          m5_vec(bdiag_inv_[c], &rhs[NV * c], &out[NV * c]);
        }
      }
    }
    return;
  }

  // Forward sweep (i = 0 .. nx-1): solve (D_x + L_x) x^* = rhs
  for (int i = 0; i < nx_; ++i) {
    const std::size_t ui = static_cast<std::size_t>(i);
    const std::size_t col_off = ui * uny;
    for (int j = 0; j < ny_; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = ui + unx * uj;
      const double* rj = &rhs[NV * c];
      double* dst = &line_rhs_scratch_[NV * uj];
      if (i > 0) {
        double tmp[5];
        const std::size_t c_prev = (ui - 1) + unx * uj;
        m5_vec(line_Lx_[col_off + uj], &out[NV * c_prev], tmp);
        for (int k = 0; k < NV; ++k) dst[k] = rj[k] - tmp[k];
      } else {
        for (int k = 0; k < NV; ++k) dst[k] = rj[k];
      }
    }
    solve_col(i, line_rhs_scratch_.data(), line_sol_scratch_.data());
    for (int j = 0; j < ny_; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = ui + unx * uj;
      for (int k = 0; k < NV; ++k) out[NV * c + k] = line_sol_scratch_[NV * uj + k];
    }
  }

  // Backward sweep (i = nx-2 .. 0): x_i = x^*_i - D_{x,i}^{-1} (U_{x,i} x_{i+1})
  for (int i = nx_ - 2; i >= 0; --i) {
    const std::size_t ui = static_cast<std::size_t>(i);
    const std::size_t col_off = ui * uny;
    for (int j = 0; j < ny_; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c_next = (ui + 1) + unx * uj;
      m5_vec(line_Ux_[col_off + uj], &out[NV * c_next], &line_rhs_scratch_[NV * uj]);
    }
    solve_col(i, line_rhs_scratch_.data(), line_sol_scratch_.data());
    for (int j = 0; j < ny_; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = ui + unx * uj;
      for (int k = 0; k < NV; ++k) out[NV * c + k] -= line_sol_scratch_[NV * uj + k];
    }
  }
}

}  // namespace rans
