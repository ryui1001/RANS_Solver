// ============================================================================
// ① 役割 (Role):
//    NewtonPreconditioner 基底・無前処理・スカラー Jacobi・5x5 ブロック Jacobi の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - NewtonPreconditioner::apply_scaled(): D^{-1} M^{-1} S^{-1} 変換
//    - ScalarJacobiPreconditioner, BlockJacobiPreconditioner: 面スペクトル半径 λ_c, λ_v と
//      Weiss-Smith 予調整付き 5x5 対角ブロックの構築・反転
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.4, §4.1.5
// ============================================================================
#include "rans/time/newton_preconditioner.hpp"

#include <cmath>

#include "rans/core/parallel_for.hpp"

namespace rans {

void NewtonPreconditioner::apply_scaled(std::span<const double> rhs,
                                        std::span<const double> row_weight,
                                        const double col_scale[5],
                                        std::vector<double>& out,
                                        std::vector<double>& scratch) const {
  const std::size_t nc = row_weight.size();
  scratch.resize(rhs.size());
  parallel_for(0, static_cast<long long>(nc), [&](long long ci) {
    const std::size_t cell = static_cast<std::size_t>(ci);
    const double inv_rw = 1.0 / row_weight[cell];
    for (int k = 0; k < 5; ++k) {
      const std::size_t i = 5 * cell + static_cast<std::size_t>(k);
      scratch[i] = rhs[i] * inv_rw;
    }
  });
  apply_raw(scratch, out);
  parallel_for(0, static_cast<long long>(nc), [&](long long ci) {
    const std::size_t cell = static_cast<std::size_t>(ci);
    for (int k = 0; k < 5; ++k) {
      const std::size_t i = 5 * cell + static_cast<std::size_t>(k);
      out[i] /= col_scale[k];
    }
  });
}

ScalarJacobiPreconditioner::ScalarJacobiPreconditioner(PrecondOptions opt) : opt_(opt) {}

void ScalarJacobiPreconditioner::ensure_face_cache(const Mesh& mesh) {
  const long long n_faces = static_cast<long long>(mesh.faces.size());
  if (cached_mesh_ == &mesh && cached_cells_ == mesh.n_cells && cached_faces_ == n_faces) {
    return;
  }
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  cf_.assign(nc, {});
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    cf_[static_cast<std::size_t>(f.owner)].push_back(CellFace{fi, f.neighbour, 1.0});
    cf_[static_cast<std::size_t>(f.neighbour)].push_back(CellFace{fi, f.owner, -1.0});
  }
  std::vector<long long> periodic_other(static_cast<std::size_t>(n_faces), -1);
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    if (pp.cell_a != pp.cell_b) {
      periodic_other[static_cast<std::size_t>(pp.face_a)] = pp.cell_b;
      periodic_other[static_cast<std::size_t>(pp.face_b)] = pp.cell_a;
    }
  }
  for (long long fi = mesh.n_interior_faces; fi < n_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    const long long other = periodic_other[static_cast<std::size_t>(fi)];
    cf_[static_cast<std::size_t>(f.owner)].push_back(CellFace{fi, other, 1.0});
  }
  cached_mesh_ = &mesh;
  cached_cells_ = mesh.n_cells;
  cached_faces_ = n_faces;
}

void ScalarJacobiPreconditioner::build_scalar_diags(const Mesh& mesh, const IdealGas& gas,
                                                      std::span<const Primitive> prim,
                                                      const std::vector<double>* mu_eff,
                                                      const std::vector<double>* kappa_eff,
                                                      double ptc_diag) {
  ensure_face_cache(mesh);
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const std::size_t nf = mesh.faces.size();
  const bool has_visc = (mu_eff != nullptr && kappa_eff != nullptr &&
                         mu_eff->size() == nc && kappa_eff->size() == nc);
  const double cp = gas.cp();
  const double gamma = gas.gamma();

  lc_.assign(nf, 0.0);
  lv_.assign(nf, 0.0);
  parallel_for(0, static_cast<long long>(nf), [&](long long fi_ll) {
    const std::size_t fi = static_cast<std::size_t>(fi_ll);
    const FaceGeom& f = mesh.faces[fi];
    const std::size_t a = static_cast<std::size_t>(f.owner);
    const Primitive& wa = prim[a];
    double wave = std::fabs(wa.u * f.normal[0] + wa.v * f.normal[1] + wa.w * f.normal[2]) + wa.a;
    double rho_min = wa.rho;
    double mu_f = has_visc ? (*mu_eff)[a] : 0.0;
    double kappa_f = has_visc ? (*kappa_eff)[a] : 0.0;
    if (f.neighbour >= 0) {
      const std::size_t b = static_cast<std::size_t>(f.neighbour);
      const Primitive& wb = prim[b];
      wave = std::fmax(
          wave, std::fabs(wb.u * f.normal[0] + wb.v * f.normal[1] + wb.w * f.normal[2]) + wb.a);
      rho_min = std::fmin(rho_min, wb.rho);
      if (has_visc) {
        mu_f = 0.5 * (mu_f + (*mu_eff)[b]);
        kappa_f = 0.5 * (kappa_f + (*kappa_eff)[b]);
      }
    }
    lc_[fi] = wave * f.area;
    if (has_visc) {
      const double nu = mu_f / rho_min;
      const double alpha = kappa_f / (rho_min * cp);
      const double visc = std::fmax((4.0 / 3.0) * nu, gamma * alpha) * f.area / mesh.cell_volume[a];
      lv_[fi] = visc * f.area;
    }
  });

  diag_.resize(nc);
  diag_inv_.resize(nc);
  parallel_for(0, static_cast<long long>(nc), [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    double sumc = 0.0, sumv = 0.0;
    for (const CellFace& e : cf_[c]) {
      sumc += lc_[static_cast<std::size_t>(e.face)];
      sumv += lv_[static_cast<std::size_t>(e.face)];
    }
    diag_[c] = 0.5 * opt_.diag_mult * sumc + sumv;
    if (!(diag_[c] > 0.0)) diag_[c] = 1.0;
    diag_inv_[c] = 1.0 / (diag_[c] * (1.0 + ptc_diag));
  });
}

void ScalarJacobiPreconditioner::build(const Mesh& mesh, const IdealGas& gas,
                                       const StateField&, std::span<const Primitive> prim,
                                       const std::vector<double>* mu_eff,
                                       const std::vector<double>* kappa_eff,
                                       double ptc_diag) {
  build_scalar_diags(mesh, gas, prim, mu_eff, kappa_eff, ptc_diag);
}

void ScalarJacobiPreconditioner::apply_raw(std::span<const double> rhs,
                                           std::vector<double>& out) const {
  const std::size_t nc = diag_inv_.size();
  out.resize(rhs.size());
  for (std::size_t c = 0; c < nc; ++c) {
    const double inv = diag_inv_[c];
    for (int k = 0; k < 5; ++k) {
      out[5 * c + static_cast<std::size_t>(k)] = rhs[5 * c + static_cast<std::size_t>(k)] * inv;
    }
  }
}

void NoPreconditioner::apply_raw(std::span<const double> rhs, std::vector<double>& out) const {
  out.assign(rhs.begin(), rhs.end());
}

void NoPreconditioner::apply_scaled(std::span<const double> rhs, std::span<const double>,
                                    const double[5], std::vector<double>& out,
                                    std::vector<double>&) const {
  out.assign(rhs.begin(), rhs.end());
}

void BlockJacobiPreconditioner::build_block_diags(const Mesh& mesh, const IdealGas& gas,
                                                  std::span<const Primitive> prim,
                                                  double ptc_diag,
                                                  bool compute_inverse) {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  bdiag_.resize(nc);
  bdiag_inv_.resize(nc);
  parallel_for(0, static_cast<long long>(nc), [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    M5 dblk;
    m5_zero(dblk);
    double sumv = 0.0;
    for (const CellFace& e : cf_[c]) {
      const std::size_t fi = static_cast<std::size_t>(e.face);
      const FaceGeom& f = mesh.faces[fi];
      const double no[3] = {e.sign * f.normal[0], e.sign * f.normal[1], e.sign * f.normal[2]};
      M5 A;
      euler_flux_jacobian_matrix(prim[c], no, gas, A);
      const double ar = f.area;
      const double lam = opt_.diag_mult * lc_[fi];
      for (int r = 0; r < 5; ++r) {
        for (int q = 0; q < 5; ++q) {
          dblk[static_cast<std::size_t>(r * 5 + q)] +=
              0.5 * ar * A[static_cast<std::size_t>(r * 5 + q)];
        }
        dblk[static_cast<std::size_t>(r * 5 + r)] += 0.5 * lam;
      }
      sumv += lv_[fi];
    }
    for (int r = 0; r < 5; ++r) {
      dblk[static_cast<std::size_t>(r * 5 + r)] += sumv;
    }
    if (ptc_diag > 0.0) {
      const double ptc_w = ptc_diag * diag_[c];
      if (opt_.low_mach) {
        M5 gamma_mat;
        weiss_smith_gamma(prim[c].rho, prim[c].u, prim[c].v, prim[c].w, prim[c].p,
                          gas.gamma(), opt_.lm_mcut, gamma_mat);
        m5_axpy(ptc_w, gamma_mat, dblk);
      } else {
        for (int r = 0; r < 5; ++r) {
          dblk[static_cast<std::size_t>(r * 5 + r)] += ptc_w;
        }
      }
    }
    bdiag_[c] = dblk;
    if (compute_inverse) {
      if (!m5_inverse(dblk, bdiag_inv_[c])) {
        m5_zero(bdiag_inv_[c]);
        for (int r = 0; r < 5; ++r) {
          bdiag_inv_[c][static_cast<std::size_t>(r * 5 + r)] = diag_inv_[c];
        }
      }
    }
  });
}

void BlockJacobiPreconditioner::build(const Mesh& mesh, const IdealGas& gas,
                                      const StateField&, std::span<const Primitive> prim,
                                      const std::vector<double>* mu_eff,
                                      const std::vector<double>* kappa_eff,
                                      double ptc_diag) {
  build_scalar_diags(mesh, gas, prim, mu_eff, kappa_eff, ptc_diag);
  build_block_diags(mesh, gas, prim, ptc_diag);
}

void BlockJacobiPreconditioner::apply_raw(std::span<const double> rhs,
                                          std::vector<double>& out) const {
  const std::size_t nc = bdiag_inv_.size();
  out.resize(rhs.size());
  parallel_for(0, static_cast<long long>(nc), [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    double o[5];
    m5_vec(bdiag_inv_[c], &rhs[5 * c], o);
    for (int k = 0; k < 5; ++k) {
      out[5 * c + static_cast<std::size_t>(k)] = o[k];
    }
  });
}

}  // namespace rans
