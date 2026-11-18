// ============================================================================
// ① 役割 (Role):
//    Venkatakrishnan (1995) / VK-eps (Michalak & Ollivier-Gooch 2009) 制限関数のセル一括実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - NoLimiter::compute_limiters()
//    - VenkatakrishnanLimiter::compute_limiters():
//      r = Δ_ext / Δ_f, φ_ε = min(1, (r^2 + 2r + η^2) / (r^2 + r + 2 + η^2))
//    - MinmodLimiter / VanAlbadaLimiter (未実装スタブ)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §5, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2
// ============================================================================
#include "rans/recon/slope_limiter.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace rans {
namespace {

inline double prim_comp(const Primitive& w, int m) {
  switch (m) {
    case 0: return w.rho;
    case 1: return w.u;
    case 2: return w.v;
    case 3: return w.w;
    case 4: return w.p;
  }
  return 0.0;
}

inline double eval_vk_phi(double delta_ext, double delta_f, double eps3, double k) {
  if (delta_f == 0.0 || !std::isfinite(delta_f)) return 1.0;
  const double r = delta_ext / delta_f;
  if (k == 0.0) {
    if (!(r > 0.0)) return 0.0;
    const double r2 = r * r;
    return std::fmin(1.0, (r2 + 2.0 * r) / (r2 + r + 2.0));
  }
  if (!(r >= 0.0)) return 0.0;
  const double eta2 = eps3 / (delta_f * delta_f);
  if (std::isinf(eta2)) return 1.0;
  const double r2 = r * r;
  return std::fmin(1.0, std::fmax(0.0, (r2 + 2.0 * r + eta2) / (r2 + r + 2.0 + eta2)));
}

}  // namespace

void NoLimiter::compute_limiters(const Mesh& mesh, std::span<const Primitive> prim,
                                 std::span<const double> cell_grad,
                                 std::span<double> phi_out) const {
  if (static_cast<long long>(prim.size()) != mesh.n_cells ||
      static_cast<long long>(cell_grad.size()) != 15 * mesh.n_cells ||
      static_cast<long long>(phi_out.size()) != 5 * mesh.n_cells) {
    throw SolverError(ErrCode::CountMismatch, "NoLimiter input/output span size mismatch");
  }
  std::fill(phi_out.begin(), phi_out.end(), 1.0);
}

VenkatakrishnanLimiter::VenkatakrishnanLimiter(double k) : k_(k) {
  if (!std::isfinite(k_) || k_ < 0.0) {
    throw SolverError(ErrCode::InvalidParameter,
                      "VenkatakrishnanLimiter k must be finite and >= 0");
  }
}

void VenkatakrishnanLimiter::compute_limiters(const Mesh& mesh,
                                              std::span<const Primitive> prim,
                                              std::span<const double> cell_grad,
                                              std::span<double> phi_out) const {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (prim.size() != nc || cell_grad.size() != 15 * nc || phi_out.size() != 5 * nc) {
    throw SolverError(ErrCode::CountMismatch,
                      "VenkatakrishnanLimiter input/output span size mismatch");
  }

  q_min_.resize(5 * nc);
  q_max_.resize(5 * nc);
  std::vector<double>& q_min = q_min_;
  std::vector<double>& q_max = q_max_;
  for (std::size_t c = 0; c < nc; ++c) {
    for (int m = 0; m < 5; ++m) {
      const double v = prim_comp(prim[c], m);
      q_min[5 * c + static_cast<std::size_t>(m)] = v;
      q_max[5 * c + static_cast<std::size_t>(m)] = v;
    }
    phi_out[5 * c + 0] = 1.0;
    phi_out[5 * c + 1] = 1.0;
    phi_out[5 * c + 2] = 1.0;
    phi_out[5 * c + 3] = 1.0;
    phi_out[5 * c + 4] = 1.0;
  }

  auto update_minmax = [&](long long a, long long b) {
    const std::size_t ia = static_cast<std::size_t>(a);
    const std::size_t ib = static_cast<std::size_t>(b);
    for (int m = 0; m < 5; ++m) {
      const double va = prim_comp(prim[ia], m);
      const double vb = prim_comp(prim[ib], m);
      const std::size_t ma = 5 * ia + static_cast<std::size_t>(m);
      const std::size_t mb = 5 * ib + static_cast<std::size_t>(m);
      q_min[ma] = std::fmin(q_min[ma], vb);
      q_max[ma] = std::fmax(q_max[ma], vb);
      q_min[mb] = std::fmin(q_min[mb], va);
      q_max[mb] = std::fmax(q_max[mb], va);
    }
  };

  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    update_minmax(f.owner, f.neighbour);
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    update_minmax(pp.cell_a, pp.cell_b);
  }

  eps3_.resize(nc);
  std::vector<double>& eps3 = eps3_;
  if (k_ > 0.0) {
    for (std::size_t c = 0; c < nc; ++c) {
      const double kh = k_ * std::cbrt(mesh.cell_volume[c]);
      eps3[c] = kh * kh * kh;
    }
  } else {
    std::fill(eps3.begin(), eps3.end(), 0.0);
  }

  auto limit_cell_face = [&](long long cell, const double n[3], double signed_dist) {
    const std::size_t c = static_cast<std::size_t>(cell);
    const double e3 = eps3[c];
    for (int m = 0; m < 5; ++m) {
      const std::size_t gi = 15 * c + 3 * static_cast<std::size_t>(m);
      const double gn = cell_grad[gi + 0] * n[0] + cell_grad[gi + 1] * n[1] +
                        cell_grad[gi + 2] * n[2];
      const double df = gn * signed_dist;
      if (df == 0.0) continue;
      const std::size_t idx = 5 * c + static_cast<std::size_t>(m);
      const double qc = prim_comp(prim[c], m);
      const double dext = (df > 0.0) ? (q_max[idx] - qc) : (q_min[idx] - qc);
      const double phi_f = eval_vk_phi(dext, df, e3, k_);
      phi_out[idx] = std::fmin(phi_out[idx], phi_f);
    }
  };

  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    limit_cell_face(f.owner, f.normal, f.d_owner);
    limit_cell_face(f.neighbour, f.normal, -f.d_neighbour);
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    const FaceGeom& fa = mesh.faces[static_cast<std::size_t>(pp.face_a)];
    const FaceGeom& fb = mesh.faces[static_cast<std::size_t>(pp.face_b)];
    limit_cell_face(pp.cell_a, fa.normal, fa.d_owner);
    limit_cell_face(pp.cell_b, fb.normal, fb.d_owner);
  }
  for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(mesh.faces.size()); ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    limit_cell_face(f.owner, f.normal, f.d_owner);
  }
}

MinmodLimiter::MinmodLimiter() {
  throw SolverError(ErrCode::InvalidParameter, "MinmodLimiter is not implemented yet");
}
void MinmodLimiter::compute_limiters(const Mesh&, std::span<const Primitive>,
                                     std::span<const double>, std::span<double>) const {
  throw SolverError(ErrCode::InvalidParameter, "MinmodLimiter is not implemented yet");
}

VanAlbadaLimiter::VanAlbadaLimiter() {
  throw SolverError(ErrCode::InvalidParameter, "VanAlbadaLimiter is not implemented yet");
}
void VanAlbadaLimiter::compute_limiters(const Mesh&, std::span<const Primitive>,
                                        std::span<const double>, std::span<double>) const {
  throw SolverError(ErrCode::InvalidParameter, "VanAlbadaLimiter is not implemented yet");
}

}  // namespace rans
