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

#include "rans/core/parallel_for.hpp"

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

void VenkatakrishnanLimiter::ensure_cache(const Mesh& mesh) const {
  if (cached_mesh_ == &mesh && cached_cells_ == mesh.n_cells &&
      cached_int_faces_ == mesh.n_interior_faces) {
    return;
  }
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  // 追加順 = 従来の面昇順ループと一致させる（内面昇順 → 周期ペア出現順 → 境界面昇順）。
  gather_off_.assign(nc + 1, 0);
  limit_off_.assign(nc + 1, 0);
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    ++gather_off_[static_cast<std::size_t>(f.owner) + 1];
    ++gather_off_[static_cast<std::size_t>(f.neighbour) + 1];
    ++limit_off_[static_cast<std::size_t>(f.owner) + 1];
    ++limit_off_[static_cast<std::size_t>(f.neighbour) + 1];
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    ++gather_off_[static_cast<std::size_t>(pp.cell_a) + 1];
    ++gather_off_[static_cast<std::size_t>(pp.cell_b) + 1];
    ++limit_off_[static_cast<std::size_t>(pp.cell_a) + 1];
    ++limit_off_[static_cast<std::size_t>(pp.cell_b) + 1];
  }
  for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(mesh.faces.size());
       ++fi) {
    ++limit_off_[static_cast<std::size_t>(mesh.faces[static_cast<std::size_t>(fi)].owner) + 1];
  }
  for (std::size_t c = 0; c < nc; ++c) {
    gather_off_[c + 1] += gather_off_[c];
    limit_off_[c + 1] += limit_off_[c];
  }
  gather_other_.assign(gather_off_[nc], 0);
  limit_adj_.assign(limit_off_[nc], LimitEntry{});
  std::vector<std::size_t> g_cur = gather_off_;
  std::vector<std::size_t> l_cur = limit_off_;
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    const std::size_t a = static_cast<std::size_t>(f.owner);
    const std::size_t b = static_cast<std::size_t>(f.neighbour);
    gather_other_[g_cur[a]++] = static_cast<std::size_t>(f.neighbour);
    gather_other_[g_cur[b]++] = static_cast<std::size_t>(f.owner);
    limit_adj_[l_cur[a]++] = LimitEntry{{f.normal[0], f.normal[1], f.normal[2]}, f.d_owner};
    limit_adj_[l_cur[b]++] = LimitEntry{{f.normal[0], f.normal[1], f.normal[2]}, -f.d_neighbour};
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    const std::size_t a = static_cast<std::size_t>(pp.cell_a);
    const std::size_t b = static_cast<std::size_t>(pp.cell_b);
    gather_other_[g_cur[a]++] = static_cast<std::size_t>(pp.cell_b);
    gather_other_[g_cur[b]++] = static_cast<std::size_t>(pp.cell_a);
    const FaceGeom& fa = mesh.faces[static_cast<std::size_t>(pp.face_a)];
    const FaceGeom& fb = mesh.faces[static_cast<std::size_t>(pp.face_b)];
    limit_adj_[l_cur[a]++] = LimitEntry{{fa.normal[0], fa.normal[1], fa.normal[2]}, fa.d_owner};
    limit_adj_[l_cur[b]++] = LimitEntry{{fb.normal[0], fb.normal[1], fb.normal[2]}, fb.d_owner};
  }
  for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(mesh.faces.size());
       ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    const std::size_t a = static_cast<std::size_t>(f.owner);
    limit_adj_[l_cur[a]++] = LimitEntry{{f.normal[0], f.normal[1], f.normal[2]}, f.d_owner};
  }
  cached_mesh_ = &mesh;
  cached_cells_ = mesh.n_cells;
  cached_int_faces_ = mesh.n_interior_faces;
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
  ensure_cache(mesh);

  q_min_.resize(5 * nc);
  q_max_.resize(5 * nc);
  std::vector<double>& q_min = q_min_;
  std::vector<double>& q_max = q_max_;
  eps3_.resize(nc);
  std::vector<double>& eps3 = eps3_;

  // 初期化と η^3 はセル別出力のみ → 並列可（出力はセル別に一意）。
  // parallel_for_heavy 採用理由: 1 セルあたり ~200-500 ns（cbrt・CSR 走査）で
  // kMinTasksPerThread=4096 の減スレッド前提（軽量タスク）に当てはまらない。
  parallel_for_heavy(0, nc, [&](std::size_t c) {
    for (int m = 0; m < 5; ++m) {
      const double v = prim_comp(prim[c], m);
      q_min[5 * c + static_cast<std::size_t>(m)] = v;
      q_max[5 * c + static_cast<std::size_t>(m)] = v;
      phi_out[5 * c + static_cast<std::size_t>(m)] = 1.0;
    }
    if (k_ > 0.0) {
      const double kh = k_ * std::cbrt(mesh.cell_volume[c]);
      eps3[c] = kh * kh * kh;
    } else {
      eps3[c] = 0.0;
    }
  });

  // 近傍 min/max gather（セル別 CSR。追加入力は従来の面昇順と同一順 →
  // fmin/fmax の適用順が直列版と完全一致し、スレッド数に依存しない）。
  parallel_for_heavy(0, nc, [&](std::size_t c) {
    for (std::size_t e = gather_off_[c]; e < gather_off_[c + 1]; ++e) {
      const Primitive& qn = prim[gather_other_[e]];
      for (int m = 0; m < 5; ++m) {
        const double vb = prim_comp(qn, m);
        const std::size_t idx = 5 * c + static_cast<std::size_t>(m);
        q_min[idx] = std::fmin(q_min[idx], vb);
        q_max[idx] = std::fmax(q_max[idx], vb);
      }
    }
  });

  // φ の面毎 fmin 減約（セル別 CSR。減約順は直列版と一致。途中値はセル別ローカル）。
  const double k = k_;
  parallel_for_heavy(0, nc, [&](std::size_t c) {
    const double e3 = eps3[c];
    double phi[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
    for (std::size_t e = limit_off_[c]; e < limit_off_[c + 1]; ++e) {
      const LimitEntry& le = limit_adj_[e];
      for (int m = 0; m < 5; ++m) {
        const std::size_t gi = 15 * c + 3 * static_cast<std::size_t>(m);
        const double gn =
            cell_grad[gi + 0] * le.n[0] + cell_grad[gi + 1] * le.n[1] + cell_grad[gi + 2] * le.n[2];
        const double df = gn * le.sdist;
        if (df == 0.0) continue;
        const std::size_t idx = 5 * c + static_cast<std::size_t>(m);
        const double qc = prim_comp(prim[c], m);
        const double dext = (df > 0.0) ? (q_max[idx] - qc) : (q_min[idx] - qc);
        const double phi_f = eval_vk_phi(dext, df, e3, k);
        phi[m] = std::fmin(phi[m], phi_f);
      }
    }
    for (int m = 0; m < 5; ++m) phi_out[5 * c + static_cast<std::size_t>(m)] = phi[m];
  });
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
