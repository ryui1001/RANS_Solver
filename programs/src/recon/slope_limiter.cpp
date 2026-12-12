// ============================================================================
// ① 役割 (Role):
//    Venkatakrishnan (1995) / VK-eps (Michalak & Ollivier-Gooch 2009) および
//    立石 (2015) 式(4.25) 準拠の滑らかな Van Albada 制限関数のセル一括実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - NoLimiter::compute_limiters()
//    - VenkatakrishnanLimiter::compute_limiters():
//      r = Δ_ext / Δ_f, φ_ε = min(1, (r^2 + 2r + η^2) / (r^2 + r + 2 + η^2))
//    - VanAlbadaLimiter::compute_limiters():
//      t = min(1, (max(0, Δ_+ Δ_-) + r_t ε^2) / (r_t (Δ_-^2 + ε^2))), φ_f = t^2 (3 - 2t)
//    - MinmodLimiter (未実装スタブ)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §5, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2 (式4.25)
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

inline LimiterCsrCache::LimitEntry make_disp_entry(const Mesh& mesh, std::size_t c,
                                                   const double fc[3]) {
  const double* xc = &mesh.cell_centroid[3 * c];
  return LimiterCsrCache::LimitEntry{{fc[0] - xc[0], fc[1] - xc[1], fc[2] - xc[2]}, 1.0};
}

// セル別隣接 CSR を 1 メッシュ 1 回だけ構築する共通ヘルパ。
// 追加順 = 内面昇順 → 周期ペア出現順 [→ 境界面昇順] で直列版の面ループと演算順を一致させる。
bool ensure_limiter_csr(const Mesh& mesh, bool include_boundary,
                        bool store_displacement, LimiterCsrCache& csr) {
  if (csr.mesh == &mesh && csr.cells == mesh.n_cells &&
      csr.int_faces == mesh.n_interior_faces) {
    return false;
  }
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  csr.gather_off.assign(nc + 1, 0);
  csr.limit_off.assign(nc + 1, 0);
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    ++csr.gather_off[static_cast<std::size_t>(f.owner) + 1];
    ++csr.gather_off[static_cast<std::size_t>(f.neighbour) + 1];
    ++csr.limit_off[static_cast<std::size_t>(f.owner) + 1];
    ++csr.limit_off[static_cast<std::size_t>(f.neighbour) + 1];
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    ++csr.gather_off[static_cast<std::size_t>(pp.cell_a) + 1];
    ++csr.gather_off[static_cast<std::size_t>(pp.cell_b) + 1];
    ++csr.limit_off[static_cast<std::size_t>(pp.cell_a) + 1];
    ++csr.limit_off[static_cast<std::size_t>(pp.cell_b) + 1];
  }
  if (include_boundary) {
    for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(mesh.faces.size());
         ++fi) {
      ++csr.limit_off[static_cast<std::size_t>(mesh.faces[static_cast<std::size_t>(fi)].owner) +
                      1];
    }
  }
  for (std::size_t c = 0; c < nc; ++c) {
    csr.gather_off[c + 1] += csr.gather_off[c];
    csr.limit_off[c + 1] += csr.limit_off[c];
  }
  csr.gather_other.assign(csr.gather_off[nc], 0);
  csr.gather_rot_id.assign(csr.gather_off[nc], 0);
  csr.rot_mats = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  csr.limit_adj.assign(csr.limit_off[nc], LimiterCsrCache::LimitEntry{});
  std::vector<std::size_t> g_cur = csr.gather_off;
  std::vector<std::size_t> l_cur = csr.limit_off;
  auto register_rot = [&](const double M[9]) -> int {
    const std::size_t n_mats = csr.rot_mats.size() / 9;
    for (std::size_t id = 0; id < n_mats; ++id) {
      bool same = true;
      for (int k = 0; k < 9; ++k) {
        if (std::fabs(csr.rot_mats[9 * id + static_cast<std::size_t>(k)] - M[k]) > 1e-12) {
          same = false;
          break;
        }
      }
      if (same) return static_cast<int>(id);
    }
    const int new_id = static_cast<int>(n_mats);
    for (int k = 0; k < 9; ++k) csr.rot_mats.push_back(M[k]);
    return new_id;
  };
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    const std::size_t a = static_cast<std::size_t>(f.owner);
    const std::size_t b = static_cast<std::size_t>(f.neighbour);
    csr.gather_other[g_cur[a]++] = b;
    csr.gather_other[g_cur[b]++] = a;
    if (store_displacement) {
      csr.limit_adj[l_cur[a]++] = make_disp_entry(mesh, a, f.centroid);
      csr.limit_adj[l_cur[b]++] = make_disp_entry(mesh, b, f.centroid);
    } else {
      csr.limit_adj[l_cur[a]++] = {{f.normal[0], f.normal[1], f.normal[2]}, f.d_owner};
      csr.limit_adj[l_cur[b]++] = {{f.normal[0], f.normal[1], f.normal[2]}, -f.d_neighbour};
    }
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    const std::size_t a = static_cast<std::size_t>(pp.cell_a);
    const std::size_t b = static_cast<std::size_t>(pp.cell_b);
    int rid_a = 0, rid_b = 0;
    if (pp.is_rotational) {
      const double rt[9] = {
          pp.rot_a_to_b[0], pp.rot_a_to_b[3], pp.rot_a_to_b[6],
          pp.rot_a_to_b[1], pp.rot_a_to_b[4], pp.rot_a_to_b[7],
          pp.rot_a_to_b[2], pp.rot_a_to_b[5], pp.rot_a_to_b[8],
      };
      rid_a = register_rot(rt);
      rid_b = register_rot(pp.rot_a_to_b);
    }
    const std::size_t ga = g_cur[a]++;
    const std::size_t gb = g_cur[b]++;
    csr.gather_other[ga] = b;
    csr.gather_rot_id[ga] = rid_a;
    csr.gather_other[gb] = a;
    csr.gather_rot_id[gb] = rid_b;
    const FaceGeom& fa = mesh.faces[static_cast<std::size_t>(pp.face_a)];
    const FaceGeom& fb = mesh.faces[static_cast<std::size_t>(pp.face_b)];
    if (store_displacement) {
      csr.limit_adj[l_cur[a]++] = make_disp_entry(mesh, a, fa.centroid);
      csr.limit_adj[l_cur[b]++] = make_disp_entry(mesh, b, fb.centroid);
    } else {
      csr.limit_adj[l_cur[a]++] = {{fa.normal[0], fa.normal[1], fa.normal[2]}, fa.d_owner};
      csr.limit_adj[l_cur[b]++] = {{fb.normal[0], fb.normal[1], fb.normal[2]}, fb.d_owner};
    }
  }
  if (include_boundary) {
    for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(mesh.faces.size());
         ++fi) {
      const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
      const std::size_t a = static_cast<std::size_t>(f.owner);
      csr.limit_adj[l_cur[a]++] = {{f.normal[0], f.normal[1], f.normal[2]}, f.d_owner};
    }
  }
  csr.mesh = &mesh;
  csr.cells = mesh.n_cells;
  csr.int_faces = mesh.n_interior_faces;
  return true;
}

// 近傍 min/max gather（セル別 CSR。直列版の面昇順と同一減約順 → スレッド数非依存・ビット一致）。
void gather_neighbour_minmax(std::size_t nc, const LimiterCsrCache& csr,
                             std::span<const Primitive> prim,
                             std::vector<double>& q_min,
                             std::vector<double>& q_max) {
  parallel_for_heavy(0, nc, [&](std::size_t c) {
    for (std::size_t e = csr.gather_off[c]; e < csr.gather_off[c + 1]; ++e) {
      const Primitive& qn = prim[csr.gather_other[e]];
      double vb[5] = {qn.rho, qn.u, qn.v, qn.w, qn.p};
      const int rid = csr.gather_rot_id[e];
      if (rid > 0) {
        const double* M = &csr.rot_mats[9 * static_cast<std::size_t>(rid)];
        vb[1] = M[0] * qn.u + M[1] * qn.v + M[2] * qn.w;
        vb[2] = M[3] * qn.u + M[4] * qn.v + M[5] * qn.w;
        vb[3] = M[6] * qn.u + M[7] * qn.v + M[8] * qn.w;
      }
      for (int m = 0; m < 5; ++m) {
        const std::size_t idx = 5 * c + static_cast<std::size_t>(m);
        q_min[idx] = std::fmin(q_min[idx], vb[m]);
        q_max[idx] = std::fmax(q_max[idx], vb[m]);
      }
    }
  });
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

VenkatakrishnanLimiter::VenkatakrishnanLimiter(double k, bool scale_invariant)
    : k_(k), scale_invariant_(scale_invariant) {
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
  const bool csr_miss = ensure_limiter_csr(mesh, /*include_boundary=*/true, /*store_displacement=*/false, csr_);
  if (csr_miss) {
    eps3_.resize(nc);
    if (k_ > 0.0) {
      double tot_vol = 0.0;
      for (std::size_t c = 0; c < nc; ++c) tot_vol += mesh.cell_volume[c];
      const double inv_v = (scale_invariant_ && tot_vol > 0.0) ? (1.0 / tot_vol) : 1.0;
      for (std::size_t c = 0; c < nc; ++c) {
        const double kh = k_ * std::cbrt(mesh.cell_volume[c]);
        eps3_[c] = kh * kh * kh * inv_v;
      }
    } else {
      std::fill(eps3_.begin(), eps3_.end(), 0.0);
    }
  }

  double q_scale2[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
  if (scale_invariant_ && nc > 0 && k_ > 0.0) {
    double gmin[5] = {prim[0].rho, prim[0].u, prim[0].v, prim[0].w, prim[0].p};
    double gmax[5] = {gmin[0], gmin[1], gmin[2], gmin[3], gmin[4]};
    for (std::size_t c = 1; c < nc; ++c) {
      const double v[5] = {prim[c].rho, prim[c].u, prim[c].v, prim[c].w, prim[c].p};
      for (int m = 0; m < 5; ++m) { gmin[m] = std::fmin(gmin[m], v[m]); gmax[m] = std::fmax(gmax[m], v[m]); }
    }
    for (int m = 0; m < 5; ++m) {
      const double ref = std::fmax(gmax[m] - gmin[m], std::fmax(std::fabs(gmax[m]), std::fabs(gmin[m])));
      q_scale2[m] = std::fmax(ref * ref, 1e-30);
    }
  }

  const std::vector<double>& eps3 = eps3_;
  const double k = k_;
  parallel_for(0, static_cast<long long>(nc), [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    const Primitive& pc = prim[c];
    const double qc[5] = {pc.rho, pc.u, pc.v, pc.w, pc.p};
    double qmin[5] = {qc[0], qc[1], qc[2], qc[3], qc[4]};
    double qmax[5] = {qc[0], qc[1], qc[2], qc[3], qc[4]};
    for (std::size_t e = csr_.gather_off[c]; e < csr_.gather_off[c + 1]; ++e) {
      const Primitive& qn = prim[csr_.gather_other[e]];
      double vb[5] = {qn.rho, qn.u, qn.v, qn.w, qn.p};
      const int rid = csr_.gather_rot_id[e];
      if (rid > 0) {
        const double* M = &csr_.rot_mats[9 * static_cast<std::size_t>(rid)];
        vb[1] = M[0] * qn.u + M[1] * qn.v + M[2] * qn.w;
        vb[2] = M[3] * qn.u + M[4] * qn.v + M[5] * qn.w;
        vb[3] = M[6] * qn.u + M[7] * qn.v + M[8] * qn.w;
      }
      for (int m = 0; m < 5; ++m) {
        qmin[m] = std::fmin(qmin[m], vb[m]);
        qmax[m] = std::fmax(qmax[m], vb[m]);
      }
    }
    const double e3 = eps3[c];
    const double* gbase = &cell_grad[15 * c];
    double phi[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
    for (std::size_t e = csr_.limit_off[c]; e < csr_.limit_off[c + 1]; ++e) {
      const LimiterCsrCache::LimitEntry& le = csr_.limit_adj[e];
      for (int m = 0; m < 5; ++m) {
        const double* gm = gbase + 3 * m;
        const double df = (gm[0] * le.v[0] + gm[1] * le.v[1] + gm[2] * le.v[2]) * le.sdist;
        if (df == 0.0) continue;
        const double dext = (df > 0.0) ? (qmax[m] - qc[m]) : (qmin[m] - qc[m]);
        phi[m] = std::fmin(phi[m], eval_vk_phi(dext, df, e3 * q_scale2[m], k));
      }
    }
    for (int m = 0; m < 5; ++m) phi_out[5 * c + static_cast<std::size_t>(m)] = phi[m];
  });
}

R3Limiter::R3Limiter(double k) : k_(k) {
  if (!std::isfinite(k_) || k_ < 0.0) {
    throw SolverError(ErrCode::InvalidParameter, "R3Limiter k must be finite and >= 0");
  }
}

void R3Limiter::ensure_cache(const Mesh& mesh) const {
  if (!ensure_limiter_csr(mesh, /*include_boundary=*/true, /*store_displacement=*/false, csr_)) {
    return;
  }
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  h_over_l4_.assign(nc, 0.0);
  if (nc == 0 || !(k_ > 0.0)) return;
  double xmin[3] = {mesh.cell_centroid[0], mesh.cell_centroid[1], mesh.cell_centroid[2]};
  double xmax[3] = {xmin[0], xmin[1], xmin[2]};
  for (std::size_t c = 1; c < nc; ++c) {
    for (int d = 0; d < 3; ++d) {
      const double x = mesh.cell_centroid[3 * c + static_cast<std::size_t>(d)];
      xmin[d] = std::fmin(xmin[d], x);
      xmax[d] = std::fmax(xmax[d], x);
    }
  }
  double l_ref = std::fmax(xmax[0] - xmin[0], std::fmax(xmax[1] - xmin[1], xmax[2] - xmin[2]));
  if (!(l_ref > 0.0)) l_ref = std::cbrt(mesh.cell_volume[0]);
  const double inv_l = (l_ref > 0.0) ? (1.0 / l_ref) : 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    const double kh = k_ * mesh.cell_h[c] * inv_l;
    const double kh2 = kh * kh;
    h_over_l4_[c] = kh2 * kh2;
  }
}

void R3Limiter::compute_limiters(const Mesh& mesh, std::span<const Primitive> prim,
                                 std::span<const double> cell_grad,
                                 std::span<double> phi_out) const {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (prim.size() != nc || cell_grad.size() != 15 * nc || phi_out.size() != 5 * nc) {
    throw SolverError(ErrCode::CountMismatch, "R3Limiter input/output span size mismatch");
  }
  if (nc == 0) return;
  ensure_cache(mesh);

  double q_ref3[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
  double gmin[5] = {prim[0].rho, prim[0].u, prim[0].v, prim[0].w, prim[0].p};
  double gmax[5] = {gmin[0], gmin[1], gmin[2], gmin[3], gmin[4]};
  for (std::size_t c = 1; c < nc; ++c) {
    const double v[5] = {prim[c].rho, prim[c].u, prim[c].v, prim[c].w, prim[c].p};
    for (int m = 0; m < 5; ++m) {
      gmin[m] = std::fmin(gmin[m], v[m]);
      gmax[m] = std::fmax(gmax[m], v[m]);
    }
  }
  for (int m = 0; m < 5; ++m) {
    const double ref = std::fmax(gmax[m] - gmin[m], std::fmax(std::fabs(gmax[m]), std::fabs(gmin[m])));
    q_ref3[m] = ref * ref * ref;
  }

  parallel_for(0, static_cast<long long>(nc), [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    const Primitive& pc = prim[c];
    const double qc[5] = {pc.rho, pc.u, pc.v, pc.w, pc.p};
    double qmin[5] = {qc[0], qc[1], qc[2], qc[3], qc[4]};
    double qmax[5] = {qc[0], qc[1], qc[2], qc[3], qc[4]};
    for (std::size_t e = csr_.gather_off[c]; e < csr_.gather_off[c + 1]; ++e) {
      const Primitive& qn = prim[csr_.gather_other[e]];
      double vb[5] = {qn.rho, qn.u, qn.v, qn.w, qn.p};
      const int rid = csr_.gather_rot_id[e];
      if (rid > 0) {
        const double* M = &csr_.rot_mats[9 * static_cast<std::size_t>(rid)];
        vb[1] = M[0] * qn.u + M[1] * qn.v + M[2] * qn.w;
        vb[2] = M[3] * qn.u + M[4] * qn.v + M[5] * qn.w;
        vb[3] = M[6] * qn.u + M[7] * qn.v + M[8] * qn.w;
      }
      for (int m = 0; m < 5; ++m) {
        qmin[m] = std::fmin(qmin[m], vb[m]);
        qmax[m] = std::fmax(qmax[m], vb[m]);
      }
    }
    const double hl4 = h_over_l4_[c];
    const double* gbase = &cell_grad[15 * c];
    double phi[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
    for (std::size_t e = csr_.limit_off[c]; e < csr_.limit_off[c + 1]; ++e) {
      const LimiterCsrCache::LimitEntry& le = csr_.limit_adj[e];
      for (int m = 0; m < 5; ++m) {
        const double* gm = gbase + 3 * m;
        const double df = (gm[0] * le.v[0] + gm[1] * le.v[1] + gm[2] * le.v[2]) * le.sdist;
        if (df == 0.0 || !std::isfinite(df)) continue;
        const double dext = (df > 0.0) ? (qmax[m] - qc[m]) : (qmin[m] - qc[m]);
        if (dext * df <= 0.0) {
          phi[m] = 0.0;
          continue;
        }
        const double a = std::fabs(dext);
        const double b = std::fabs(df);
        if (a <= 2.0 * b) {
          const double eps3 = q_ref3[m] * hl4 + 1e-30;
          const double a2 = a * a;
          const double b2 = b * b;
          const double num = a2 * a + eps3 + 4.0 * a * b2;
          const double den = a2 * a + eps3 + b * (a2 + 4.0 * b2);
          phi[m] = std::fmin(phi[m], std::fmin(1.0, std::fmax(0.0, num / den)));
        }
      }
    }
    for (int m = 0; m < 5; ++m) phi_out[5 * c + static_cast<std::size_t>(m)] = phi[m];
  });
}

VanAlbadaLimiter::VanAlbadaLimiter(double eps_scale) : eps_scale_(eps_scale) {
  if (!std::isfinite(eps_scale_) || eps_scale_ < 0.0) {
    throw SolverError(ErrCode::InvalidParameter,
                      "VanAlbadaLimiter eps_scale must be finite and >= 0");
  }
}

void VanAlbadaLimiter::ensure_cache(const Mesh& mesh) const {
  if (!ensure_limiter_csr(mesh, /*include_boundary=*/false, /*store_displacement=*/true, csr_)) {
    return;
  }
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  eps_base_.assign(nc, 0.0);
  if (nc == 0 || !(eps_scale_ > 0.0)) return;

  double x_min[3] = {mesh.cell_centroid[0], mesh.cell_centroid[1], mesh.cell_centroid[2]};
  double x_max[3] = {x_min[0], x_min[1], x_min[2]};
  for (std::size_t c = 0; c < nc; ++c) {
    for (int k = 0; k < 3; ++k) {
      const double xk = mesh.cell_centroid[3 * c + static_cast<std::size_t>(k)];
      x_min[k] = std::fmin(x_min[k], xk);
      x_max[k] = std::fmax(x_max[k], xk);
    }
  }
  double l_dom = std::fmax(x_max[0] - x_min[0],
                           std::fmax(x_max[1] - x_min[1], x_max[2] - x_min[2]));
  if (!(l_dom > 0.0)) l_dom = std::cbrt(mesh.cell_volume[0]);
  const double inv_l_dom = (l_dom > 0.0) ? (1.0 / l_dom) : 0.0;

  std::vector<double> h_cell(nc, 0.0);
  auto update_h = [&](long long cell, const double fc[3]) {
    const std::size_t c = static_cast<std::size_t>(cell);
    const double dx = fc[0] - mesh.cell_centroid[3 * c + 0];
    const double dy = fc[1] - mesh.cell_centroid[3 * c + 1];
    const double dz = fc[2] - mesh.cell_centroid[3 * c + 2];
    h_cell[c] = std::fmax(h_cell[c], 2.0 * std::sqrt(dx * dx + dy * dy + dz * dz));
  };
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    update_h(f.owner, f.centroid);
    update_h(f.neighbour, f.centroid);
  }
  constexpr double kVenkatK = 4.0;
  for (std::size_t c = 0; c < nc; ++c) {
    const double hc = (h_cell[c] > 0.0) ? h_cell[c] : mesh.cell_h[c];
    const double kh = kVenkatK * eps_scale_ * hc * inv_l_dom;
    eps_base_[c] = kh * kh * kh;
  }
}

void VanAlbadaLimiter::compute_limiters(const Mesh& mesh,
                                        std::span<const Primitive> prim,
                                        std::span<const double> cell_grad,
                                        std::span<double> phi_out) const {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (prim.size() != nc || cell_grad.size() != 15 * nc || phi_out.size() != 5 * nc) {
    throw SolverError(ErrCode::CountMismatch,
                      "VanAlbadaLimiter input/output span size mismatch");
  }
  if (nc == 0) return;
  ensure_cache(mesh);

  q_min_.resize(5 * nc);
  q_max_.resize(5 * nc);
  std::vector<double>& q_min = q_min_;
  std::vector<double>& q_max = q_max_;

  // 固定チャンクサイズで並列 min/max 集計＋昇順還元（スレッド数非依存・毎ステップ確保ゼロ）。
  constexpr std::size_t kChunk = 256;
  const std::size_t n_chunks = (nc + kChunk - 1) / kChunk;
  chunk_min_.resize(5 * n_chunks);
  chunk_max_.resize(5 * n_chunks);
  parallel_for_heavy(0, n_chunks, [&](std::size_t b) {
    const std::size_t c0 = b * kChunk;
    const std::size_t c1 = std::min(nc, c0 + kChunk);
    double lmin[5], lmax[5];
    for (int m = 0; m < 5; ++m) {
      const double v0 = prim_comp(prim[c0], m);
      lmin[m] = v0;
      lmax[m] = v0;
    }
    for (std::size_t c = c0; c < c1; ++c) {
      for (int m = 0; m < 5; ++m) {
        const double v = prim_comp(prim[c], m);
        const std::size_t idx = 5 * c + static_cast<std::size_t>(m);
        q_min[idx] = v;
        q_max[idx] = v;
        phi_out[idx] = 1.0;
        lmin[m] = std::fmin(lmin[m], v);
        lmax[m] = std::fmax(lmax[m], v);
      }
    }
    for (int m = 0; m < 5; ++m) {
      chunk_min_[5 * b + static_cast<std::size_t>(m)] = lmin[m];
      chunk_max_[5 * b + static_cast<std::size_t>(m)] = lmax[m];
    }
  });

  double g_min[5], g_max[5];
  for (int m = 0; m < 5; ++m) {
    g_min[m] = chunk_min_[static_cast<std::size_t>(m)];
    g_max[m] = chunk_max_[static_cast<std::size_t>(m)];
  }
  for (std::size_t b = 1; b < n_chunks; ++b) {
    for (int m = 0; m < 5; ++m) {
      const std::size_t idx = 5 * b + static_cast<std::size_t>(m);
      g_min[m] = std::fmin(g_min[m], chunk_min_[idx]);
      g_max[m] = std::fmax(g_max[m], chunk_max_[idx]);
    }
  }
  double dq_glob2[5];
  for (int m = 0; m < 5; ++m) {
    const double dq = g_max[m] - g_min[m];
    dq_glob2[m] = dq * dq;
  }

  gather_neighbour_minmax(nc, csr_, prim, q_min, q_max);

  // φ の面毎 fmin 減約（セル別 CSR、非周期境界面除外・内面→周期の同一順 → ビット一致）。
  parallel_for_heavy(0, nc, [&](std::size_t c) {
    const double eb = eps_base_[c];
    double phi[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
    for (std::size_t e = csr_.limit_off[c]; e < csr_.limit_off[c + 1]; ++e) {
      const LimiterCsrCache::LimitEntry& le = csr_.limit_adj[e];
      for (int m = 0; m < 5; ++m) {
        const std::size_t gi = 15 * c + 3 * static_cast<std::size_t>(m);
        const double df = cell_grad[gi] * le.v[0] + cell_grad[gi + 1] * le.v[1] +
                          cell_grad[gi + 2] * le.v[2];
        const std::size_t idx = 5 * c + static_cast<std::size_t>(m);
        const double qc = prim_comp(prim[c], m);
        const double dext = (df >= 0.0) ? (q_max[idx] - qc) : (q_min[idx] - qc);
        const double eps2 = eb * dq_glob2[m];
        constexpr double kRt = 1.0;
        const double ab = std::fmax(0.0, dext * df);
        const double den = kRt * (df * df + eps2);
        const double t = (den > 0.0) ? std::fmin(1.0, (ab + kRt * eps2) / den) : 1.0;
        const double phi_f = t * t * (3.0 - 2.0 * t);
        phi[m] = std::fmin(phi[m], phi_f);
      }
    }
    for (int m = 0; m < 5; ++m) phi_out[5 * c + static_cast<std::size_t>(m)] = phi[m];
  });
}

}  // namespace rans
