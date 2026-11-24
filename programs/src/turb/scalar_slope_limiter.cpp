// ============================================================================
// ① 役割 (Role):
//    スカラー 1 成分の Venkatakrishnan 勾配制限関数のセル一括実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - ScalarVenkatakrishnanLimiter::compute_limiters():
//      φ = min_f (r² + 2r + η²)/(r² + r + 2 + η²)、r = Δ_ext/Δ_f、
//      η² = (Kh)³/Δ_f²、Δ_f = (∇q·n_f)·s_f、
//      Δ_ext = (Δ_f>0) ? q_max − q_c : q_min − q_c（立石 (2015) 式(4.25)）。
//    - 演算順・零除算ガード・η² 発散時の扱いは既存 5 成分版
//      src/recon/slope_limiter.cpp の eval_vk_phi() / compute_limiters() と同一。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch5-second-order-mms.md Task 1
//    - docs/superpowers/specs/2026-11-24-s6-ch5-mms-second-order-design.md 6.2
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2 (式4.25)
// ============================================================================
#include "rans/turb/scalar_slope_limiter.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

#include "rans/core/parallel_for.hpp"

namespace rans {
namespace {

// 既存 5 成分版 eval_vk_phi() と同じ式・同じ演算順のスカラー写し。
// r が負なら 0、Δ_f が零または非有限なら制限しない（1 を返す）。
// η² が無限大なら 1（リミッタを効かせない側へ倒す）。
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters): 既存版と同じ統一的な引数順。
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

// セル別隣接 CSR を 1 メッシュ 1 回だけ構築する。
// 追加順 = 内面昇順 → 周期ペア出現順 → 境界面昇順で、既存 5 成分版の
// ensure_limiter_csr(slope_limiter.cpp) と同じ減約順（将来の並列化でビット一致）。
// gather は内面と周期のみ、limit は境界面も含める点も既存版と同じ。
bool ensure_scalar_csr(const Mesh& mesh, LimiterCsrCache& csr) {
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
  for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(mesh.faces.size());
       ++fi) {
    ++csr.limit_off[static_cast<std::size_t>(mesh.faces[static_cast<std::size_t>(fi)].owner) + 1];
  }
  for (std::size_t c = 0; c < nc; ++c) {
    csr.gather_off[c + 1] += csr.gather_off[c];
    csr.limit_off[c + 1] += csr.limit_off[c];
  }
  csr.gather_other.assign(csr.gather_off[nc], 0);
  csr.limit_adj.assign(csr.limit_off[nc], LimiterCsrCache::LimitEntry{});
  std::vector<std::size_t> g_cur = csr.gather_off;
  std::vector<std::size_t> l_cur = csr.limit_off;
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    const std::size_t a = static_cast<std::size_t>(f.owner);
    const std::size_t b = static_cast<std::size_t>(f.neighbour);
    csr.gather_other[g_cur[a]++] = b;
    csr.gather_other[g_cur[b]++] = a;
    csr.limit_adj[l_cur[a]++] = {{f.normal[0], f.normal[1], f.normal[2]}, f.d_owner};
    csr.limit_adj[l_cur[b]++] = {{f.normal[0], f.normal[1], f.normal[2]}, -f.d_neighbour};
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    const std::size_t a = static_cast<std::size_t>(pp.cell_a);
    const std::size_t b = static_cast<std::size_t>(pp.cell_b);
    csr.gather_other[g_cur[a]++] = b;
    csr.gather_other[g_cur[b]++] = a;
    const FaceGeom& fa = mesh.faces[static_cast<std::size_t>(pp.face_a)];
    const FaceGeom& fb = mesh.faces[static_cast<std::size_t>(pp.face_b)];
    csr.limit_adj[l_cur[a]++] = {{fa.normal[0], fa.normal[1], fa.normal[2]}, fa.d_owner};
    csr.limit_adj[l_cur[b]++] = {{fb.normal[0], fb.normal[1], fb.normal[2]}, fb.d_owner};
  }
  for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(mesh.faces.size());
       ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    csr.limit_adj[l_cur[static_cast<std::size_t>(f.owner)]++] = {
        {f.normal[0], f.normal[1], f.normal[2]}, f.d_owner};
  }
  csr.mesh = &mesh;
  csr.cells = mesh.n_cells;
  csr.int_faces = mesh.n_interior_faces;
  return true;
}

}  // namespace

ScalarVenkatakrishnanLimiter::ScalarVenkatakrishnanLimiter(double k) : k_(k) {
  if (!std::isfinite(k_) || k_ < 0.0) {
    throw SolverError(ErrCode::InvalidParameter,
                      "ScalarVenkatakrishnanLimiter k must be finite and >= 0");
  }
}

// NOLINTBEGIN(bugprone-easily-swappable-parameters): ScalarSlopeLimiter の統一 API。
void ScalarVenkatakrishnanLimiter::compute_limiters(const Mesh& mesh,
                                                    std::span<const double> q,
                                                    std::span<const double> grad3,
                                                    std::span<double> phi_out) const {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (q.size() != nc || grad3.size() != 3 * nc || phi_out.size() != nc) {
    throw SolverError(ErrCode::CountMismatch,
                      "ScalarVenkatakrishnanLimiter input/output span size mismatch");
  }
  if (nc == 0) return;
  ensure_scalar_csr(mesh, csr_);

  q_min_.resize(nc);
  q_max_.resize(nc);
  eps3_.resize(nc);

  parallel_for_heavy(0, nc, [&](std::size_t c) {
    q_min_[c] = q[c];
    q_max_[c] = q[c];
    phi_out[c] = 1.0;
    // k は部品構築時に固定されループ内で変化しない（部品選択はループ外）。
    if (k_ > 0.0) {
      const double kh = k_ * std::cbrt(mesh.cell_volume[c]);
      eps3_[c] = kh * kh * kh;
    } else {
      eps3_[c] = 0.0;
    }
  });

  // 近傍 min/max gather（内面＋周期。既存 5 成分版と同じ面順・同じ減約順）。
  parallel_for_heavy(0, nc, [&](std::size_t c) {
    for (std::size_t e = csr_.gather_off[c]; e < csr_.gather_off[c + 1]; ++e) {
      const double vb = q[csr_.gather_other[e]];
      q_min_[c] = std::fmin(q_min_[c], vb);
      q_max_[c] = std::fmax(q_max_[c], vb);
    }
  });

  const double k = k_;
  parallel_for_heavy(0, nc, [&](std::size_t c) {
    const double e3 = eps3_[c];
    double phi = 1.0;
    for (std::size_t e = csr_.limit_off[c]; e < csr_.limit_off[c + 1]; ++e) {
      const LimiterCsrCache::LimitEntry& le = csr_.limit_adj[e];
      const double gn = grad3[3 * c + 0] * le.v[0] + grad3[3 * c + 1] * le.v[1] +
                        grad3[3 * c + 2] * le.v[2];
      const double df = gn * le.sdist;
      // 零除算ガード（既存版と同じ）。部品選択の分岐ではない。
      if (df == 0.0) continue;
      const double qc = q[c];
      const double dext = (df > 0.0) ? (q_max_[c] - qc) : (q_min_[c] - qc);
      const double phi_f = eval_vk_phi(dext, df, e3, k);
      phi = std::fmin(phi, phi_f);
    }
    phi_out[c] = phi;
  });
}
// NOLINTEND(bugprone-easily-swappable-parameters)

}  // namespace rans
