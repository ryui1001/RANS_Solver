// ============================================================================
// ① 役割 (Role):
//    任意格子上の並進・回転周期パッチの 1 対 1 ペアリング実装（SpatialIndex3D 使用）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - attach_periodic_translation(): x_b = x_a + T, n_b = -n_a
//    - attach_periodic_rotation():    x_b = O + R (x_a - O), n_b = -R n_a
// ③ 対応する設計書セクション (Design Reference):
//    - docs/roadmap.md §S7
// ============================================================================
#include "rans/mesh/periodic_pairing.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "rans/core/state.hpp"
#include "rans/mesh/spatial_index.hpp"

namespace rans {
namespace {

std::array<double, 9> rodrigues_matrix(const std::array<double, 3>& axis_in, double angle) {
  const double mag = std::sqrt(axis_in[0] * axis_in[0] + axis_in[1] * axis_in[1] +
                               axis_in[2] * axis_in[2]);
  if (mag <= 1.0e-15) {
    throw SolverError(ErrCode::InvalidParameter, "periodic rotation axis has zero length");
  }
  const double kx = axis_in[0] / mag;
  const double ky = axis_in[1] / mag;
  const double kz = axis_in[2] / mag;
  const double c = std::cos(angle);
  const double s = std::sin(angle);
  const double omc = 1.0 - c;
  return {
      c + kx * kx * omc,      kx * ky * omc - kz * s, kx * kz * omc + ky * s,
      ky * kx * omc + kz * s, c + ky * ky * omc,      ky * kz * omc - kx * s,
      kz * kx * omc - ky * s, kz * ky * omc + kx * s, c + kz * kz * omc,
  };
}

void mat3_vec(const std::array<double, 9>& r, const double in[3], double out[3]) {
  out[0] = r[0] * in[0] + r[1] * in[1] + r[2] * in[2];
  out[1] = r[3] * in[0] + r[4] * in[1] + r[5] * in[2];
  out[2] = r[6] * in[0] + r[7] * in[1] + r[8] * in[2];
}

PeriodicPairingStats pair_impl(Mesh& mesh, std::string_view patch_a, std::string_view patch_b,
                               bool is_rot, const std::array<double, 3>& trans,
                               const std::array<double, 3>& origin,
                               const std::array<double, 9>& rot, double rel_tol) {
  if (patch_a == patch_b) {
    throw SolverError(ErrCode::InvalidParameter, "periodic patch_a and patch_b must differ");
  }
  const BoundaryPatch* pa = mesh.find_patch(patch_a);
  const BoundaryPatch* pb = mesh.find_patch(patch_b);
  if (!pa || !pb) {
    throw SolverError(ErrCode::InvalidParameter,
                      "periodic patch not found: " + std::string(patch_a) + " / " +
                          std::string(patch_b));
  }
  if (pa->face_ids.empty() || pa->face_ids.size() != pb->face_ids.size()) {
    throw SolverError(ErrCode::InvalidMesh,
                      "periodic patch face count mismatch: " + std::to_string(pa->face_ids.size()) +
                          " vs " + std::to_string(pb->face_ids.size()));
  }

  const std::size_t nf = pa->face_ids.size();
  std::vector<double> b_pts(3 * nf, 0.0);
  for (std::size_t i = 0; i < nf; ++i) {
    const FaceGeom& fb = mesh.faces[static_cast<std::size_t>(pb->face_ids[i])];
    b_pts[3 * i + 0] = fb.centroid[0];
    b_pts[3 * i + 1] = fb.centroid[1];
    b_pts[3 * i + 2] = fb.centroid[2];
  }
  SpatialIndex3D tree;
  tree.build(b_pts, nf);

  std::vector<unsigned char> used_b(nf, 0);
  PeriodicPairingStats stats{};
  stats.n_pairs = nf;
  stats.min_normal_dot = 1.0;

  std::vector<PeriodicPair> new_pairs;
  new_pairs.reserve(nf);

  for (std::size_t i = 0; i < nf; ++i) {
    const long long fa_id = pa->face_ids[i];
    const FaceGeom& fa = mesh.faces[static_cast<std::size_t>(fa_id)];
    double target[3]{};
    double na_rot[3]{fa.normal[0], fa.normal[1], fa.normal[2]};
    if (!is_rot) {
      target[0] = fa.centroid[0] + trans[0];
      target[1] = fa.centroid[1] + trans[1];
      target[2] = fa.centroid[2] + trans[2];
    } else {
      const double rel[3] = {fa.centroid[0] - origin[0], fa.centroid[1] - origin[1],
                             fa.centroid[2] - origin[2]};
      double rel_rot[3]{};
      mat3_vec(rot, rel, rel_rot);
      target[0] = origin[0] + rel_rot[0];
      target[1] = origin[1] + rel_rot[1];
      target[2] = origin[2] + rel_rot[2];
      mat3_vec(rot, fa.normal, na_rot);
    }

    const auto [d2, j] = tree.nearest(target);
    const double dist = std::sqrt(std::max(0.0, d2));
    if (used_b[j]) {
      throw SolverError(ErrCode::InvalidMesh, "periodic pairing is not one-to-one (duplicate partner)");
    }
    used_b[j] = 1;

    const long long fb_id = pb->face_ids[j];
    const FaceGeom& fb = mesh.faces[static_cast<std::size_t>(fb_id)];
    const double char_len = std::sqrt(std::max(fa.area, 1.0e-30));
    const double area_rel = std::abs(fa.area - fb.area) / std::max(fa.area, 1.0e-30);
    const double ndot = na_rot[0] * fb.normal[0] + na_rot[1] * fb.normal[1] +
                        na_rot[2] * fb.normal[2];

    if (dist > std::max(rel_tol * char_len, 1.0e-9)) {
      throw SolverError(ErrCode::InvalidMesh,
                        "periodic centroid mismatch exceeds tolerance: dist=" + std::to_string(dist));
    }
    if (area_rel > std::max(10.0 * rel_tol, 1.0e-3)) {
      throw SolverError(ErrCode::InvalidMesh,
                        "periodic face area mismatch: rel=" + std::to_string(area_rel));
    }
    if (ndot > -0.995) {
      throw SolverError(ErrCode::InvalidMesh,
                        "periodic face normals are not anti-parallel: dot=" + std::to_string(ndot));
    }

    stats.max_centroid_err = std::max(stats.max_centroid_err, dist);
    stats.max_rel_area_err = std::max(stats.max_rel_area_err, area_rel);
    stats.min_normal_dot = std::min(stats.min_normal_dot, ndot);

    PeriodicPair pp{};
    pp.face_a = fa_id;
    pp.face_b = fb_id;
    pp.cell_a = fa.owner;
    pp.cell_b = fb.owner;
    if (!is_rot) {
      pp.separation[0] = trans[0];
      pp.separation[1] = trans[1];
      pp.separation[2] = trans[2];
      pp.is_rotational = false;
    } else {
      pp.separation[0] = fb.centroid[0] - fa.centroid[0];
      pp.separation[1] = fb.centroid[1] - fa.centroid[1];
      pp.separation[2] = fb.centroid[2] - fa.centroid[2];
      for (int k = 0; k < 9; ++k) pp.rot_a_to_b[k] = rot[k];
      pp.is_rotational = true;
    }
    new_pairs.push_back(pp);
  }

  mesh.periodic_pairs.insert(mesh.periodic_pairs.end(), new_pairs.begin(), new_pairs.end());
  // Remove paired patches from mesh.patches since periodic faces are covered by periodic_pairs
  std::erase_if(mesh.patches, [&](const BoundaryPatch& p) {
    return p.name == patch_a || p.name == patch_b;
  });
  mesh.invalidate_topology();
  mesh.validate();
  return stats;
}

}  // namespace

PeriodicPairingStats attach_periodic_translation(
    Mesh& mesh, std::string_view patch_a, std::string_view patch_b,
    const std::array<double, 3>& translation_a_to_b, double rel_tol) {
  const std::array<double, 3> zero{0.0, 0.0, 0.0};
  const std::array<double, 9> eye{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  return pair_impl(mesh, patch_a, patch_b, false, translation_a_to_b, zero, eye, rel_tol);
}

PeriodicPairingStats attach_periodic_rotation(
    Mesh& mesh, std::string_view patch_a, std::string_view patch_b,
    const std::array<double, 3>& axis_origin, const std::array<double, 3>& axis_unit,
    double angle_rad, double rel_tol) {
  const std::array<double, 3> zero{0.0, 0.0, 0.0};
  const std::array<double, 9> rot = rodrigues_matrix(axis_unit, angle_rad);
  return pair_impl(mesh, patch_a, patch_b, true, zero, axis_origin, rot, rel_tol);
}

}  // namespace rans
