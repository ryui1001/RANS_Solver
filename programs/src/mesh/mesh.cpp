// ============================================================================
// ① 役割 (Role):
//    rans::Mesh のパッチ検索および幾何・位相・境界被覆の整合性検証の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - Mesh::find_patch(std::string_view)
//    - Mesh::validate(): 体積正値性、内面先行配置、表面積閉合、全境界面被覆の検証
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.1, §7.1
//    - docs/refactoring_implementation_plan.md Task 1, Review Focus #2
// ============================================================================
#include "rans/mesh/mesh.hpp"

#include <cmath>
#include <set>
#include <string>

#include "rans/core/state.hpp"

namespace rans {

const BoundaryPatch* Mesh::find_patch(std::string_view name) const {
  for (const BoundaryPatch& p : patches) {
    if (p.name == name) return &p;
  }
  return nullptr;
}

const MeshTopology& Mesh::topology() const {
  if (!topology_cache_ || topology_cache_->n_cells != n_cells ||
      topology_cache_->n_faces != static_cast<long long>(faces.size()) ||
      topology_cache_->n_interior_faces != n_interior_faces) {
    topology_cache_ = std::make_shared<MeshTopology>(build_mesh_topology(*this));
  }
  return *topology_cache_;
}

void Mesh::validate() const {
  if (n_cells <= 0) {
    throw SolverError(ErrCode::InvalidMesh, "mesh must contain at least one cell");
  }
  if (n_interior_faces < 0 || n_boundary_faces <= 0) {
    throw SolverError(ErrCode::InvalidMesh,
                      "mesh must have non-negative interior and positive boundary face counts");
  }
  const long long total_faces = n_interior_faces + n_boundary_faces;
  if (static_cast<long long>(faces.size()) != total_faces) {
    throw SolverError(ErrCode::CountMismatch,
                      "mesh faces.size() does not match n_interior_faces + n_boundary_faces");
  }
  const std::size_t nc = static_cast<std::size_t>(n_cells);
  if (cell_volume.size() != nc || cell_inv_volume.size() != nc ||
      cell_h.size() != nc || cell_centroid.size() != 3 * nc) {
    throw SolverError(ErrCode::CountMismatch, "cell geometry vector sizes do not match n_cells");
  }

  for (long long c = 0; c < n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    if (!std::isfinite(cell_volume[idx]) || !(cell_volume[idx] > 0.0) ||
        !std::isfinite(cell_inv_volume[idx]) || !(cell_inv_volume[idx] > 0.0) ||
        !std::isfinite(cell_h[idx]) || !(cell_h[idx] > 0.0)) {
      throw SolverError(ErrCode::InvalidMesh,
                        "non-positive or non-finite cell volume/h",
                        "cell=" + std::to_string(c));
    }
    for (int d = 0; d < 3; ++d) {
      if (!std::isfinite(cell_centroid[3 * idx + static_cast<std::size_t>(d)])) {
        throw SolverError(ErrCode::InvalidMesh, "non-finite cell centroid",
                          "cell=" + std::to_string(c));
      }
    }
  }

  std::vector<double> sum_sx(nc, 0.0), sum_sy(nc, 0.0), sum_sz(nc, 0.0), sum_area(nc, 0.0);

  for (long long fi = 0; fi < total_faces; ++fi) {
    const FaceGeom& f = faces[static_cast<std::size_t>(fi)];
    if (f.owner < 0 || f.owner >= n_cells) {
      throw SolverError(ErrCode::InvalidMesh, "face owner out of range",
                        "face=" + std::to_string(fi));
    }
    if (!std::isfinite(f.area) || !(f.area > 0.0) ||
        !std::isfinite(f.d_owner) || !(f.d_owner > 0.0)) {
      throw SolverError(ErrCode::InvalidMesh, "invalid face area or d_owner",
                        "face=" + std::to_string(fi));
    }
    if (!std::isfinite(f.face_radius) || f.face_radius < 0.0) {
      throw SolverError(ErrCode::InvalidMesh, "invalid face_radius",
                        "face=" + std::to_string(fi));
    }
    for (int d = 0; d < 3; ++d) {
      if (!std::isfinite(f.area_vec[d]) || !std::isfinite(f.normal[d]) ||
          !std::isfinite(f.centroid[d])) {
        throw SolverError(ErrCode::InvalidMesh, "non-finite face geometry vector",
                          "face=" + std::to_string(fi));
      }
    }
    const std::size_t own = static_cast<std::size_t>(f.owner);
    sum_sx[own] += f.area_vec[0];
    sum_sy[own] += f.area_vec[1];
    sum_sz[own] += f.area_vec[2];
    sum_area[own] += f.area;

    if (fi < n_interior_faces) {
      if (f.neighbour < 0 || f.neighbour >= n_cells || f.neighbour == f.owner) {
        throw SolverError(ErrCode::InvalidMesh,
                          "interior face has invalid neighbour cell index",
                          "face=" + std::to_string(fi));
      }
      if (!std::isfinite(f.d_neighbour) || !(f.d_neighbour > 0.0)) {
        throw SolverError(ErrCode::InvalidMesh, "invalid interior face d_neighbour",
                          "face=" + std::to_string(fi));
      }
      const std::size_t nb = static_cast<std::size_t>(f.neighbour);
      sum_sx[nb] -= f.area_vec[0];
      sum_sy[nb] -= f.area_vec[1];
      sum_sz[nb] -= f.area_vec[2];
      sum_area[nb] += f.area;
    } else {
      if (f.neighbour != -1) {
        throw SolverError(ErrCode::InvalidMesh,
                          "boundary face must have neighbour == -1",
                          "face=" + std::to_string(fi));
      }
    }
  }

  for (long long c = 0; c < n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    const double res = std::hypot(std::hypot(sum_sx[idx], sum_sy[idx]), sum_sz[idx]);
    if (!(sum_area[idx] > 0.0) || res > 1e-12 * sum_area[idx]) {
      throw SolverError(ErrCode::InvalidMesh,
                        "cell surface area closure violation",
                        "cell=" + std::to_string(c));
    }
  }

  std::vector<int> bnd_cov(static_cast<std::size_t>(n_boundary_faces), 0);
  std::set<std::string> patch_names;
  for (const BoundaryPatch& p : patches) {
    if (p.name.empty()) {
      throw SolverError(ErrCode::InvalidBc, "boundary patch has empty name");
    }
    if (!patch_names.insert(p.name).second) {
      throw SolverError(ErrCode::InvalidBc, "duplicate boundary patch name", p.name);
    }
    for (long long fi : p.face_ids) {
      if (fi < n_interior_faces || fi >= total_faces) {
        throw SolverError(ErrCode::InvalidBc,
                          "boundary patch references non-boundary or out-of-range face",
                          p.name);
      }
      const std::size_t bi = static_cast<std::size_t>(fi - n_interior_faces);
      if (++bnd_cov[bi] > 1) {
        throw SolverError(ErrCode::InvalidBc,
                          "boundary face assigned more than once across patches/periodic",
                          "face=" + std::to_string(fi));
      }
    }
  }

  for (const PeriodicPair& pp : periodic_pairs) {
    if (pp.face_a < n_interior_faces || pp.face_a >= total_faces ||
        pp.face_b < n_interior_faces || pp.face_b >= total_faces ||
        pp.face_a == pp.face_b) {
      throw SolverError(ErrCode::InvalidBc,
                        "periodic pair references invalid or duplicate boundary face");
    }
    const FaceGeom& fa = faces[static_cast<std::size_t>(pp.face_a)];
    const FaceGeom& fb = faces[static_cast<std::size_t>(pp.face_b)];
    if (pp.cell_a != fa.owner || pp.cell_b != fb.owner) {
      throw SolverError(ErrCode::InvalidBc,
                        "periodic pair cell indices do not match face owners");
    }
    if (std::fabs(fa.area - fb.area) > 1e-5 * std::fmax(1.0, fa.area)) {
      throw SolverError(ErrCode::InvalidBc, "periodic pair face areas differ");
    }
    double sax = fa.area_vec[0], say = fa.area_vec[1], saz = fa.area_vec[2];
    if (pp.is_rotational) {
      const double* r = pp.rot_a_to_b;
      const double rx = r[0] * sax + r[1] * say + r[2] * saz;
      const double ry = r[3] * sax + r[4] * say + r[5] * saz;
      const double rz = r[6] * sax + r[7] * say + r[8] * saz;
      sax = rx;
      say = ry;
      saz = rz;
    }
    const double ndiff = std::hypot(
        std::hypot(sax + fb.area_vec[0], say + fb.area_vec[1]),
        saz + fb.area_vec[2]);
    if (ndiff > 1e-4 * std::fmax(1.0, fa.area)) {
      throw SolverError(ErrCode::InvalidBc, "periodic pair face normals are not opposite");
    }
    const std::size_t ba = static_cast<std::size_t>(pp.face_a - n_interior_faces);
    const std::size_t bb = static_cast<std::size_t>(pp.face_b - n_interior_faces);
    if (++bnd_cov[ba] > 1 || ++bnd_cov[bb] > 1) {
      throw SolverError(ErrCode::InvalidBc,
                        "periodic face also assigned to another patch or pair");
    }
  }

  long long uncovered = 0;
  for (int c : bnd_cov) {
    if (c == 0) ++uncovered;
  }
  if (uncovered > 0) {
    throw SolverError(ErrCode::InvalidBc,
                      "mesh has unassigned boundary faces not covered by patches or periodic pairs",
                      "uncovered=" + std::to_string(uncovered));
  }
}

}  // namespace rans
