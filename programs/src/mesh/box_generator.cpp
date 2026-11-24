// ============================================================================
// ① 役割 (Role):
//    直交構造格子を生成し、内面先行・周期ペア・境界パッチ付き rans::Mesh を構築する実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - BoxMeshGenerator::build(): セル体積 ΔV = dx dy dz, 面法線 ΔS, 距離 d_owner/d_neighbour,
//      周期ペアおよび非周期境界パッチの構築と Mesh::validate()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.1, §7.1
//    - docs/refactoring_implementation_plan.md Task 1
// ============================================================================
#include "rans/mesh/box_generator.hpp"

#include <algorithm>
#include <cmath>
#include <unordered_map>

#include "rans/core/state.hpp"

namespace rans {

namespace {

std::vector<double> resolve_nodes(int n, double length, const std::vector<double>& custom,
                                  const char* axis) {
  if (n < 1) {
    throw SolverError(ErrCode::InvalidMesh, std::string(axis) + " cell count must be >= 1");
  }
  if (!custom.empty()) {
    if (static_cast<int>(custom.size()) != n + 1) {
      throw SolverError(ErrCode::CountMismatch,
                        std::string(axis) + " node array size does not match n + 1");
    }
    for (std::size_t i = 0; i < custom.size(); ++i) {
      if (!std::isfinite(custom[i])) {
        throw SolverError(ErrCode::InvalidMesh, std::string(axis) + " node is non-finite");
      }
      if (i > 0 && !(custom[i] > custom[i - 1])) {
        throw SolverError(ErrCode::InvalidMesh,
                          std::string(axis) + " nodes must be strictly increasing");
      }
    }
    return custom;
  }
  if (!std::isfinite(length) || !(length > 0.0)) {
    throw SolverError(ErrCode::InvalidMesh, std::string(axis) + " length must be positive");
  }
  std::vector<double> nodes(static_cast<std::size_t>(n + 1));
  for (int i = 0; i <= n; ++i) {
    nodes[static_cast<std::size_t>(i)] = length * static_cast<double>(i) / static_cast<double>(n);
  }
  return nodes;
}

}  // namespace

BoxMeshGenerator::BoxMeshGenerator(BoxSpec spec) : spec_(std::move(spec)) {}

Mesh BoxMeshGenerator::build() const {
  const std::vector<double> x = resolve_nodes(spec_.nx, spec_.lx, spec_.x_nodes, "x");
  const std::vector<double> y = resolve_nodes(spec_.ny, spec_.ly, spec_.y_nodes, "y");
  const std::vector<double> z = resolve_nodes(spec_.nz, spec_.lz, spec_.z_nodes, "z");

  const int nx = spec_.nx;
  const int ny = spec_.ny;
  const int nz = spec_.nz;
  const long long n_cells = static_cast<long long>(nx) * ny * nz;

  auto cell_id = [nx, ny](int i, int j, int k) -> long long {
    return static_cast<long long>(i) +
           static_cast<long long>(nx) *
               (static_cast<long long>(j) + static_cast<long long>(ny) * k);
  };

  Mesh m;
  m.n_cells = n_cells;
  m.cell_volume.resize(static_cast<std::size_t>(n_cells));
  m.cell_inv_volume.resize(static_cast<std::size_t>(n_cells));
  m.cell_centroid.resize(static_cast<std::size_t>(3 * n_cells));
  m.cell_h.resize(static_cast<std::size_t>(n_cells));

  for (int k = 0; k < nz; ++k) {
    const double dz = z[static_cast<std::size_t>(k + 1)] - z[static_cast<std::size_t>(k)];
    const double cz = 0.5 * (z[static_cast<std::size_t>(k)] + z[static_cast<std::size_t>(k + 1)]);
    for (int j = 0; j < ny; ++j) {
      const double dy = y[static_cast<std::size_t>(j + 1)] - y[static_cast<std::size_t>(j)];
      const double cy = 0.5 * (y[static_cast<std::size_t>(j)] + y[static_cast<std::size_t>(j + 1)]);
      for (int i = 0; i < nx; ++i) {
        const double dx = x[static_cast<std::size_t>(i + 1)] - x[static_cast<std::size_t>(i)];
        const double cx = 0.5 * (x[static_cast<std::size_t>(i)] + x[static_cast<std::size_t>(i + 1)]);
        const std::size_t c = static_cast<std::size_t>(cell_id(i, j, k));
        const double vol = dx * dy * dz;
        m.cell_volume[c] = vol;
        m.cell_inv_volume[c] = 1.0 / vol;
        m.cell_h[c] = std::min(dx, std::min(dy, dz));
        m.cell_centroid[3 * c + 0] = cx;
        m.cell_centroid[3 * c + 1] = cy;
        m.cell_centroid[3 * c + 2] = cz;
      }
    }
  }

  // NOLINTBEGIN(bugprone-easily-swappable-parameters): 11 個の double 引数は S1 実装からの
  // 既存様式(面積成分・面心・投影距離)。末尾の radius は面実寸(FaceGeom::face_radius 用)。
  auto make_face = [](long long owner, long long neighbour, double sx, double sy, double sz,
                      double fx, double fy, double fz, double d_own, double d_nb,
                      double radius) -> FaceGeom {
    FaceGeom f;
    f.owner = owner;
    f.neighbour = neighbour;
    f.area_vec[0] = sx;
    f.area_vec[1] = sy;
    f.area_vec[2] = sz;
    f.area = std::hypot(std::hypot(sx, sy), sz);
    f.normal[0] = sx / f.area;
    f.normal[1] = sy / f.area;
    f.normal[2] = sz / f.area;
    f.centroid[0] = fx;
    f.centroid[1] = fy;
    f.centroid[2] = fz;
    f.d_owner = d_own;
    f.d_neighbour = d_nb;
    f.face_radius = radius;
    return f;
  };
  // NOLINTEND(bugprone-easily-swappable-parameters)

  // 1. Interior faces first: x-normal, y-normal, z-normal
  for (int k = 0; k < nz; ++k) {
    const double dz = z[static_cast<std::size_t>(k + 1)] - z[static_cast<std::size_t>(k)];
    const double fz = 0.5 * (z[static_cast<std::size_t>(k)] + z[static_cast<std::size_t>(k + 1)]);
    for (int j = 0; j < ny; ++j) {
      const double dy = y[static_cast<std::size_t>(j + 1)] - y[static_cast<std::size_t>(j)];
      const double fy = 0.5 * (y[static_cast<std::size_t>(j)] + y[static_cast<std::size_t>(j + 1)]);
      const double area = dy * dz;
      for (int i = 1; i < nx; ++i) {
        const double d_own = 0.5 * (x[static_cast<std::size_t>(i)] - x[static_cast<std::size_t>(i - 1)]);
        const double d_nb = 0.5 * (x[static_cast<std::size_t>(i + 1)] - x[static_cast<std::size_t>(i)]);
        m.faces.push_back(make_face(cell_id(i - 1, j, k), cell_id(i, j, k), area, 0.0, 0.0,
                                    x[static_cast<std::size_t>(i)], fy, fz, d_own, d_nb,
                                    0.5 * std::hypot(dy, dz)));
      }
    }
  }
  for (int k = 0; k < nz; ++k) {
    const double dz = z[static_cast<std::size_t>(k + 1)] - z[static_cast<std::size_t>(k)];
    const double fz = 0.5 * (z[static_cast<std::size_t>(k)] + z[static_cast<std::size_t>(k + 1)]);
    for (int j = 1; j < ny; ++j) {
      const double d_own = 0.5 * (y[static_cast<std::size_t>(j)] - y[static_cast<std::size_t>(j - 1)]);
      const double d_nb = 0.5 * (y[static_cast<std::size_t>(j + 1)] - y[static_cast<std::size_t>(j)]);
      for (int i = 0; i < nx; ++i) {
        const double dx = x[static_cast<std::size_t>(i + 1)] - x[static_cast<std::size_t>(i)];
        const double fx = 0.5 * (x[static_cast<std::size_t>(i)] + x[static_cast<std::size_t>(i + 1)]);
        const double area = dx * dz;
        m.faces.push_back(make_face(cell_id(i, j - 1, k), cell_id(i, j, k), 0.0, area, 0.0,
                                    fx, y[static_cast<std::size_t>(j)], fz, d_own, d_nb,
                                    0.5 * std::hypot(dx, dz)));
      }
    }
  }
  for (int k = 1; k < nz; ++k) {
    const double d_own = 0.5 * (z[static_cast<std::size_t>(k)] - z[static_cast<std::size_t>(k - 1)]);
    const double d_nb = 0.5 * (z[static_cast<std::size_t>(k + 1)] - z[static_cast<std::size_t>(k)]);
    for (int j = 0; j < ny; ++j) {
      const double dy = y[static_cast<std::size_t>(j + 1)] - y[static_cast<std::size_t>(j)];
      const double fy = 0.5 * (y[static_cast<std::size_t>(j)] + y[static_cast<std::size_t>(j + 1)]);
      for (int i = 0; i < nx; ++i) {
        const double dx = x[static_cast<std::size_t>(i + 1)] - x[static_cast<std::size_t>(i)];
        const double fx = 0.5 * (x[static_cast<std::size_t>(i)] + x[static_cast<std::size_t>(i + 1)]);
        const double area = dx * dy;
        m.faces.push_back(make_face(cell_id(i, j, k - 1), cell_id(i, j, k), 0.0, 0.0, area,
                                    fx, fy, z[static_cast<std::size_t>(k)], d_own, d_nb,
                                    0.5 * std::hypot(dx, dy)));
      }
    }
  }
  m.n_interior_faces = static_cast<long long>(m.faces.size());

  // 2. Boundary faces: 6 sides (xmin, xmax, ymin, ymax, zmin, zmax)
  std::array<std::vector<long long>, 6> side_faces;
  auto push_bnd = [&](int side, const FaceGeom& fg) {
    const long long fid = static_cast<long long>(m.faces.size());
    m.faces.push_back(fg);
    side_faces[static_cast<std::size_t>(side)].push_back(fid);
  };

  for (int k = 0; k < nz; ++k) {
    const double dz = z[static_cast<std::size_t>(k + 1)] - z[static_cast<std::size_t>(k)];
    const double fz = 0.5 * (z[static_cast<std::size_t>(k)] + z[static_cast<std::size_t>(k + 1)]);
    for (int j = 0; j < ny; ++j) {
      const double dy = y[static_cast<std::size_t>(j + 1)] - y[static_cast<std::size_t>(j)];
      const double fy = 0.5 * (y[static_cast<std::size_t>(j)] + y[static_cast<std::size_t>(j + 1)]);
      const double area = dy * dz;
      push_bnd(0, make_face(cell_id(0, j, k), -1, -area, 0.0, 0.0, x[0], fy, fz,
                            0.5 * (x[1] - x[0]), 0.0, 0.5 * std::hypot(dy, dz)));
      push_bnd(1, make_face(cell_id(nx - 1, j, k), -1, area, 0.0, 0.0,
                            x[static_cast<std::size_t>(nx)], fy, fz,
                            0.5 * (x[static_cast<std::size_t>(nx)] - x[static_cast<std::size_t>(nx - 1)]), 0.0,
                            0.5 * std::hypot(dy, dz)));
    }
  }
  for (int k = 0; k < nz; ++k) {
    const double dz = z[static_cast<std::size_t>(k + 1)] - z[static_cast<std::size_t>(k)];
    const double fz = 0.5 * (z[static_cast<std::size_t>(k)] + z[static_cast<std::size_t>(k + 1)]);
    for (int i = 0; i < nx; ++i) {
      const double dx = x[static_cast<std::size_t>(i + 1)] - x[static_cast<std::size_t>(i)];
      const double fx = 0.5 * (x[static_cast<std::size_t>(i)] + x[static_cast<std::size_t>(i + 1)]);
      const double area = dx * dz;
      push_bnd(2, make_face(cell_id(i, 0, k), -1, 0.0, -area, 0.0, fx, y[0], fz,
                            0.5 * (y[1] - y[0]), 0.0, 0.5 * std::hypot(dx, dz)));
      push_bnd(3, make_face(cell_id(i, ny - 1, k), -1, 0.0, area, 0.0, fx,
                            y[static_cast<std::size_t>(ny)], fz,
                            0.5 * (y[static_cast<std::size_t>(ny)] - y[static_cast<std::size_t>(ny - 1)]), 0.0,
                            0.5 * std::hypot(dx, dz)));
    }
  }
  for (int j = 0; j < ny; ++j) {
    const double dy = y[static_cast<std::size_t>(j + 1)] - y[static_cast<std::size_t>(j)];
    const double fy = 0.5 * (y[static_cast<std::size_t>(j)] + y[static_cast<std::size_t>(j + 1)]);
    for (int i = 0; i < nx; ++i) {
      const double dx = x[static_cast<std::size_t>(i + 1)] - x[static_cast<std::size_t>(i)];
      const double fx = 0.5 * (x[static_cast<std::size_t>(i)] + x[static_cast<std::size_t>(i + 1)]);
      const double area = dx * dy;
      push_bnd(4, make_face(cell_id(i, j, 0), -1, 0.0, 0.0, -area, fx, fy, z[0],
                            0.5 * (z[1] - z[0]), 0.0, 0.5 * std::hypot(dx, dy)));
      push_bnd(5, make_face(cell_id(i, j, nz - 1), -1, 0.0, 0.0, area, fx, fy,
                            z[static_cast<std::size_t>(nz)],
                            0.5 * (z[static_cast<std::size_t>(nz)] - z[static_cast<std::size_t>(nz - 1)]), 0.0,
                            0.5 * std::hypot(dx, dy)));
    }
  }
  m.n_boundary_faces = static_cast<long long>(m.faces.size()) - m.n_interior_faces;

  std::unordered_map<std::string, std::size_t> patch_map;
  for (int axis = 0; axis < 3; ++axis) {
    const std::size_t s_lo = static_cast<std::size_t>(2 * axis);
    const std::size_t s_hi = static_cast<std::size_t>(2 * axis + 1);
    if (spec_.periodic_axes[static_cast<std::size_t>(axis)]) {
      const auto& fa_ids = side_faces[s_lo];
      const auto& fb_ids = side_faces[s_hi];
      for (std::size_t q = 0; q < fa_ids.size(); ++q) {
        const long long fa = fa_ids[q];
        const long long fb = fb_ids[q];
        const FaceGeom& A = m.faces[static_cast<std::size_t>(fa)];
        const FaceGeom& B = m.faces[static_cast<std::size_t>(fb)];
        PeriodicPair pp;
        pp.face_a = fa;
        pp.face_b = fb;
        pp.cell_a = A.owner;
        pp.cell_b = B.owner;
        pp.separation[0] = B.centroid[0] - A.centroid[0];
        pp.separation[1] = B.centroid[1] - A.centroid[1];
        pp.separation[2] = B.centroid[2] - A.centroid[2];
        m.periodic_pairs.push_back(pp);
      }
    } else {
      for (std::size_t s : {s_lo, s_hi}) {
        const std::string& pname = spec_.patch_names[s];
        auto it = patch_map.find(pname);
        if (it == patch_map.end()) {
          patch_map[pname] = m.patches.size();
          m.patches.push_back(BoundaryPatch{pname, side_faces[s]});
        } else {
          auto& dst = m.patches[it->second].face_ids;
          dst.insert(dst.end(), side_faces[s].begin(), side_faces[s].end());
        }
      }
    }
  }

  m.validate();
  return m;
}

}  // namespace rans
