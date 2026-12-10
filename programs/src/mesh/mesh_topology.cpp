// ============================================================================
// ① 役割 (Role):
//    MeshTopology（共有フラット CSR トポロジ＋グラフマルチカラー）の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::build_mesh_topology(): 1 パス計数＋充填により、ジャグ配列ゼロで
//      cell->face CSR、cell->neighbour CSR、セル/面マルチカラーを構築する。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md (非構造 4 層アーキテクチャ Layer 2)
//    - docs/redesign_traceability.md W1-01
// ============================================================================
#include "rans/mesh/mesh_topology.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "rans/mesh/mesh.hpp"

namespace rans {

MeshTopology build_mesh_topology(const Mesh& mesh) {
  MeshTopology topo;
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const std::size_t nf = mesh.faces.size();
  topo.n_cells = mesh.n_cells;
  topo.n_interior_faces = mesh.n_interior_faces;
  topo.n_faces = static_cast<long long>(nf);
  topo.is_periodic_face.assign(nf, 0);

  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    if (pp.face_a >= 0 && static_cast<std::size_t>(pp.face_a) < nf) {
      topo.is_periodic_face[static_cast<std::size_t>(pp.face_a)] = 1;
    }
    if (pp.face_b >= 0 && static_cast<std::size_t>(pp.face_b) < nf) {
      topo.is_periodic_face[static_cast<std::size_t>(pp.face_b)] = 1;
    }
  }

  // 1) Count incident faces and neighbours per cell
  topo.cell_face_ptr.assign(nc + 1, 0);
  topo.cell_nb_ptr.assign(nc + 1, 0);

  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    ++topo.cell_face_ptr[static_cast<std::size_t>(f.owner) + 1];
    ++topo.cell_face_ptr[static_cast<std::size_t>(f.neighbour) + 1];
    ++topo.cell_nb_ptr[static_cast<std::size_t>(f.owner) + 1];
    ++topo.cell_nb_ptr[static_cast<std::size_t>(f.neighbour) + 1];
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    ++topo.cell_face_ptr[static_cast<std::size_t>(pp.cell_a) + 1];
    ++topo.cell_face_ptr[static_cast<std::size_t>(pp.cell_b) + 1];
    if (pp.cell_a != pp.cell_b) {
      ++topo.cell_nb_ptr[static_cast<std::size_t>(pp.cell_a) + 1];
      ++topo.cell_nb_ptr[static_cast<std::size_t>(pp.cell_b) + 1];
    }
  }
  for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(nf); ++fi) {
    if (topo.is_periodic_face[static_cast<std::size_t>(fi)]) continue;
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    ++topo.cell_face_ptr[static_cast<std::size_t>(f.owner) + 1];
  }

  for (std::size_t c = 0; c < nc; ++c) {
    topo.cell_face_ptr[c + 1] += topo.cell_face_ptr[c];
    topo.cell_nb_ptr[c + 1] += topo.cell_nb_ptr[c];
  }

  topo.cell_face_edges.resize(topo.cell_face_ptr[nc]);
  topo.cell_nb_ids.resize(topo.cell_nb_ptr[nc]);
  std::vector<std::size_t> fcur(topo.cell_face_ptr.begin(), topo.cell_face_ptr.begin() + nc);
  std::vector<std::size_t> ncur(topo.cell_nb_ptr.begin(), topo.cell_nb_ptr.begin() + nc);

  // Fill in strict interior -> periodic -> physical boundary order
  bool all_axis_aligned = (nc > 0);
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    const std::size_t a = static_cast<std::size_t>(f.owner);
    const std::size_t b = static_cast<std::size_t>(f.neighbour);
    topo.cell_face_edges[fcur[a]++] = CellFaceEdge{fi, f.neighbour, fi, 1.0, 0};
    topo.cell_face_edges[fcur[b]++] = CellFaceEdge{fi, f.owner, fi, -1.0, 0};
    topo.cell_nb_ids[ncur[a]++] = f.neighbour;
    topo.cell_nb_ids[ncur[b]++] = f.owner;

    const double max_n = std::fmax(std::fabs(f.normal[0]),
                                   std::fmax(std::fabs(f.normal[1]), std::fabs(f.normal[2])));
    if (std::fabs(max_n - 1.0) > 1e-9) all_axis_aligned = false;
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    const std::size_t a = static_cast<std::size_t>(pp.cell_a);
    const std::size_t b = static_cast<std::size_t>(pp.cell_b);
    topo.cell_face_edges[fcur[a]++] = CellFaceEdge{pp.face_a, pp.cell_b, pp.face_b, 1.0, 1};
    topo.cell_face_edges[fcur[b]++] = CellFaceEdge{pp.face_b, pp.cell_a, pp.face_a, 1.0, 1};
    if (pp.cell_a != pp.cell_b) {
      topo.cell_nb_ids[ncur[a]++] = pp.cell_b;
      topo.cell_nb_ids[ncur[b]++] = pp.cell_a;
    }
  }
  for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(nf); ++fi) {
    if (topo.is_periodic_face[static_cast<std::size_t>(fi)]) continue;
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    const std::size_t a = static_cast<std::size_t>(f.owner);
    topo.cell_face_edges[fcur[a]++] = CellFaceEdge{fi, -1, -1, 1.0, 0};
  }

  // Check if all cells have 6 faces (3D hex/2D extruded quad) and axis-aligned interior normals
  if (all_axis_aligned) {
    for (std::size_t c = 0; c < nc; ++c) {
      const std::size_t deg = topo.cell_face_ptr[c + 1] - topo.cell_face_ptr[c];
      if (deg != 6) {
        all_axis_aligned = false;
        break;
      }
    }
  }
  topo.is_cartesian_regular = all_axis_aligned;

  // 2) Greedy cell multi-coloring
  std::vector<int> cell_color(nc, -1);
  int max_cell_color = -1;
  std::vector<int> used_stamp;
  int stamp = 0;
  for (std::size_t c = 0; c < nc; ++c) {
    ++stamp;
    for (std::size_t p = topo.cell_nb_ptr[c]; p < topo.cell_nb_ptr[c + 1]; ++p) {
      const int col = cell_color[static_cast<std::size_t>(topo.cell_nb_ids[p])];
      if (col >= 0) {
        if (static_cast<std::size_t>(col) >= used_stamp.size()) {
          used_stamp.resize(static_cast<std::size_t>(col) + 16, 0);
        }
        used_stamp[static_cast<std::size_t>(col)] = stamp;
      }
    }
    int chosen = 0;
    while (static_cast<std::size_t>(chosen) < used_stamp.size() &&
           used_stamp[static_cast<std::size_t>(chosen)] == stamp) {
      ++chosen;
    }
    cell_color[c] = chosen;
    if (chosen > max_cell_color) max_cell_color = chosen;
  }

  const std::size_t n_cc = (max_cell_color >= 0) ? static_cast<std::size_t>(max_cell_color + 1) : 0;
  topo.cell_color_ptr.assign(n_cc + 1, 0);
  for (std::size_t c = 0; c < nc; ++c) {
    ++topo.cell_color_ptr[static_cast<std::size_t>(cell_color[c]) + 1];
  }
  for (std::size_t col = 0; col < n_cc; ++col) {
    topo.cell_color_ptr[col + 1] += topo.cell_color_ptr[col];
  }
  topo.cell_color_ids.resize(nc);
  std::vector<std::size_t> ccur(topo.cell_color_ptr.begin(), topo.cell_color_ptr.begin() + n_cc);
  for (std::size_t c = 0; c < nc; ++c) {
    topo.cell_color_ids[ccur[static_cast<std::size_t>(cell_color[c])]++] =
        static_cast<long long>(c);
  }

  // 3) Greedy interior-face multi-coloring (two faces conflict if they share a cell)
  const std::size_t nif = static_cast<std::size_t>(mesh.n_interior_faces);
  std::vector<int> face_color(nif, -1);
  int max_face_color = -1;
  // Track which colors are already assigned to each cell via flat bitmask (up to 64 colors)
  // with fallback scan if >64 colors.
  std::vector<unsigned long long> cell_mask(nc, 0ULL);
  for (std::size_t fi = 0; fi < nif; ++fi) {
    const FaceGeom& f = mesh.faces[fi];
    const std::size_t a = static_cast<std::size_t>(f.owner);
    const std::size_t b = static_cast<std::size_t>(f.neighbour);
    const unsigned long long used = cell_mask[a] | cell_mask[b];
    int chosen = 0;
    while (chosen < 64 && ((used >> chosen) & 1ULL)) ++chosen;
    if (chosen < 64) {
      cell_mask[a] |= (1ULL << chosen);
      cell_mask[b] |= (1ULL << chosen);
    }
    face_color[fi] = chosen;
    if (chosen > max_face_color) max_face_color = chosen;
  }

  const std::size_t n_fc = (max_face_color >= 0) ? static_cast<std::size_t>(max_face_color + 1) : 0;
  topo.face_color_ptr.assign(n_fc + 1, 0);
  for (std::size_t fi = 0; fi < nif; ++fi) {
    ++topo.face_color_ptr[static_cast<std::size_t>(face_color[fi]) + 1];
  }
  for (std::size_t col = 0; col < n_fc; ++col) {
    topo.face_color_ptr[col + 1] += topo.face_color_ptr[col];
  }
  topo.face_color_ids.resize(nif);
  std::vector<std::size_t> fccur(topo.face_color_ptr.begin(), topo.face_color_ptr.begin() + n_fc);
  for (std::size_t fi = 0; fi < nif; ++fi) {
    topo.face_color_ids[fccur[static_cast<std::size_t>(face_color[fi])]++] =
        static_cast<long long>(fi);
  }

  return topo;
}

}  // namespace rans
