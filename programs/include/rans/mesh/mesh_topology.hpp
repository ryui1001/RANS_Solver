#pragma once
// ============================================================================
// ① 役割 (Role):
//    非構造・構造を問わない単一の平坦 CSR メッシュトポロジ（共有キャッシュ）。
//    セル→面・セル→隣接セル・グラフマルチカラーを 1 回だけ構築し、
//    Reconstructor / Limiter / WallBc / LineSgs / ViscousTerm が共通参照する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::CellFaceEdge (face, other, sign, is_periodic)
//    - struct rans::MeshTopology (cell_face_ptr/edges, cell_nb_ptr/ids, face_color_ptr/ids, cell_color_ptr/ids)
//    - rans::build_mesh_topology(const Mesh&)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md (非構造 4 層アーキテクチャ Layer 2)
//    - docs/redesign_traceability.md W1-01
// ============================================================================
#include <cstddef>
#include <vector>

namespace rans {

struct Mesh;

struct CellFaceEdge {
  long long face = -1;
  long long other = -1;       // neighbour cell (>= 0 for interior/periodic, -1 for physical boundary)
  long long other_face = -1;  // == face for interior, partner face for periodic, -1 for physical boundary
  double sign = 1.0;          // +1 if cell is owner, -1 if cell is neighbour
  unsigned char is_periodic = 0;
};

struct MeshTopology {
  long long n_cells = 0;
  long long n_interior_faces = 0;
  long long n_faces = 0;

  // Flat CSR: cell -> all incident faces (interior -> periodic -> physical boundary order)
  std::vector<std::size_t> cell_face_ptr;
  std::vector<CellFaceEdge> cell_face_edges;

  // Flat CSR: cell -> interior+periodic adjacent cells (no self-loops, deterministic order)
  std::vector<std::size_t> cell_nb_ptr;
  std::vector<long long> cell_nb_ids;

  // Greedy multi-coloring of cells (no two adjacent cells share a color)
  std::vector<std::size_t> cell_color_ptr;
  std::vector<long long> cell_color_ids;

  // Greedy multi-coloring of interior faces (no two faces sharing a cell share a color)
  std::vector<std::size_t> face_color_ptr;
  std::vector<long long> face_color_ids;

  // Per-face periodic flag (size == n_faces)
  std::vector<unsigned char> is_periodic_face;

  // True if mesh is geometrically Cartesian-structured (all interior faces axis-aligned, uniform)
  bool is_cartesian_regular = false;

  std::size_t n_cell_colors() const {
    return cell_color_ptr.empty() ? 0 : cell_color_ptr.size() - 1;
  }
  std::size_t n_face_colors() const {
    return face_color_ptr.empty() ? 0 : face_color_ptr.size() - 1;
  }
};

MeshTopology build_mesh_topology(const Mesh& mesh);

}  // namespace rans
