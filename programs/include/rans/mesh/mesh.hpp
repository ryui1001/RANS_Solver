#pragma once
// ============================================================================
// ① 役割 (Role):
//    ソルバー内部の統一メッシュ表現 rans::Mesh および幾何・境界パッチ検証部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::FaceGeom (owner, neighbour, ΔS, n, |ΔS|, centroid, d_owner, d_neighbour)
//    - struct rans::BoundaryPatch, struct rans::PeriodicPair
//    - struct rans::Mesh（bool structured: ビルダが明示設定する種別フラグ。既定 true）、
//      class rans::MeshBuilder
//    - Mesh::validate(): 体積正値性・閉合条件 ||Σ±ΔS_f|| <= 1e-12 Σ|ΔS_f|・境界完全被覆
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §2, §6.1, §7.1
//    - docs/refactoring_implementation_plan.md Task 1, Review Focus #2
// ============================================================================
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#include "rans/mesh/mesh_topology.hpp"

namespace rans {

struct FaceGeom {
  long long owner = -1;
  long long neighbour = -1;  // >= 0 for interior, -1 for boundary
  double area_vec[3]{};      // ΔS = (Sx, Sy, Sz), owner-outward
  double normal[3]{};        // unit normal n
  double area = 0.0;         // |ΔS|
  double centroid[3]{};
  double d_owner = 0.0;      // normal projection distance (x_f - x_owner).n
  double d_neighbour = 0.0;  // normal projection distance (x_neighbour - x_f).n
  double face_radius = 0.0;
};

struct BoundaryPatch {
  std::string name;
  std::vector<long long> face_ids;
};

struct PeriodicPair {
  long long face_a = -1;
  long long face_b = -1;
  long long cell_a = -1;
  long long cell_b = -1;
  double separation[3]{};
  // Rotational periodicity transform (a -> b): identity for translational periodicity.
  double rot_a_to_b[9]{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  bool is_rotational = false;

  void rotate_a_to_b(const double in[3], double out[3]) const {
    if (!is_rotational) {
      out[0] = in[0]; out[1] = in[1]; out[2] = in[2];
      return;
    }
    out[0] = rot_a_to_b[0] * in[0] + rot_a_to_b[1] * in[1] + rot_a_to_b[2] * in[2];
    out[1] = rot_a_to_b[3] * in[0] + rot_a_to_b[4] * in[1] + rot_a_to_b[5] * in[2];
    out[2] = rot_a_to_b[6] * in[0] + rot_a_to_b[7] * in[1] + rot_a_to_b[8] * in[2];
  }

  void rotate_b_to_a(const double in[3], double out[3]) const {
    if (!is_rotational) {
      out[0] = in[0]; out[1] = in[1]; out[2] = in[2];
      return;
    }
    // R^T * in for orthogonal rotation matrix
    out[0] = rot_a_to_b[0] * in[0] + rot_a_to_b[3] * in[1] + rot_a_to_b[6] * in[2];
    out[1] = rot_a_to_b[1] * in[0] + rot_a_to_b[4] * in[1] + rot_a_to_b[7] * in[2];
    out[2] = rot_a_to_b[2] * in[0] + rot_a_to_b[5] * in[1] + rot_a_to_b[8] * in[2];
  }
};

struct Mesh {
  long long n_cells = 0;
  long long n_interior_faces = 0;
  long long n_boundary_faces = 0;
  std::vector<double> cell_volume;
  std::vector<double> cell_inv_volume;
  std::vector<double> cell_centroid;  // 3 * n_cells
  std::vector<double> cell_h;
  std::vector<FaceGeom> faces;        // [0..n_interior_faces-1] interior, rest boundary
  std::vector<BoundaryPatch> patches;
  std::vector<PeriodicPair> periodic_pairs;

  const BoundaryPatch* find_patch(std::string_view name) const;
  void validate() const;

  // Shared flat CSR topology (built lazily once and cached on the mesh).
  const MeshTopology& topology() const;
  void invalidate_topology() const { topology_cache_.reset(); }

 private:
  mutable std::shared_ptr<const MeshTopology> topology_cache_;
};

class MeshBuilder {
 public:
  virtual ~MeshBuilder() = default;
  virtual Mesh build() const = 0;
};

}  // namespace rans
