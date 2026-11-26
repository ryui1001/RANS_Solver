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
#include <string>
#include <string_view>
#include <vector>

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
  // 面の実寸(面内最遠頂点距離): max |vertex - centroid|。壁距離が接平面外挿を面の
  // 横範囲に限定するときの半径に使う(0 = 実寸情報なし扱い = 面中心距離まで保守的)。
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
  // メッシュ種別。ビルダが真実を持って設定する（ヒューリスティック検出はしない。
  // docs/superpowers/specs/2026-11-26-unstructured-mesh-support-design.md §6.1 案 A）。
  // true = 構造格子（等間隔・行優先 id 前提の部品が使える）、false = 非構造。
  // Box/FlatPlate 経由は既定 true のまま、UnstructuredMeshBuilder::build() が false を立てる。
  bool structured = true;

  const BoundaryPatch* find_patch(std::string_view name) const;
  void validate() const;
};

class MeshBuilder {
 public:
  virtual ~MeshBuilder() = default;
  virtual Mesh build() const = 0;
};

}  // namespace rans
