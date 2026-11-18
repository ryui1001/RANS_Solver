#pragma once
// ============================================================================
// ① 役割 (Role):
//    直交構造格子（均一または任意格子点分布）から rans::Mesh を生成する部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::BoxSpec (nx, ny, nz, lx, ly, lz, patch_names, periodic_axes, 任意座標配列)
//    - class rans::BoxMeshGenerator : MeshBuilder
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.1, §7.1
//    - docs/refactoring_implementation_plan.md Task 1
// ============================================================================
#include <array>
#include <string>
#include <vector>

#include "rans/mesh/mesh.hpp"

namespace rans {

struct BoxSpec {
  int nx = 1;
  int ny = 1;
  int nz = 1;
  double lx = 1.0;
  double ly = 1.0;
  double lz = 1.0;
  std::array<std::string, 6> patch_names{"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"};
  std::array<bool, 3> periodic_axes{false, false, false};
  std::vector<double> x_nodes;
  std::vector<double> y_nodes;
  std::vector<double> z_nodes;
};

class BoxMeshGenerator : public MeshBuilder {
 public:
  explicit BoxMeshGenerator(BoxSpec spec);
  Mesh build() const override;

 private:
  BoxSpec spec_;
};

}  // namespace rans
