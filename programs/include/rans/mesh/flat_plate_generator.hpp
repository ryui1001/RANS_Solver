#pragma once
// ============================================================================
// ① 役割 (Role):
//    NASA GRC 平板境界層ベンチマーク用ストレッチ格子から rans::Mesh を生成する部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::FlatPlateSpec (nx, ny, nz, L, U, nu, x_cluster, x_min, eta)
//    - class rans::FlatPlateGenerator : MeshBuilder
//    - blasius_eta_nodes(int ny): η ∈ [0,4] 均一, η ∈ (4,50] 幾何級数分布
//    - y_j = η_j * sqrt(2 ν L / U), x < 0 ("symmetry"), x >= 0 ("plate")
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.1, §7.1
//    - docs/refactoring_implementation_plan.md Task 1
// ============================================================================
#include <vector>

#include "rans/mesh/mesh.hpp"

namespace rans {

struct FlatPlateSpec {
  int nx = 64;
  int ny = 48;
  int nz = 1;
  double L = 0.3048;
  double U = 39.5326;
  double nu = 6.042817e-5;
  double x_cluster = 0.0;
  double x_min = -0.0762;
  std::vector<double> eta;
};

std::vector<double> blasius_eta_nodes(int ny);

class FlatPlateGenerator : public MeshBuilder {
 public:
  explicit FlatPlateGenerator(FlatPlateSpec spec = {});
  Mesh build() const override;

 private:
  FlatPlateSpec spec_;
};

}  // namespace rans
