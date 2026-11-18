#pragma once
// ============================================================================
// ① 役割 (Role):
//    空間残差・面スペクトル半径・陰解法対角寄与・境界流束を保持する作業領域。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::ResidualWorkspace
//    - l2_norm(): ||R||_2 = sqrt( sum_c ΔV_c ||R_c / ΔV_c||_2^2 )
//    - linf_norm(): max_c ||R_c / ΔV_c||_inf
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - docs/refactoring_implementation_plan.md Task 1
// ============================================================================
#include <vector>

#include "rans/core/state.hpp"

namespace rans {

struct Mesh;

struct ResidualWorkspace {
  std::vector<Flux5> residual;
  std::vector<double> face_spec_rad;
  std::vector<double> cell_diag_add;
  std::vector<double> cell_dt;
  // 呼出間のみに保持するセル単位の作業領域（時間項の max/sum 集約など）。
  // clear() では消さない: 使う部品が使用直前に自分で埋める契約。
  std::vector<double> cell_scratch_a;
  std::vector<double> cell_scratch_b;
  Flux5 boundary_flux{};
  double wall_heat_flux = 0.0;
  double wall_work_flux = 0.0;

  void resize(long long n_cells, long long n_faces);
  void clear();
  double l2_norm(const Mesh& mesh) const;
  double linf_norm(const Mesh& mesh) const;
};

}  // namespace rans
