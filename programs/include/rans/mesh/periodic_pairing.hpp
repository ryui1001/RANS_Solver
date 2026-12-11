#pragma once
// ============================================================================
// ① 役割 (Role):
//    任意の非構造/マルチブロック rans::Mesh の 2 つの境界パッチを並進または回転
//    周期境界として 1 対 1 に対応付け、mesh.periodic_pairs を構築・検証する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::PeriodicPairingStats
//    - rans::attach_periodic_translation(Mesh&, patch_a, patch_b, translation_a_to_b, rel_tol)
//    - rans::attach_periodic_rotation(Mesh&, patch_a, patch_b, origin, axis_unit, angle_rad, rel_tol)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/roadmap.md §S7
//    - docs/architecture_design.md §6.1
// ============================================================================
#include <array>
#include <cstddef>
#include <string_view>

#include "rans/mesh/mesh.hpp"

namespace rans {

struct PeriodicPairingStats {
  std::size_t n_pairs = 0;
  double max_centroid_err = 0.0;
  double max_rel_area_err = 0.0;
  double min_normal_dot = 1.0;  // ideal = -1.0 (opposite outward normals)
};

PeriodicPairingStats attach_periodic_translation(
    Mesh& mesh, std::string_view patch_a, std::string_view patch_b,
    const std::array<double, 3>& translation_a_to_b, double rel_tol = 1.0e-4);

PeriodicPairingStats attach_periodic_rotation(
    Mesh& mesh, std::string_view patch_a, std::string_view patch_b,
    const std::array<double, 3>& axis_origin, const std::array<double, 3>& axis_unit,
    double angle_rad, double rel_tol = 1.0e-4);

}  // namespace rans
