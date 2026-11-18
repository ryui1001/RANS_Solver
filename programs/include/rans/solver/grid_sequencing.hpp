#pragma once
// ============================================================================
// ① 役割 (Role):
//    粗密構造格子間における保存状態量の双線形補間（Grid Sequencing）部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - extract_structured_cell_centers(): 構造格子 (c = i + nx * j) のセル中心座標抽出
//    - bilinear_sample(): セル中心スカラー場の双線形補間
//    - interpolate_structured_states(): 粗格子定常解から密格子への原始変数双線形補間と正値性検査
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §7.1
// ============================================================================
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/mesh/mesh.hpp"

namespace rans {

void extract_structured_cell_centers(const Mesh& mesh, int nx, int ny,
                                     std::vector<double>& xc,
                                     std::vector<double>& yc);

double bilinear_sample(const std::vector<double>& field, int nx, int ny,
                       const std::vector<double>& xc,
                       const std::vector<double>& yc, double x, double y);

StateField interpolate_structured_states(
    const Mesh& coarse_mesh, int coarse_nx, int coarse_ny,
    const StateField& coarse_states, const Mesh& fine_mesh, int fine_nx,
    int fine_ny, const IdealGas& gas);

}  // namespace rans
