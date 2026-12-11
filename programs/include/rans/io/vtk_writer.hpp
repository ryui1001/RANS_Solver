#pragma once
// ============================================================================
// ① 役割 (Role):
//    3D 流れ場（体積セル場・点群場）を VTK XML UnstructuredGrid (.vtu) 形式で
//    書き出す出力モジュール。CGNS 原格子の Hex/Tet 接続を保持した可視化出力に対応する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::VtuFieldInputs
//    - write_cgns_vtu(cgns_path, out_vtu_path, in)
//    - write_centroid_vtu(out_vtu_path, in)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1
// ============================================================================
#include <span>
#include <string>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans {

struct VtuFieldInputs {
  const Mesh* mesh = nullptr;
  const IdealGas* gas = nullptr;
  const StateField* states = nullptr;
  const TurbField* turb = nullptr;            // optional
  const WallDistanceField* wall = nullptr;    // optional
  std::span<const double> mu_mol;             // optional
  std::span<const double> mu_t;               // optional
  double p_inf = 101325.0;
  double q_inf = 1.0;
};

// CGNS ファイルの節点座標と HEXA_8 / TETRA_4 セル接続を用いて 3D VTU (.vtu) を書き出す。
void write_cgns_vtu(const std::string& cgns_path, const std::string& out_vtu_path,
                    const VtuFieldInputs& in);

// 任意の rans::Mesh のセル中心点群 (VTK_VERTEX) として 3D VTU (.vtu) を書き出す。
void write_centroid_vtu(const std::string& out_vtu_path, const VtuFieldInputs& in);

}  // namespace rans
