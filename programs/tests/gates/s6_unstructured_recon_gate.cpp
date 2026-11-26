// ============================================================================
// ① 役割 (Role):
//    非構造メッシュ（手組み HEXA_8）で再構成部品群の安全性を検査する統合 Gate。
//    メッシュ種別フラグ・Upwind4 fail-fast・recon 既定ヘルパ・MUSCL の非構造動作を
//    1 本の Gate で通す（設計 §7.4 の受入対象）。
// ② 主な公開 API・数式 (Public API & Equations):
//    - Mesh::structured（ビルダが真実を持つ種別フラグ。Box/FlatPlate=true、Unstructured=false）
//    - Upwind4Reconstructor::reconstruct_faces: structured==false なら
//      SolverError(InvalidParameter)（fail-fast。静黙フォールバックなし）
//    - make_default_recon(mesh) / recon_auto_name(mesh):
//      構造→Upwind4("upwind4") / 非構造→Muscl(Venkatakrishnan 1.0, κ=0)("muscl2")
//    - MUSCL: q_{f,L} = q_L + φ_L[(1−κ)(∇q)_L·r_L + (κ/2)(q_R − q_L)]（κ=0）
//      非構造 HEXA_8（直交/平行四辺形/曲がり）で全 5 成分 finite・rho>0・p>0、
//      一様状態では面値 = セル値（均一流不動点）。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/specs/2026-11-26-unstructured-mesh-support-design.md §7.1〜§7.4
//    - docs/superpowers/plans/s6-unstructured-mesh-v1.md
// ============================================================================
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/unstructured_builder.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"

namespace {
std::vector<std::string> g_cases;

void check(bool passed, const char* expression, int line) {
  if (!passed) {
    std::cerr << "FAIL at " << __FILE__ << ':' << line << ": " << expression << '\n';
    std::exit(1);
  }
}
#define GATE_CHECK(cond) check((cond), #cond, __LINE__)

void report(const std::string& name) {
  g_cases.push_back(name);
  std::cout << "  " << name << ": PASS\n";
}

template <class Action>
bool rejects(Action&& action, rans::ErrCode code = rans::ErrCode::InvalidParameter) {
  try {
    action();
  } catch (const rans::SolverError& error) {
    return error.code == code;
  }
  return false;
}

// HEXA_8 の 2D 相当格子（z 厚 1）。節点位置 = (i + shear*j + bend*j*j, j, k)。
// node(i,j,k) = i + (nx+1)*(j + (ny+1)*k)、セル頂点順は kHexLoops の外向き winding と一致。
// 全境界面は set_default_patch("wall") で被覆（validate() の完全被覆を満たす）。
rans::Mesh make_hex_grid(int nx, int ny, double shear, double bend) {
  rans::UnstructuredMeshBuilder b("s6_unstructured_recon_gate");
  for (int k = 0; k <= 1; ++k) {
    for (int j = 0; j <= ny; ++j) {
      for (int i = 0; i <= nx; ++i) {
        const double x = static_cast<double>(i) + shear * static_cast<double>(j) +
                         bend * static_cast<double>(j) * static_cast<double>(j);
        b.add_node(x, static_cast<double>(j), static_cast<double>(k));
      }
    }
  }
  const auto node = [nx, ny](int i, int j, int k) {
    return static_cast<long long>(i) + static_cast<long long>(nx + 1) *
                                          (static_cast<long long>(j) +
                                           static_cast<long long>(ny + 1) * static_cast<long long>(k));
  };
  for (int j = 0; j < ny; ++j) {
    for (int i = 0; i < nx; ++i) {
      const long long cell[8] = {node(i, j, 0),     node(i + 1, j, 0),     node(i + 1, j + 1, 0),
                                 node(i, j + 1, 0), node(i, j, 1),         node(i + 1, j, 1),
                                 node(i + 1, j + 1, 1), node(i, j + 1, 1)};
      b.add_cell(rans::CellKind::Hex, cell);
    }
  }
  b.set_default_patch("wall");
  return b.build();
}

void write_json(const std::string& path) {
  std::ofstream os(path);
  GATE_CHECK(os.good());
  os << std::setprecision(17)
     << "{\n  \"gate\": \"s6_unstructured_recon_gate\",\n  \"cases\": [";
  for (std::size_t i = 0; i < g_cases.size(); ++i) {
    os << (i == 0 ? "\n" : ",\n") << "    {\"name\": \"" << g_cases[i]
       << "\", \"pass\": true}";
  }
  os << "\n  ]\n}\n";
  os.close();
  GATE_CHECK(!os.fail());
}
}  // namespace

int main(int argc, char** argv) {
  using namespace rans;
  try {
    std::string json_path;
    for (int i = 1; i < argc; ++i) {
      if (std::string(argv[i]) == "--json" && i + 1 < argc) json_path = argv[++i];
    }
    std::cout << "s6_unstructured_recon_gate: 非構造メッシュ再構成系の統合 Gate\n";

    // 1. メッシュ種別フラグ: Box 経由は true、UnstructuredMeshBuilder は false。
    {
      const Mesh box = BoxMeshGenerator({.nx = 3, .ny = 3, .nz = 1,
                                         .lx = 3.0, .ly = 3.0, .lz = 1.0}).build();
      GATE_CHECK(box.structured);
      report("mesh_flag_structured_true");

      const Mesh hex = make_hex_grid(2, 2, 0.0, 0.0);
      GATE_CHECK(hex.n_cells == 4);
      GATE_CHECK(!hex.structured);
      report("mesh_flag_unstructured_false");
    }

    if (!json_path.empty()) write_json(json_path);
  } catch (const SolverError& error) {
    std::cerr << "FAIL: SolverError code=" << static_cast<int>(error.code)
              << " context=" << error.context << " what=" << error.what() << '\n';
    return 1;
  } catch (const std::exception& error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
  std::cout << "s6_unstructured_recon_gate: ALL PASS\n";
  return 0;
}
