// ============================================================================
// ① 役割 (Role):
//    S1 メッシュ I/O・統一メッシュ表現・コア状態量/物性モジュールの統合 Gate テスト。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - IdealGas / Conservative / Primitive 相互変換および非正・非有限状態の拒否検証
//    - BoxMeshGenerator / FlatPlateGenerator / CgnsMeshReader -> rans::Mesh::validate()
//    - ResidualWorkspace 構築・クリア・ノルム検証
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3, §6.1, §8
//    - docs/refactoring_implementation_plan.md Task 1
// ============================================================================
#include <cgnslib.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <string>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/cgns_reader.hpp"
#include "rans/mesh/flat_plate_generator.hpp"

#define GATE_CHECK(cond)                                                     \
  do {                                                                       \
    if (!(cond)) {                                                           \
      std::cerr << "FAIL at " << __FILE__ << ":" << __LINE__ << ": " #cond   \
                << "\n";                                                     \
      std::exit(1);                                                          \
    }                                                                        \
  } while (0)

int main() {
  using namespace rans;

  // 1. IdealGas & State round-trip + invalid state rejection
  IdealGas gas(1.4, 287.05, 0.72);
  Primitive p0{1.2, 50.0, -10.0, 5.0, 101325.0, 101325.0 / (1.2 * 287.05), 0.0};
  Conservative u0 = gas.to_conservative(p0);
  Primitive p1 = gas.to_primitive(u0);
  GATE_CHECK(std::fabs(p1.p - p0.p) / p0.p < 1e-14);
  GATE_CHECK(std::fabs(p1.T - p0.T) / p0.T < 1e-14);

  bool caught_nonpos = false;
  try {
    (void)gas.to_primitive({-1.0, 0.0, 0.0, 0.0, 100.0});
  } catch (const SolverError& e) {
    caught_nonpos = (e.code == ErrCode::NonPositiveState);
  }
  GATE_CHECK(caught_nonpos);

  bool caught_nan = false;
  try {
    (void)gas.to_primitive({1.0, 0.0, 0.0, 0.0, std::nan("")});
  } catch (const SolverError& e) {
    caught_nan = (e.code == ErrCode::NonFiniteState);
  }
  GATE_CHECK(caught_nan);

  // 2. BoxMeshGenerator -> Mesh validation, interior/boundary split, periodic pairing
  BoxSpec bspec;
  bspec.nx = 8;
  bspec.ny = 6;
  bspec.nz = 2;
  bspec.lx = 2.0;
  bspec.ly = 1.5;
  bspec.lz = 0.5;
  bspec.periodic_axes = {true, false, true};
  Mesh box = BoxMeshGenerator(bspec).build();
  box.validate();
  GATE_CHECK(box.n_cells == 8 * 6 * 2);
  GATE_CHECK(box.find_patch("ymin") != nullptr && box.find_patch("ymax") != nullptr);
  GATE_CHECK(box.find_patch("xmin") == nullptr);
  GATE_CHECK(box.periodic_pairs.size() == static_cast<std::size_t>(6 * 2 + 8 * 6));

  // Unassigned boundary face rejection check
  Mesh bad_box = box;
  bad_box.patches.pop_back();
  bool caught_uncovered = false;
  try {
    bad_box.validate();
  } catch (const SolverError& e) {
    caught_uncovered = (e.code == ErrCode::InvalidBc || e.code == ErrCode::InvalidMesh);
  }
  GATE_CHECK(caught_uncovered);

  // 3. FlatPlateGenerator -> patches ("inflow", "outflow", "farfield", "symmetry", "plate")
  Mesh plate = FlatPlateGenerator({.nx = 64, .ny = 48, .nz = 1}).build();
  plate.validate();
  GATE_CHECK(plate.find_patch("inflow") != nullptr && !plate.find_patch("inflow")->face_ids.empty());
  GATE_CHECK(plate.find_patch("outflow") != nullptr && !plate.find_patch("outflow")->face_ids.empty());
  GATE_CHECK(plate.find_patch("farfield") != nullptr && !plate.find_patch("farfield")->face_ids.empty());
  GATE_CHECK(plate.find_patch("plate") != nullptr && !plate.find_patch("plate")->face_ids.empty());
  GATE_CHECK(plate.find_patch("symmetry") != nullptr && !plate.find_patch("symmetry")->face_ids.empty());

  // 4. CgnsMeshReader roundtrip on a temporary CGNS hex cell + missing file rejection
  const std::filesystem::path temp_dir = std::filesystem::temp_directory_path();
  const std::string cg_path = (temp_dir / "s1_mesh_gate_cube.cgns").string();
  {
    int fn = -1, B = 0, Z = 0, C = 0, S = 0;
    GATE_CHECK(cg_set_file_type(CG_FILE_ADF) == CG_OK);
    GATE_CHECK(cg_open(cg_path.c_str(), CG_MODE_WRITE, &fn) == CG_OK);
    GATE_CHECK(cg_base_write(fn, "Base", 3, 3, &B) == CG_OK);
    cgsize_t zsize[9] = {8, 1, 0};
    GATE_CHECK(cg_zone_write(fn, B, "Zone", zsize, Unstructured, &Z) == CG_OK);
    double x[8] = {0, 1, 1, 0, 0, 1, 1, 0};
    double y[8] = {0, 0, 1, 1, 0, 0, 1, 1};
    double z[8] = {0, 0, 0, 0, 1, 1, 1, 1};
    GATE_CHECK(cg_coord_write(fn, B, Z, RealDouble, "CoordinateX", x, &C) == CG_OK);
    GATE_CHECK(cg_coord_write(fn, B, Z, RealDouble, "CoordinateY", y, &C) == CG_OK);
    GATE_CHECK(cg_coord_write(fn, B, Z, RealDouble, "CoordinateZ", z, &C) == CG_OK);
    cgsize_t conn[8] = {1, 2, 3, 4, 5, 6, 7, 8};
    GATE_CHECK(cg_section_write(fn, B, Z, "Hex", HEXA_8, 1, 1, 0, conn, &S) == CG_OK);
    GATE_CHECK(cg_close(fn) == CG_OK);
  }
  Mesh cg_cube = CgnsMeshReader(cg_path).build();
  std::remove(cg_path.c_str());
  GATE_CHECK(cg_cube.n_cells == 1);
  GATE_CHECK(cg_cube.n_boundary_faces == 6);
  GATE_CHECK(std::fabs(cg_cube.cell_volume[0] - 1.0) < 1e-14);

  bool caught_missing_cgns = false;
  try {
    (void)CgnsMeshReader((temp_dir / "does_not_exist_rans_gate.cgns").string()).build();
  } catch (const SolverError& e) {
    caught_missing_cgns = (e.code == ErrCode::InvalidMesh);
  }
  GATE_CHECK(caught_missing_cgns);

  // 5. ResidualWorkspace sizing & norm check
  ResidualWorkspace ws;
  ws.resize(box.n_cells, static_cast<long long>(box.faces.size()));
  ws.clear();
  GATE_CHECK(ws.l2_norm(box) == 0.0);

  std::cout << "s1_mesh_gate: ALL PASS\n";
  return 0;
}
