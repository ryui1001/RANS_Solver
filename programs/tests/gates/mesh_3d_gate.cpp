// ============================================================================
// ① 役割 (Role):
//    3D メッシュ・CGNS (Hex/Tet)・3D 壁距離・3D LineTopology・3D 空力力積分・
//    3D VTU 出力の基盤統合 Gate テスト。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - BoxMeshGenerator (3D), CgnsMeshReader (3D Hex/Tet), WallDistance (3D),
//      LineTopology (3D), evaluate_wall_forces (3D, lift_axis=2), write_cgns_vtu / write_centroid_vtu
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §6.1, §7.1
// ============================================================================
#include <cgnslib.h>

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "rans/app/rmesh_rans_io.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/io/vtk_writer.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/cgns_reader.hpp"
#include "rans/mesh/line_topology.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/turb/turb_field.hpp"

#define GATE_CHECK(cond)                                                     \
  do {                                                                       \
    if (!(cond)) {                                                           \
      std::cerr << "FAIL at " << __FILE__ << ":" << __LINE__ << ": " #cond   \
                << "\n";                                                     \
      std::exit(1);                                                          \
    }                                                                        \
  } while (0)

namespace {

using namespace rans;

void verify_line_topology_3d(const Mesh& mesh) {
  const LineTopology lt = LineTopology::build(mesh);
  GATE_CHECK(lt.n_lines > 0);
  GATE_CHECK(lt.n_colors > 0);
  GATE_CHECK(static_cast<long long>(lt.line_cells.size()) == mesh.n_cells);
  std::vector<int> seen(static_cast<std::size_t>(mesh.n_cells), 0);
  for (int l = 0; l < lt.n_lines; ++l) {
    for (int p = lt.line_ptr[static_cast<std::size_t>(l)];
         p < lt.line_ptr[static_cast<std::size_t>(l + 1)]; ++p) {
      const long long c = lt.line_cells[static_cast<std::size_t>(p)];
      GATE_CHECK(c >= 0 && c < mesh.n_cells);
      ++seen[static_cast<std::size_t>(c)];
    }
  }
  for (int v : seen) GATE_CHECK(v == 1);

  // Check color independence: no two lines of the same color share an interior face
  std::vector<int> line_color(static_cast<std::size_t>(lt.n_lines), -1);
  for (int col = 0; col < lt.n_colors; ++col) {
    for (int p = lt.color_ptr[static_cast<std::size_t>(col)];
         p < lt.color_ptr[static_cast<std::size_t>(col + 1)]; ++p) {
      line_color[static_cast<std::size_t>(lt.color_lines[static_cast<std::size_t>(p)])] = col;
    }
  }
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    const int la = lt.cell_to_line[static_cast<std::size_t>(f.owner)];
    const int lb = lt.cell_to_line[static_cast<std::size_t>(f.neighbour)];
    if (la != lb) {
      GATE_CHECK(line_color[static_cast<std::size_t>(la)] !=
                 line_color[static_cast<std::size_t>(lb)]);
    }
  }
}

std::string find_bump3d_dir() {
  const std::vector<std::string> candidates = {
      "datasets/benchmarks/nasa_tmr/bump3d",
      "../datasets/benchmarks/nasa_tmr/bump3d",
      "../../datasets/benchmarks/nasa_tmr/bump3d",
  };
  for (const auto& dir : candidates) {
    if (std::filesystem::exists(dir + "/grid5x45x21_vol.cgns")) return dir;
  }
  return {};
}

}  // namespace

int main() {
  using namespace rans;

  // 1. 3D BoxMeshGenerator + 3D WallDistance + 3D LineTopology + 3D Force integration
  BoxSpec bspec;
  bspec.nx = 6;
  bspec.ny = 5;
  bspec.nz = 4;
  bspec.lx = 1.2;
  bspec.ly = 1.0;
  bspec.lz = 0.8;
  bspec.periodic_axes = {false, false, false};
  Mesh box = BoxMeshGenerator(bspec).build();
  box.validate();
  GATE_CHECK(box.n_cells == 120);

  WallDistance wd_box({.wall_patch_names = {"zmin"}, .n_candidate_faces = 8});
  const WallDistanceField& wf_box = wd_box.compute(box);
  wf_box.check_all_defined("box3d");
  wf_box.check_finite_positive("box3d");
  for (long long c = 0; c < box.n_cells; ++c) {
    const double cz = box.cell_centroid[3 * static_cast<std::size_t>(c) + 2];
    GATE_CHECK(std::fabs(wf_box.distance[static_cast<std::size_t>(c)] - cz) < 1e-13);
  }
  verify_line_topology_3d(box);

  // Verify 3D wall force integration with lift_axis = 2 (z-lift) and 3D tangential velocity
  IdealGas gas(1.4, 287.05, 0.72);
  const double p_inf = 100000.0;
  const double dp = 500.0;
  const double rho0 = 1.2;
  const double T0 = (p_inf + dp) / (rho0 * gas.R());
  const double a0 = std::sqrt(gas.gamma() * gas.R() * T0);
  StateField states = make_uniform_field(
      box.n_cells, gas.to_conservative(Primitive{rho0, 20.0, 10.0, 0.0, p_inf + dp, T0, a0}));
  std::vector<double> mu_mol(static_cast<std::size_t>(box.n_cells), 2.0e-5);
  const double q_inf = 1000.0;
  const double s_ref = bspec.lx * bspec.ly;
  const app::ForceSummary fs = app::evaluate_wall_forces(
      box, gas, states, std::span<const double>(mu_mol), wf_box, {"zmin"}, p_inf, q_inf, s_ref, 2);
  // zmin normal is (0, 0, -1), so fz_p = dp * (-1) * s_ref -> cz = -dp / q_inf = -0.5
  GATE_CHECK(std::fabs(fs.cl - (-dp / q_inf)) < 1e-12);
  GATE_CHECK(std::fabs(fs.cz - (-dp / q_inf)) < 1e-12);
  // Shear on zmin: d1 = 0.5 * (lz / nz) = 0.1, tau_x = mu * 20 / 0.1, tau_y = mu * 10 / 0.1
  const double d1_expected = 0.5 * (bspec.lz / static_cast<double>(bspec.nz));
  const double cdv_expected = (2.0e-5 * 20.0 / d1_expected) / q_inf;
  const double cy_expected = (2.0e-5 * 10.0 / d1_expected) / q_inf;
  GATE_CHECK(std::fabs(fs.cd_v - cdv_expected) < 1e-12);
  GATE_CHECK(std::fabs(fs.cy - cy_expected) < 1e-12);
  GATE_CHECK(fs.faces.size() == static_cast<std::size_t>(bspec.nx * bspec.ny));

  // Verify centroid VTU output
  const auto tmp_dir = std::filesystem::temp_directory_path();
  const std::string box_vtu = (tmp_dir / "mesh_3d_gate_box.vtu").string();
  TurbField turb_box;
  turb_box.resize(static_cast<std::size_t>(box.n_cells), 1);
  std::fill(turb_box.scalar(0).begin(), turb_box.scalar(0).end(), 1e-4);
  write_centroid_vtu(box_vtu, {.mesh = &box,
                               .gas = &gas,
                               .states = &states,
                               .turb = &turb_box,
                               .wall = &wf_box,
                               .mu_mol = mu_mol,
                               .mu_t = mu_mol,
                               .p_inf = p_inf,
                               .q_inf = q_inf});
  GATE_CHECK(std::filesystem::file_size(box_vtu) > 500);
  std::filesystem::remove(box_vtu);

  // 2. Real 3D CGNS meshes (bump3d Hex + Tet) if dataset is present on disk
  const std::string bump_dir = find_bump3d_dir();
  if (!bump_dir.empty()) {
    const std::string hex_path = bump_dir + "/grid5x45x21_vol.cgns";
    Mesh hex = CgnsMeshReader(hex_path).build();
    hex.validate();
    GATE_CHECK(hex.n_cells == 3520);
    std::vector<std::string> wall_patches;
    for (const auto& p : hex.patches) {
      if (p.name.rfind("4000_", 0) == 0 || p.name == "viscous_solid") {
        wall_patches.push_back(p.name);
      }
    }
    GATE_CHECK(!wall_patches.empty());
    WallDistance wd_hex({.wall_patch_names = wall_patches, .n_candidate_faces = 12});
    const WallDistanceField& wf_hex = wd_hex.compute(hex);
    wf_hex.check_all_defined("bump3d_hex");
    wf_hex.check_finite_positive("bump3d_hex");
    verify_line_topology_3d(hex);

    // Verify write_cgns_vtu on real 3D CGNS hex mesh
    StateField hex_states = make_uniform_field(
        hex.n_cells, gas.to_conservative(Primitive{rho0, 69.0, 0.0, 0.0, p_inf, T0, a0}));
    const std::string hex_vtu = (tmp_dir / "mesh_3d_gate_bump_hex.vtu").string();
    write_cgns_vtu(hex_path, hex_vtu,
                   {.mesh = &hex, .gas = &gas, .states = &hex_states, .wall = &wf_hex,
                    .p_inf = p_inf, .q_inf = q_inf});
    GATE_CHECK(std::filesystem::file_size(hex_vtu) > 50000);
    std::filesystem::remove(hex_vtu);

    // 3D Tet CGNS
    const std::string tet_path = bump_dir + "/tetgrid5x45x21_vol.cgns";
    if (std::filesystem::exists(tet_path)) {
      Mesh tet = CgnsMeshReader(tet_path).build();
      tet.validate();
      GATE_CHECK(tet.n_cells > 3520);
      std::vector<std::string> tet_walls;
      for (const auto& p : tet.patches) {
        if (p.name.rfind("4000_", 0) == 0 || p.name == "viscous_solid") {
          tet_walls.push_back(p.name);
        }
      }
      GATE_CHECK(!tet_walls.empty());
      WallDistance wd_tet({.wall_patch_names = tet_walls, .n_candidate_faces = 12});
      const WallDistanceField& wf_tet = wd_tet.compute(tet);
      wf_tet.check_all_defined("bump3d_tet");
      wf_tet.check_finite_positive("bump3d_tet");
      verify_line_topology_3d(tet);
    }
    std::cout << "mesh_3d_gate: bump3d Hex (3520 cells) & Tet verified\n";
  }

  std::cout << "mesh_3d_gate: ALL CHECKS PASSED\n";
  return 0;
}
