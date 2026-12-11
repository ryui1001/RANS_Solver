#pragma once
// ============================================================================
// ① 役割 (Role):
//    rmesh_rans_main 用の壁面空力力評価・バイナリ解ファイル保存/読込/補間ヘルパ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::app::WallFaceRecord, ForceSummary, SavedSolution
//    - evaluate_wall_forces / save_solution_binary / load_solution_binary /
//      interpolate_solution_nearest (SpatialIndex3D 利用)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/redesign_traceability.md W4-04
// ============================================================================
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <string>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans::app {

struct WallFaceRecord {
  double x = 0.0, y = 0.0, z = 0.0;
  double cp = 0.0, cf_x = 0.0, cf_y = 0.0, cf_z = 0.0, cf_mag = 0.0, y_plus = 0.0;
};

struct ForceSummary {
  double cl = 0.0, cd = 0.0, cd_p = 0.0, cd_v = 0.0;
  double cy = 0.0, cz = 0.0;
  double yplus_min = 0.0, yplus_avg = 0.0, yplus_max = 0.0;
  double reattach_x = std::numeric_limits<double>::quiet_NaN();
  std::vector<WallFaceRecord> faces;
};

struct SavedSolution {
  std::int64_t n_cells = 0;
  std::int32_t n_turb = 0;
  std::vector<double> centroids;  // 3 * n_cells
  std::vector<Conservative> states;
  std::vector<double> turb;  // n_cells * n_turb
};

// lift_axis: 1 = y-axis (2D default), 2 = z-axis (3D bump3d etc.).
ForceSummary evaluate_wall_forces(const Mesh& mesh, const IdealGas& gas,
                                  const StateField& states, const ViscousTerm* viscous,
                                  const WallDistanceField& wf,
                                  const std::vector<std::string>& wall_patches,
                                  double p_inf, double q_inf, double s_ref,
                                  int lift_axis = 1);

// Overload accepting molecular viscosity array directly (for GPU runs without CPU ViscousTerm).
ForceSummary evaluate_wall_forces(const Mesh& mesh, const IdealGas& gas,
                                  const StateField& states, std::span<const double> mu_mol,
                                  const WallDistanceField& wf,
                                  const std::vector<std::string>& wall_patches,
                                  double p_inf, double q_inf, double s_ref,
                                  int lift_axis = 1);

bool save_solution_binary(const std::string& path, const Mesh& mesh,
                          const StateField& states, const TurbField& turb);

bool load_solution_binary(const std::string& path, SavedSolution& out);

// Returns true if exact 1-to-1 cell match was used; false if SpatialIndex3D nearest-neighbor.
bool initialize_states_from_solution(const Mesh& mesh, const SavedSolution& init_sol,
                                     StateField& states,
                                     std::vector<std::size_t>& init_nearest);

}  // namespace rans::app
