#pragma once
// ============================================================================
// ① 役割 (Role):
//    Blasius 平板境界層検証（NASA GRC 参照読込・壁面トポロジ検査・境界会計・
//    速度/Cf サンプリング・格子自己収束・S5-C-06/R-07 JSON 出力）の補助モジュール。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct BlasiusCond, struct BlasiusGridResult, struct BlasiusRefMeta
//    - check_blasius_topology(), sample_blasius_fields(), evaluate_blasius_references(),
//      append_blasius_profile_json(), build_blasius_acceptance_json()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3, §8
//    - docs/s5_criteria_proposal.md §5.7
// ============================================================================
#include <iosfwd>
#include <string>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/time/time_integrator.hpp"

namespace rans::verif {

struct BlasiusCond {
  double M = 0.1;
  double p = 41368.54;
  double T = 388.889;
  double U = 39.5326;
  double nu = 6.042817e-5;
  double L = 0.3048;
  double gamma = 1.4;
  double R = 287.05;
  double Pr = 0.72;
  double rho = 0.0;
  double mu = 0.0;
  double kappa = 0.0;
  double ReL = 0.0;
};

struct BlasiusTopo {
  long long boundary_faces = 0;
  long long bottom = 0;
  long long plate = 0;
  long long upstream_slip = 0;
  long long inflow = 0;
  long long outflow = 0;
  long long farfield = 0;
  long long periodic_faces = 0;
  long long wrong_bc = 0;
  long long nonadiabatic = 0;
};

struct BlasiusGridResult {
  int nx = 0;
  int ny = 0;
  long long n_cells = 0;
  std::string solver;
  std::string initial_state;
  double cfl_used = 0.0;
  double x_cluster = 0.0;
  double x_min = 0.0;
  double x_min_over_L = 0.0;
  double dx = 0.0;
  double h_far = 0.0;
  double wall_eta1 = 0.0;
  double wall_eta_interface = 0.0;
  double y_plus_estimate = 0.0;
  long long steps = 0;
  // GMRES 観測（restart スキャン・性能記録専用。数値経路への影響なし）。
  int gmres_restart = 0;      // 実行時の有効値（既定 360）
  long long matvecs_total = 0;  // run+polish 累計 GMRES matvec
  // S5.5 前処理スキャン観測（線形解の質・前処理実効設定）。
  int matvecs_max_step = 0;
  double ew_eta_min = 0.0;
  double ew_eta_median = 0.0;
  double ew_eta_max = 0.0;
  double precond_apply_s = 0.0;
  double precond_omega = 1.0;
  double precond_diag_mult = 1.0;
  bool precond_low_mach = true;
  int precond_nsweeps = 1;
  std::string precond_scheme;
  long long abort_step = -1;
  std::string abort_detail;
  double walltime = 0.0;
  double residual0 = 0.0;
  double residual_final = 0.0;
  double residual_ratio = 0.0;
  double dt_min = 0.0;
  double dt_max = 0.0;
  double h_eff = 0.0;
  bool converged = false;
  bool aborted = false;
  bool plateau = false;
  bool refreshed = false;
  double bc_mass = 0.0;
  double bc_momentum = 0.0;
  double bc_energy = 0.0;
  double bc_mass_scale = 0.0;
  double bc_momentum_scale = 0.0;
  double bc_energy_scale = 0.0;
  double bc_mass_sum = 0.0;
  double bc_mx_sum = 0.0;
  double bc_my_sum = 0.0;
  double bc_mz_sum = 0.0;
  double bc_energy_sum = 0.0;
  bool wall_topology_ok = false;
  BlasiusTopo topo{};
  std::string topo_note;
  bool reference_available = false;
  std::vector<double> u_over_U;
  std::vector<double> T_over_Tinf;
  std::vector<double> cf;
  std::vector<double> ref_u;
  std::vector<double> err_u;
  std::vector<double> ref_cf;
  std::vector<double> formula_cf;
  std::vector<double> err_cf;
  double e_max_u = 0.0;
  double e_l2_u = 0.0;
  double e_max_cf = 0.0;
  double e_l2_cf = 0.0;
};

struct BlasiusRefMeta {
  std::string ref_dir = "datasets/benchmarks/nasa_grc_laminar_flat_plate";
  bool ref_ok = false;
  bool fplam_ok = false;
  double cf_tab_rel = 0.0;
  double d_interp = 0.0;
};

bool check_blasius_topology(const Mesh& mesh, long long nx, long long ny,
                            BlasiusTopo& t, std::string& note);

void record_boundary_account(const BlasiusCond& c, const IdealGas& gas,
                             const ResidualWorkspace& ws, BlasiusGridResult& r);

void sample_blasius_fields(const Mesh& mesh, const IdealGas& gas,
                           const BlasiusCond& c, const StateField& states,
                           const std::vector<WallMeasure>& wall_measures,
                           BlasiusGridResult& r);

BlasiusRefMeta evaluate_blasius_references(const BlasiusCond& c,
                                           const std::string& dataset_dir,
                                           std::vector<BlasiusGridResult>& grids);

void append_blasius_profile_json(std::ostream& s, const BlasiusGridResult& r);

std::string build_blasius_acceptance_json(
    const BlasiusCond& c, const IdealGas& gas, const std::string& scheme_name,
    const std::string& dataset_dir, double cfl_init, long long max_steps,
    bool quick, bool grid_seq, double freestream_rel,
    std::vector<BlasiusGridResult>& grids,
    const std::string& recon_name = "MUSCL", double recon_kappa = 1.0 / 3.0);

}  // namespace rans::verif
