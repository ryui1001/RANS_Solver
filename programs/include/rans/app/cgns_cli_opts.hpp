#pragma once
// ============================================================================
// ① 役割 (Role):
//    cgns_rans_main 用のコマンドライン引数構造体 Opts3d およびパーサ。
//    外部空力（Mach/Re 指定）に加え、ターボ機械翼列用の直接指定（Pt_in/Tt_in/p_out/
//    流入角/乱れ強さ/等温壁）および周期パッチ接続（--periodic）をサポートする。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::app::PeriodicSpec
//    - struct rans::app::Opts3d
//    - rans::app::parse_opts_3d(int argc, char** argv, Opts3d& o)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, docs/roadmap.md §S7
// ============================================================================
#include <array>
#include <map>
#include <string>
#include <vector>

namespace rans::app {

struct PeriodicSpec {
  std::string patch_a;
  std::string patch_b;
  std::array<double, 3> translation{0.0, 0.0, 0.0};
};

struct PeriodicRotSpec {
  std::string patch_a;
  std::string patch_b;
  std::array<double, 3> origin{0.0, 0.0, 0.0};
  std::array<double, 3> axis{0.0, 0.0, 1.0};
  double angle_deg = 0.0;
};

struct Opts3d {
  std::string mesh_path;
  std::string turb_mode = "sa_neg";      // laminar | sa | sa_neg | sst
  std::string flux_mode = "slau";        // slau | slau2
  std::string recon_mode = "muscl2";     // muscl2 | muscl2_nolim | first
  std::string precond_mode = "coupled";  // decoupled | coupled | fullblock
  std::string init_solution;
  std::string save_solution;
  std::string out_json;
  std::string wall_csv;
  std::string out_vtu;
  std::string slice_csv;
  double slice_y = 0.0;
  double slice_tol = 0.05;
  double mach = 0.2;
  double reynolds = 3.0e6;
  double l_ref = 1.0;
  double s_ref = 1.5;
  double t_inf = 300.0;
  double sa_ratio = 3.0;
  bool sa_use_ft2 = false;
  int lift_axis = 2;  // 2 = z (bump3d default), 1 = y
  int max_steps = 120;
  double tol = 1e-9;
  double cfl0 = 10.0;
  double cfl_max = 1e8;
  int gmres_iter = 60;
  double gmres_tol = 5e-2;
  int sweeps = 2;
  double venkat_k = 0.3;
  double muscl_kappa = 1.0 / 3.0;
  bool bnd_grad_extrap = true;
  bool wall_function = false;
  bool trace = false;
  double aoa_deg = 0.0;
  // Turbomachinery / internal cascade direct BC options (> 0 enables override)
  double pt_in = -1.0;
  double tt_in = -1.0;
  double p_out = -1.0;
  double tu_in = -1.0;       // freestream turbulence intensity (e.g. 0.01 = 1%)
  double mut_ratio = 10.0;   // eddy-to-molecular viscosity ratio at inlet for SST
  double wall_temp = -1.0;   // > 0 => NoSlipIsothermal(wall_temp)
  std::vector<PeriodicSpec> periodics;
  std::vector<PeriodicRotSpec> periodic_rots;
  std::vector<std::string> stationary_walls;
  // Rotating frame (MRF) options
  std::array<double, 3> mrf_omega{0.0, 0.0, 0.0};
  std::array<double, 3> mrf_origin{0.0, 0.0, 0.0};
  // Unsteady URANS options
  bool unsteady = false;
  std::string scheme = "bdf2";
  double dt_phys = 1.0e-3;
  int nt = 100;
  int inner_steps = 20;
  double inner_rel_tol = 1.0e-3;
  double inner_abs_tol = 1.0e-9;
  int stats_start = 0;
  bool extrapolate_init = true;
  std::string history_csv, probe_csv, mean_vtu, vtu_prefix, load_restart, save_restart;
  int vtu_every = 0, restart_every = 0;
  std::map<std::string, std::string> bc_overrides;
  std::vector<std::array<double, 3>> probes;
};

int parse_opts_3d(int argc, char** argv, Opts3d& o);

}  // namespace rans::app
