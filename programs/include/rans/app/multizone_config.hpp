#pragma once
// ============================================================================
// ① 役割 (Role):
//    汎用 N 領域ターボ機械連成 GPU ドライバ用の INI 設定パーサおよび設定データ構造。
//    特定のケース名をハードコードせず、[global] / [zone] / [interface] セクションから
//    メッシュ・MRF 回転系・回転周期境界・流入出境界・Mixing-Plane 連成定義を読み込む。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::app::PeriodicRotSpec
//    - struct rans::app::InflowTotalSpec
//    - struct rans::app::OutflowSpec
//    - struct rans::app::ZoneConfig
//    - struct rans::app::InterfaceConfig
//    - struct rans::app::MultiZoneConfig
//    - parse_multizone_config(path) -> MultiZoneConfig
// ③ 対応する設計書セクション (Design Reference):
//    - docs/roadmap.md Stage 9 (S9C)
// ============================================================================
#include <array>
#include <string>
#include <vector>

namespace rans::app {

struct PeriodicRotSpec {
  std::string patch_a;
  std::string patch_b;
  double angle_deg = 0.0;
};

struct InflowTotalSpec {
  std::string patch;
  double pt = 101325.0;
  double Tt = 300.0;
  std::array<double, 3> dir{0.0, 0.0, 1.0};
};

struct OutflowSpec {
  std::string patch;
  double p_back = 101325.0;
};

struct ZoneConfig {
  std::string name;
  std::string mesh_path;
  std::array<double, 3> omega{0.0, 0.0, 0.0};
  std::array<double, 3> origin{0.0, 0.0, 0.0};
  double init_p = 101325.0;
  double init_T = 300.0;
  std::array<double, 3> init_u{0.0, 0.0, 50.0};
  double init_nu_tilde_ratio = 10.0;
  std::vector<std::string> wall_patches;
  std::vector<std::string> stationary_wall_patches;
  std::vector<std::string> surface_csv_patches;
  std::vector<PeriodicRotSpec> periodic_rot;
  std::vector<InflowTotalSpec> inflow_total;
  std::vector<OutflowSpec> outflow;
  std::vector<InflowTotalSpec> mp_inlet;
  std::vector<OutflowSpec> mp_outlet;
};

struct InterfaceConfig {
  std::string name;
  std::string up_zone;
  std::string up_patch;
  std::string dn_zone;
  std::string dn_patch;
};

struct MultiZoneConfig {
  double gamma = 1.4;
  double R = 287.058;
  double Pr = 0.72;
  std::string turb_model = "sa-neg";  // laminar | sa | sa-neg | sst
  bool wall_function = false;
  std::string flux = "slau2";
  std::string limiter = "venkatakrishnan";
  double vk_k = 5.0;
  int outer_iters = 40;
  int warmup_outer = 4;
  int steps_per_outer = 10;
  double cfl0_warmup = 5.0;
  double cfl0 = 10.0;
  double cfl_max = 1.0e6;
  int gmres_restart = 40;
  int gmres_max_iter = 40;
  double gmres_tol = 2.0e-2;
  double residual_tol = 1.0e-8;
  double mp_relax = 0.6;
  int mp_bands = 24;
  double mp_mach_limit = 0.03;
  double mp_tol = 1.0e-4;
  std::array<double, 3> origin{0.0, 0.0, 0.0};
  std::array<double, 3> axis{0.0, 0.0, 1.0};
  std::string out_dir = "multizone_out";
  bool write_vtu = true;

  std::vector<ZoneConfig> zones;
  std::vector<InterfaceConfig> interfaces;
};

MultiZoneConfig parse_multizone_config(const std::string& path);

}  // namespace rans::app
