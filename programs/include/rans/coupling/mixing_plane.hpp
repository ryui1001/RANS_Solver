#pragma once
// ============================================================================
// ① 役割 (Role):
//    多領域ターボ機械連成用の保存型 Mixed-Out Mixing-Plane インタフェース。
//    スパン方向バンドごとに質量・軸/径/周方向運動量・全エンタルピ・乱流スカラー
//    流束を積分し、1D 理想気体 Mixed-Out 解析解（低マッハ時は面積/質量流量重み付け
//    フォールバック）を解いて、線形補間・周方向回転により上下流境界へ双方向転送する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::MixingPlaneConfig
//    - struct rans::MixedOutBand
//    - struct rans::MixingPlaneMetrics
//    - class rans::MixingPlaneCoupler
// ③ 対応する設計書セクション (Design Reference):
//    - docs/roadmap.md Stage 9 (S9B)
// ============================================================================
#include <array>
#include <string>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans {

struct MixingPlaneConfig {
  std::array<double, 3> origin{0.0, 0.0, 0.0};
  std::array<double, 3> axis{0.0, 0.0, 1.0};
  int n_bands = 20;
  double mach_limit = 0.03;  // Below this axial Mach, fall back to area/mass-flux average
  double relax = 1.0;        // Under-relaxation factor in (0, 1]
};

struct MixedOutBand {
  double r = 0.0;
  double area = 0.0;
  double mdot = 0.0;
  double rho = 0.0;
  double p = 0.0;
  double T = 0.0;
  double u_axial = 0.0;
  double u_radial = 0.0;
  double u_theta = 0.0;
  double pt = 0.0;
  double Tt = 0.0;
  double turb0 = 0.0;
  double turb1 = 0.0;
  bool used_mixed_out = false;
};

struct MixingPlaneMetrics {
  double mdot_up = 0.0;
  double mdot_dn = 0.0;
  double mdot_rel_diff = 0.0;
  double pt_up = 0.0;
  double pt_dn = 0.0;
  double Tt_up = 0.0;
  double Tt_dn = 0.0;
  double p_up = 0.0;
  double p_dn = 0.0;
  double F_theta_up = 0.0;
  double F_theta_dn = 0.0;
  double ht_up = 0.0;
  double ht_dn = 0.0;
};

class MixingPlaneCoupler {
 public:
  // Compute spanwise mixed-out bands on a boundary patch.
  // is_outlet_patch=true: outward normal aligns with flow (mdot > 0 leaving domain).
  // is_outlet_patch=false: outward normal opposes flow (mdot > 0 entering domain).
  static std::vector<MixedOutBand> compute_bands(const Mesh& mesh, const std::string& patch_name,
                                                 const IdealGas& gas, const StateField& states,
                                                 const TurbField* turb, bool is_outlet_patch,
                                                 const MixingPlaneConfig& cfg);

  // Linearly interpolate band quantities at radius r (clamped at endpoints).
  static MixedOutBand interpolate_band(const std::vector<MixedOutBand>& bands, double r);

  // Populate per-face downstream inlet BC arrays (aligned with patch->face_ids order,
  // skipping any periodic faces if present) from upstream mixed-out bands.
  // Velocity (u_axial, u_radial, u_theta) is rotated into Cartesian (u, v, w) at each face azimuth.
  static void evaluate_downstream_inlet_bc(
      const Mesh& dn_mesh, const std::string& dn_patch,
      const std::vector<MixedOutBand>& up_bands, const MixingPlaneConfig& cfg,
      std::vector<double>& p_out, std::vector<double>& T_out,
      std::vector<double>& u_out, std::vector<double>& v_out, std::vector<double>& w_out,
      std::vector<double>& turb0_out, std::vector<double>& turb1_out);

  // Populate per-face upstream outlet back-pressure array from downstream mixed-out bands.
  static void evaluate_upstream_outlet_bc(
      const Mesh& up_mesh, const std::string& up_patch,
      const std::vector<MixedOutBand>& dn_bands, const MixingPlaneConfig& cfg,
      std::vector<double>& p_back_out);

  // Compute integrated mass/momentum/enthalpy/pressure conservation metrics across the interface.
  static MixingPlaneMetrics compute_metrics(const std::vector<MixedOutBand>& up_bands,
                                            const std::vector<MixedOutBand>& dn_bands,
                                            const IdealGas& gas);
};

}  // namespace rans
