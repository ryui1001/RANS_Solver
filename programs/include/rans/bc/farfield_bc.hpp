#pragma once
// ============================================================================
// ① 役割 (Role):
//    亜音速流入・流出・遠方界の特性境界条件部品群（Blazek §8.2 / リーマン不変量・全圧全温・流出静圧固定）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::FreestreamState (p, T, u, v, w)
//    - enum class rans::InflowMode { Riemann, TotalConditions, FixedVelocityTemp }
//    - enum class rans::FarfieldMode { Riemann, OutflowPressure }
//    - class rans::SubsonicInflowBc, SubsonicOutflowBc, FarfieldBc : BoundaryCondition
//      J+ = v_n + 2c/(γ-1), J- = v_n,inf - 2c_inf/(γ-1), s = p/ρ^γ, Outflow: p_f = p_∞
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §4.3, §7.1
//    - Blazek (2015) CFD Principles and Applications §8.2 / 立石 (2015) §4.1.7
// ============================================================================
#include "rans/bc/boundary_condition.hpp"

namespace rans {

struct FreestreamState {
  double p = 0.0;
  double T = 0.0;
  double u = 0.0;
  double v = 0.0;
  double w = 0.0;
};

enum class InflowMode { Riemann, TotalConditions, FixedVelocityTemp };
enum class FarfieldMode { Riemann, OutflowPressure };

class SubsonicInflowBc final : public BoundaryCondition {
 public:
  explicit SubsonicInflowBc(FreestreamState inflow,
                            InflowMode mode = InflowMode::Riemann);

  void apply_inviscid(const Mesh& mesh, const BoundaryPatch& patch,
                      const IdealGas& gas, const InviscidFlux& flux,
                      std::span<const Primitive> prim, const StateField& states,
                      ResidualWorkspace& ws) const override;

  void apply_viscous(const Mesh& mesh, const BoundaryPatch& patch,
                     const IdealGas& gas, std::span<const Primitive> prim,
                     std::span<const double> grad_u,
                     std::span<const double> grad_v,
                     std::span<const double> grad_w,
                     std::span<const double> grad_T,
                     std::span<const double> mu_eff,
                     std::span<const double> kappa_eff,
                     ResidualWorkspace& ws,
                     std::vector<WallMeasure>* wall_measures_out = nullptr) const override;

 private:
  FreestreamState inflow_;
  InflowMode mode_;
};

class SubsonicOutflowBc final : public BoundaryCondition {
 public:
  explicit SubsonicOutflowBc(double p_back);

  void apply_inviscid(const Mesh& mesh, const BoundaryPatch& patch,
                      const IdealGas& gas, const InviscidFlux& flux,
                      std::span<const Primitive> prim, const StateField& states,
                      ResidualWorkspace& ws) const override;

  void apply_viscous(const Mesh& mesh, const BoundaryPatch& patch,
                     const IdealGas& gas, std::span<const Primitive> prim,
                     std::span<const double> grad_u,
                     std::span<const double> grad_v,
                     std::span<const double> grad_w,
                     std::span<const double> grad_T,
                     std::span<const double> mu_eff,
                     std::span<const double> kappa_eff,
                     ResidualWorkspace& ws,
                     std::vector<WallMeasure>* wall_measures_out = nullptr) const override;

 private:
  double p_back_;
};

class FarfieldBc final : public BoundaryCondition {
 public:
  explicit FarfieldBc(FreestreamState freestream,
                      FarfieldMode mode = FarfieldMode::Riemann);

  void apply_inviscid(const Mesh& mesh, const BoundaryPatch& patch,
                      const IdealGas& gas, const InviscidFlux& flux,
                      std::span<const Primitive> prim, const StateField& states,
                      ResidualWorkspace& ws) const override;

  void apply_viscous(const Mesh& mesh, const BoundaryPatch& patch,
                     const IdealGas& gas, std::span<const Primitive> prim,
                     std::span<const double> grad_u,
                     std::span<const double> grad_v,
                     std::span<const double> grad_w,
                     std::span<const double> grad_T,
                     std::span<const double> mu_eff,
                     std::span<const double> kappa_eff,
                     ResidualWorkspace& ws,
                     std::vector<WallMeasure>* wall_measures_out = nullptr) const override;

 private:
  FreestreamState fs_;
  FarfieldMode mode_;
};

}  // namespace rans
