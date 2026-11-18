#pragma once
// ============================================================================
// ① 役割 (Role):
//    亜音速流入・流出・遠方界の特性（リーマン不変量）境界条件部品群。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::FreestreamState (p, T, u, v, w)
//    - class rans::SubsonicInflowBc, SubsonicOutflowBc, FarfieldBc : BoundaryCondition
//      J+ = v_n + 2c/(γ-1), J- = v_n,inf - 2c_inf/(γ-1), s = p/ρ^γ
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §4.3, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.7
//    - docs/refactoring_implementation_plan.md Task 2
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

class SubsonicInflowBc final : public BoundaryCondition {
 public:
  explicit SubsonicInflowBc(FreestreamState inflow);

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
  explicit FarfieldBc(FreestreamState freestream);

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
};

}  // namespace rans
