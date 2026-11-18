#pragma once
// ============================================================================
// ① 役割 (Role):
//    滑り壁 (SlipWallBc) および粘着壁 (NoSlipWallBc: 断熱・等温・移動壁) 境界条件部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::WallThermal (Adiabatic() -> Q_w = +0.0 厳密強制, Isothermal(T_wall))
//    - class rans::SlipWallBc : BoundaryCondition (鏡像ゴースト + Riemann 流束)
//    - class rans::NoSlipWallBc : BoundaryCondition (G2/G3 壁面法線勾配 + 壁面応力/熱流束計測)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §4.3, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.7
//    - docs/refactoring_implementation_plan.md Review Focus #4, Task 2
// ============================================================================
#include <array>

#include "rans/bc/boundary_condition.hpp"

namespace rans {

struct WallThermal {
  bool isothermal = false;
  double T_wall = 0.0;

  static WallThermal Adiabatic() { return WallThermal{false, 0.0}; }
  static WallThermal Isothermal(double T_w);
};

class SlipWallBc final : public BoundaryCondition {
 public:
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
};

class NoSlipWallBc final : public BoundaryCondition {
 public:
  explicit NoSlipWallBc(WallThermal thermal = WallThermal::Adiabatic(),
                        std::array<double, 3> wall_velocity = {0.0, 0.0, 0.0});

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
  WallThermal thermal_;
  std::array<double, 3> velocity_;
};

}  // namespace rans
