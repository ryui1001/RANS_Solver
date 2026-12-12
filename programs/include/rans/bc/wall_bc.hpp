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
#include <string>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/core/rotating_frame.hpp"

namespace rans {

struct WallLineStencil {
  long long c2 = -1;
  long long c3 = -1;
  double d2 = 0.0;
  double d3 = 0.0;
};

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

 private:
  struct CachedSlipPatch {
    const Mesh* mesh = nullptr;
    long long n_cells = -1;
    std::string patch_name;
    std::size_t face_count = 0;
    bool unique_owners = false;
  };
  bool has_unique_owners(const Mesh& mesh, const BoundaryPatch& patch) const;
  mutable std::vector<CachedSlipPatch> patch_cache_;
};

class NoSlipWallBc final : public BoundaryCondition {
 public:
  explicit NoSlipWallBc(WallThermal thermal = WallThermal::Adiabatic(),
                        std::array<double, 3> wall_velocity = {0.0, 0.0, 0.0},
                        RotatingFrame frame = {});

  void set_rotating_frame(const RotatingFrame& frame) {
    frame.validate();
    frame_ = frame;
  }
  const RotatingFrame& rotating_frame() const noexcept { return frame_; }
  void set_stationary_in_inertial(bool stationary) noexcept { stationary_in_inertial_ = stationary; }
  bool stationary_in_inertial() const noexcept { return stationary_in_inertial_; }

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
  struct CachedPatchStencils {
    const Mesh* mesh = nullptr;
    long long n_cells = -1;
    std::string patch_name;
    std::size_t face_count = 0;
    std::vector<WallLineStencil> stencils;
  };
  const std::vector<WallLineStencil>& get_stencils(const Mesh& mesh, const BoundaryPatch& patch) const;

  WallThermal thermal_;
  std::array<double, 3> velocity_;
  RotatingFrame frame_{};
  bool stationary_in_inertial_ = false;
  mutable std::vector<CachedPatchStencils> stencil_cache_;
};

}  // namespace rans
