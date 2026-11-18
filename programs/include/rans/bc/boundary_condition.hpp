#pragma once
// ============================================================================
// ① 役割 (Role):
//    境界条件の抽象インターフェースおよびパッチ別管理・一括適用コンテナ BoundarySet。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::WallMeasure (Q_w, W_w, tau_n, tau_t, mass_flux = +0.0)
//    - class rans::BoundaryCondition: apply_inviscid(), apply_viscous()
//    - class rans::BoundarySet: add(), validate_against_mesh(), apply_inviscid(), apply_viscous()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §4.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.7
//    - docs/refactoring_implementation_plan.md Review Focus #2, Task 2
// ============================================================================
#include <array>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/flux/inviscid_flux.hpp"
#include "rans/mesh/mesh.hpp"

namespace rans {

struct WallMeasure {
  long long face = -1;
  bool isothermal = false;
  double T_face = 0.0;
  double Q_w = 0.0;
  double W_w = 0.0;
  double tau_n = 0.0;
  double tau_t = 0.0;
  double mass_flux = 0.0;
  std::array<double, 3> velocity_wall{0.0, 0.0, 0.0};
};

class BoundaryCondition {
 public:
  virtual ~BoundaryCondition() = default;

  virtual void apply_inviscid(
      const Mesh& mesh, const BoundaryPatch& patch, const IdealGas& gas,
      const InviscidFlux& flux, std::span<const Primitive> prim,
      const StateField& states, ResidualWorkspace& ws) const = 0;

  virtual void apply_viscous(
      const Mesh& mesh, const BoundaryPatch& patch, const IdealGas& gas,
      std::span<const Primitive> prim, std::span<const double> grad_u,
      std::span<const double> grad_v, std::span<const double> grad_w,
      std::span<const double> grad_T, std::span<const double> mu_eff,
      std::span<const double> kappa_eff, ResidualWorkspace& ws,
      std::vector<WallMeasure>* wall_measures_out = nullptr) const = 0;
};

class BoundarySet {
 public:
  void add(std::string patch_name, std::unique_ptr<BoundaryCondition> bc);
  void validate_against_mesh(const Mesh& mesh) const;

  void apply_inviscid(const Mesh& mesh, const IdealGas& gas, const InviscidFlux& flux,
                      std::span<const Primitive> prim, const StateField& states,
                      ResidualWorkspace& ws) const;

  void apply_viscous(const Mesh& mesh, const IdealGas& gas,
                     std::span<const Primitive> prim, std::span<const double> grad_u,
                     std::span<const double> grad_v, std::span<const double> grad_w,
                     std::span<const double> grad_T, std::span<const double> mu_eff,
                     std::span<const double> kappa_eff, ResidualWorkspace& ws,
                     std::vector<WallMeasure>* wall_measures_out = nullptr) const;

 private:
  struct Entry {
    std::string name;
    std::unique_ptr<BoundaryCondition> bc;
  };
  const BoundaryCondition* find_bc(std::string_view name) const;
  std::vector<Entry> entries_;
};

}  // namespace rans
