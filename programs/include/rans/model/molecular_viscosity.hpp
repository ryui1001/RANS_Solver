#pragma once
// ============================================================================
// ① 役割 (Role):
//    分子粘性係数 μ および熱伝導率 κ の評価モデル（固定粘性・サザーランド則）部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::MolecularViscosity: compute_cells() (セル一括計算)
//    - class rans::ConstantViscosity (μ = μ0, κ = μ0 cp / Pr または指定値)
//    - class rans::SutherlandViscosity: μ(T) = μ_ref (T/T_ref)^{3/2} (T_ref+S)/(T+S)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §4.3, §5, §7.1
//    - docs/refactoring_implementation_plan.md Review Focus #3, Task 3
// ============================================================================
#include <span>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"

namespace rans {

class MolecularViscosity {
 public:
  virtual ~MolecularViscosity() = default;

  virtual void compute_cells(
      const IdealGas& gas, std::span<const Primitive> prim,
      std::span<double> mu_out, std::span<double> kappa_out) const = 0;
};

class ConstantViscosity final : public MolecularViscosity {
 public:
  explicit ConstantViscosity(double mu0, double kappa_override = -1.0);

  void compute_cells(const IdealGas& gas, std::span<const Primitive> prim,
                     std::span<double> mu_out,
                     std::span<double> kappa_out) const override;

 private:
  double mu0_;
  double kappa_override_;
};

class SutherlandViscosity final : public MolecularViscosity {
 public:
  SutherlandViscosity(double mu_ref = 1.716e-5, double T_ref = 273.15,
                      double S = 110.4);

  void compute_cells(const IdealGas& gas, std::span<const Primitive> prim,
                     std::span<double> mu_out,
                     std::span<double> kappa_out) const override;

 private:
  double mu_ref_;
  double T_ref_;
  double S_;
};

}  // namespace rans
