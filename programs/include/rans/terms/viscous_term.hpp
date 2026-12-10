#pragma once
// ============================================================================
// ① 役割 (Role):
//    基礎方程式の粘性・熱拡散流束項（勾配・粘性係数・乱流渦粘性・境界粘性流束の統合）部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::ViscousTerm
//    - accumulate(): F_visc·ΔS = (0, τ·ΔS, (τ·v - q)·ΔS), q = -κ_eff ∇T, λ = -2/3 μ_eff
//    - wall_measures(), mu_mol(), mu_t(), cell_gradient()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.3
// ============================================================================
#include <memory>
#include <span>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/grad/gradient_bank.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"

namespace rans {

class ViscousTerm {
 public:
  ViscousTerm(std::unique_ptr<GradientEvaluator> grad,
              std::unique_ptr<MolecularViscosity> mol_visc,
              std::unique_ptr<TurbulenceModel> turb_model);

  // prim は EquationSystem が 1 残差評価につき 1 回だけ変換したセル基本状態量。
  void accumulate(const Mesh& mesh, const IdealGas& gas,
                  const StateField& states, std::span<const Primitive> prim,
                  BoundarySet& bcs, ResidualWorkspace& ws);

  const std::vector<WallMeasure>& wall_measures() const { return wall_measures_; }
  const std::vector<double>& mu_mol() const { return mu_mol_; }
  const std::vector<double>& mu_t() const { return mu_t_; }
  const std::vector<double>& mu_eff() const { return mu_eff_; }
  const std::vector<double>& kappa_eff() const { return kappa_eff_; }
  const GradientBank& gradients() const { return grad_bank_; }
  const GradientBank& update_gradients(const Mesh& mesh,
                                       std::span<const Primitive> prim) const;
  void cell_gradient(long long cell, double gu[3], double gv[3],
                     double gw[3], double gT[3]) const;

 private:
  std::unique_ptr<GradientEvaluator> grad_;
  std::unique_ptr<MolecularViscosity> mol_visc_;
  std::unique_ptr<TurbulenceModel> turb_model_;

  mutable GradientBank grad_bank_;
  std::vector<double> mu_mol_, kappa_mol_, mu_t_, kappa_t_, mu_eff_, kappa_eff_;
  std::vector<WallMeasure> wall_measures_;
};

}  // namespace rans
