#pragma once
// ============================================================================
// ① 役割 (Role):
//    基礎方程式の4項（非粘性・粘性・源項・時間項）および境界条件を束ねるシステム部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::EquationSystem : ResidualEvaluator
//    - evaluate(): R(Q) = R_inv(Q) - R_visc(Q) - ΔV S(Q) および ΔV_c/Δt_c 蓄積
//    - validate_mesh(): メッシュ閉合・境界パッチ完全一致の検証
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1
// ============================================================================
#include <memory>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/source_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/time_integrator.hpp"

namespace rans {

class EquationSystem final : public ResidualEvaluator {
 public:
  EquationSystem(std::unique_ptr<InviscidTerm> inviscid,
                 std::unique_ptr<ViscousTerm> viscous,
                 std::unique_ptr<SourceTerm> source,
                 BoundarySet bcs,
                 std::unique_ptr<TimeTerm> time_term);

  void validate_mesh(const Mesh& mesh) const;

  void evaluate(const Mesh& mesh, const IdealGas& gas,
                const StateField& states, ResidualWorkspace& ws) override;

  void evaluate_residual_only(const Mesh& mesh, const IdealGas& gas,
                              const StateField& states, ResidualWorkspace& ws) override;

  bool is_local_time() const override { return time_term_->is_local_time(); }
  const std::vector<double>* cell_mu_eff() const override {
    return viscous_ ? &viscous_->mu_eff() : nullptr;
  }
  const std::vector<double>* cell_kappa_eff() const override {
    return viscous_ ? &viscous_->kappa_eff() : nullptr;
  }

  const InviscidTerm& inviscid() const { return *inviscid_; }
  const ViscousTerm* viscous() const { return viscous_.get(); }
  const BoundarySet& boundaries() const { return bcs_; }
  const TimeTerm& time_term() const { return *time_term_; }

 private:
  void evaluate_impl(const Mesh& mesh, const IdealGas& gas,
                     const StateField& states, ResidualWorkspace& ws,
                     bool include_time_term);

  std::unique_ptr<InviscidTerm> inviscid_;
  std::unique_ptr<ViscousTerm> viscous_;
  std::unique_ptr<SourceTerm> source_;
  BoundarySet bcs_;
  std::unique_ptr<TimeTerm> time_term_;
  std::vector<Primitive> prim_;
};

}  // namespace rans
