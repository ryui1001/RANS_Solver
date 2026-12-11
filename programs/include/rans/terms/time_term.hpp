#pragma once
// ============================================================================
// ① 役割 (Role):
//    基礎方程式の時間項（局所時間刻み・一様時間刻み）と陰解法対角寄与を担う部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::TimeTerm: accumulate_rhs_and_diag(), is_local_time()
//    - class rans::SteadyLocalTimeTerm: Δt_c = min_{f∈c}(CFL·ΔV_c / λ_f), a_{n+1,c} = ΔV_c/Δt_c (立石 Eq.4.80)
//    - class rans::UniformTimeTerm: Δt = min_c(CFL·ΔV_c / Σ_{f∈c} λ_f) または固定 Δt
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.5 式(4.80)
//    - docs/refactoring_implementation_plan.md Review Focus #5, Task 2
// ============================================================================
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/time/dual_time.hpp"

namespace rans {

class TimeTerm {
 public:
  virtual ~TimeTerm() = default;

  virtual bool is_local_time() const = 0;
  // Populates ws.cell_dt, adds ΔV_c / Δt_c to ws.cell_diag_add, and returns min Δt.
  virtual double accumulate_rhs_and_diag(
      const Mesh& mesh, const IdealGas& gas, const StateField& states,
      ResidualWorkspace& ws) const = 0;
};

class SteadyLocalTimeTerm final : public TimeTerm {
 public:
  explicit SteadyLocalTimeTerm(double cfl = 10.0);

  bool is_local_time() const override { return true; }
  double cfl() const { return cfl_; }

  double accumulate_rhs_and_diag(
      const Mesh& mesh, const IdealGas& gas, const StateField& states,
      ResidualWorkspace& ws) const override;

 private:
  double cfl_;
};

class UniformTimeTerm final : public TimeTerm {
 public:
  explicit UniformTimeTerm(double cfl = 0.5, double fixed_dt = 0.0);

  bool is_local_time() const override { return false; }
  double cfl() const { return cfl_; }
  double fixed_dt() const { return fixed_dt_; }

  double accumulate_rhs_and_diag(
      const Mesh& mesh, const IdealGas& gas, const StateField& states,
      ResidualWorkspace& ws) const override;

 private:
  double cfl_;
  double fixed_dt_;
};

class Bdf2TimeTerm final : public TimeTerm {
 public:
  explicit Bdf2TimeTerm(double pseudo_cfl = 10.0, DualTimeCoeffs phys = {});

  bool is_local_time() const override { return true; }
  double pseudo_cfl() const { return pseudo_cfl_; }
  const DualTimeCoeffs& phys_coeffs() const { return phys_; }

  void set_history(const DualTimeCoeffs& phys, const StateField* u_n,
                   const StateField* u_nm1 = nullptr);

  double accumulate_rhs_and_diag(
      const Mesh& mesh, const IdealGas& gas, const StateField& states,
      ResidualWorkspace& ws) const override;

 private:
  double pseudo_cfl_;
  DualTimeCoeffs phys_;
  const StateField* u_n_ = nullptr;
  const StateField* u_nm1_ = nullptr;
};

}  // namespace rans
