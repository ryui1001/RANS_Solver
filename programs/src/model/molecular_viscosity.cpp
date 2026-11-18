// ============================================================================
// ① 役割 (Role):
//    ConstantViscosity および SutherlandViscosity のセル一括評価・引数検証実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - ConstantViscosity::compute_cells()
//    - SutherlandViscosity::compute_cells(): μ(T) = μ_ref (T/T_ref)^(3/2) (T_ref+S)/(T+S)
//      不正定数・非正温度時に ErrCode::InvalidParameter 送出
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §7.1
//    - docs/refactoring_implementation_plan.md Review Focus #3, Task 3
// ============================================================================
#include "rans/model/molecular_viscosity.hpp"

#include <cmath>
#include <string>

namespace rans {

ConstantViscosity::ConstantViscosity(double mu0, double kappa_override)
    : mu0_(mu0), kappa_override_(kappa_override) {
  if (!std::isfinite(mu0_) || !(mu0_ > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter,
                      "ConstantViscosity mu0 must be finite and > 0");
  }
  if (!std::isfinite(kappa_override_) ||
      (kappa_override_ != -1.0 && !(kappa_override_ > 0.0))) {
    throw SolverError(ErrCode::InvalidParameter,
                      "ConstantViscosity kappa_override must be > 0 (or -1.0 for Pr auto)");
  }
}

void ConstantViscosity::compute_cells(const IdealGas& gas,
                                      std::span<const Primitive> prim,
                                      std::span<double> mu_out,
                                      std::span<double> kappa_out) const {
  if (mu_out.size() != prim.size() || kappa_out.size() != prim.size()) {
    throw SolverError(ErrCode::CountMismatch, "viscosity output span size mismatch");
  }
  const double kappa_val =
      (kappa_override_ > 0.0) ? kappa_override_ : (mu0_ * gas.cp() / gas.Pr());
  for (std::size_t c = 0; c < prim.size(); ++c) {
    mu_out[c] = mu0_;
    kappa_out[c] = kappa_val;
  }
}

SutherlandViscosity::SutherlandViscosity(double mu_ref, double T_ref, double S)
    : mu_ref_(mu_ref), T_ref_(T_ref), S_(S) {
  if (!std::isfinite(mu_ref_) || !(mu_ref_ > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter,
                      "SutherlandViscosity mu_ref must be finite and > 0", "mu_ref");
  }
  if (!std::isfinite(T_ref_) || !(T_ref_ > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter,
                      "SutherlandViscosity T_ref must be finite and > 0", "T_ref");
  }
  if (!std::isfinite(S_) || !(S_ > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter,
                      "SutherlandViscosity S must be finite and > 0", "S");
  }
}

void SutherlandViscosity::compute_cells(const IdealGas& gas,
                                        std::span<const Primitive> prim,
                                        std::span<double> mu_out,
                                        std::span<double> kappa_out) const {
  if (mu_out.size() != prim.size() || kappa_out.size() != prim.size()) {
    throw SolverError(ErrCode::CountMismatch, "viscosity output span size mismatch");
  }
  const double cp_over_pr = gas.cp() / gas.Pr();
  for (std::size_t c = 0; c < prim.size(); ++c) {
    const double T = prim[c].T;
    if (!std::isfinite(T) || !(T > 0.0)) {
      throw SolverError(ErrCode::InvalidParameter,
                        "SutherlandViscosity evaluated at non-positive or non-finite temperature",
                        "cell=" + std::to_string(c));
    }
    const double ratio = T / T_ref_;
    const double mu = mu_ref_ * std::pow(ratio, 1.5) * (T_ref_ + S_) / (T + S_);
    if (!std::isfinite(mu) || !(mu > 0.0)) {
      throw SolverError(ErrCode::InvalidParameter, "non-finite Sutherland viscosity",
                        "cell=" + std::to_string(c));
    }
    mu_out[c] = mu;
    kappa_out[c] = mu * cp_over_pr;
  }
}

}  // namespace rans
