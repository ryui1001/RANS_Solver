// ============================================================================
// ① 役割 (Role):
//    保存量・原始変数・流束ベクトルの物理的許容性および有限性検証の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::err_name(ErrCode)
//    - validate_conservative_raw(): 非有限値(NaN/Inf)・非正密度(ρ <= 0)の検出
//    - validate_primitive(): ρ > 0, p > 0, T > 0, a > 0 および有限性検証
//    - check_finite_flux(), make_uniform_field()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §7.1
//    - docs/refactoring_implementation_plan.md Review Focus #1, Task 1
// ============================================================================
#include "rans/core/state.hpp"

#include <cmath>
#include <string>

namespace rans {

namespace {

std::string cell_ctx(long long cell, const char* comp) {
  if (cell >= 0) {
    return "cell=" + std::to_string(cell) + " component=" + comp;
  }
  return std::string("component=") + comp;
}

}  // namespace

const char* err_name(ErrCode c) {
  switch (c) {
    case ErrCode::InvalidGas: return "InvalidGas";
    case ErrCode::InvalidParameter: return "InvalidParameter";
    case ErrCode::InvalidMesh: return "InvalidMesh";
    case ErrCode::InvalidBc: return "InvalidBc";
    case ErrCode::CountMismatch: return "CountMismatch";
    case ErrCode::NonFiniteState: return "NonFiniteState";
    case ErrCode::NonPositiveState: return "NonPositiveState";
    case ErrCode::StepAbort: return "StepAbort";
  }
  return "Unknown";
}

void validate_conservative_raw(const Conservative& u, long long cell) {
  const double comps[5] = {u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_E};
  const char* names[5] = {"rho", "rho_u", "rho_v", "rho_w", "rho_E"};
  for (int i = 0; i < 5; ++i) {
    if (!std::isfinite(comps[i])) {
      throw SolverError(ErrCode::NonFiniteState,
                        std::string("non-finite conservative component ") + names[i],
                        cell_ctx(cell, names[i]));
    }
  }
  if (!(u.rho > 0.0)) {
    throw SolverError(ErrCode::NonPositiveState,
                      "conservative density must be positive",
                      cell_ctx(cell, "rho"));
  }
}

void validate_primitive(const Primitive& w, long long cell) {
  const double comps[5] = {w.rho, w.u, w.v, w.w, w.p};
  const char* names[5] = {"rho", "u", "v", "w", "p"};
  for (int i = 0; i < 5; ++i) {
    if (!std::isfinite(comps[i])) {
      throw SolverError(ErrCode::NonFiniteState,
                        std::string("non-finite primitive component ") + names[i],
                        cell_ctx(cell, names[i]));
    }
  }
  if (!(w.rho > 0.0)) {
    throw SolverError(ErrCode::NonPositiveState,
                      "primitive density must be positive",
                      cell_ctx(cell, "rho"));
  }
  if (!(w.p > 0.0)) {
    throw SolverError(ErrCode::NonPositiveState,
                      "primitive pressure must be positive",
                      cell_ctx(cell, "p"));
  }
}

void check_finite_flux(const Flux5& f, long long face) {
  if (!std::isfinite(f.mass) || !std::isfinite(f.mx) || !std::isfinite(f.my) ||
      !std::isfinite(f.mz) || !std::isfinite(f.energy)) {
    const std::string ctx = face >= 0 ? ("face=" + std::to_string(face)) : "flux";
    throw SolverError(ErrCode::NonFiniteState, "non-finite numerical flux", ctx);
  }
}

StateField make_uniform_field(long long n_cells, const Conservative& u0) {
  if (n_cells < 0) {
    throw SolverError(ErrCode::CountMismatch, "negative cell count for StateField");
  }
  validate_conservative_raw(u0);
  return StateField(static_cast<std::size_t>(n_cells), u0);
}

}  // namespace rans
