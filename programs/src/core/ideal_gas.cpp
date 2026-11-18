// ============================================================================
// ① 役割 (Role):
//    理想気体物性の検証および保存量・原始変数間の厳格な相互変換実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - IdealGas::IdealGas(): γ > 1, R > 0, Pr > 0 の検証（InvalidGas 送出）
//    - IdealGas::to_primitive(), IdealGas::to_conservative()
//    - IdealGas::to_primitive_batch(): クリップ・フロア無しの全セル一括変換
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §7.1
//    - docs/refactoring_implementation_plan.md Review Focus #1, Task 1
// ============================================================================
#include "rans/core/ideal_gas.hpp"

#include <cmath>
#include <string>

namespace rans {

IdealGas::IdealGas(double gamma, double R, double Pr)
    : gamma_(gamma), R_(R), Pr_(Pr) {
  if (!std::isfinite(gamma_) || !(gamma_ > 1.0)) {
    throw SolverError(ErrCode::InvalidGas, "gas gamma must be finite and > 1", "gamma");
  }
  if (!std::isfinite(R_) || !(R_ > 0.0)) {
    throw SolverError(ErrCode::InvalidGas, "gas R must be finite and > 0", "R");
  }
  if (!std::isfinite(Pr_) || !(Pr_ > 0.0)) {
    throw SolverError(ErrCode::InvalidGas, "gas Pr must be finite and > 0", "Pr");
  }
}

Primitive IdealGas::to_primitive(const Conservative& u, long long cell) const {
  validate_conservative_raw(u, cell);

  const double inv_rho = 1.0 / u.rho;
  const double vx = u.rho_u * inv_rho;
  const double vy = u.rho_v * inv_rho;
  const double vz = u.rho_w * inv_rho;
  if (!std::isfinite(vx) || !std::isfinite(vy) || !std::isfinite(vz)) {
    throw SolverError(ErrCode::NonFiniteState,
                      "non-finite velocity after division by density",
                      cell >= 0 ? "cell=" + std::to_string(cell) : "velocity");
  }

  const double ke = 0.5 * (u.rho_u * vx + u.rho_v * vy + u.rho_w * vz);
  const double p = (gamma_ - 1.0) * (u.rho_E - ke);
  if (!std::isfinite(p)) {
    throw SolverError(ErrCode::NonFiniteState, "non-finite pressure",
                      cell >= 0 ? "cell=" + std::to_string(cell) : "p");
  }
  if (!(p > 0.0)) {
    throw SolverError(ErrCode::NonPositiveState, "pressure must be positive",
                      cell >= 0 ? "cell=" + std::to_string(cell) : "p");
  }

  const double T = p * inv_rho / R_;
  const double a = std::sqrt(gamma_ * p * inv_rho);
  if (!std::isfinite(T) || !std::isfinite(a)) {
    throw SolverError(ErrCode::NonFiniteState,
                      "non-finite temperature or sound speed",
                      cell >= 0 ? "cell=" + std::to_string(cell) : "T/a");
  }
  if (!(T > 0.0) || !(a > 0.0)) {
    throw SolverError(ErrCode::NonPositiveState,
                      "temperature and sound speed must be positive",
                      cell >= 0 ? "cell=" + std::to_string(cell) : "T/a");
  }

  return Primitive{u.rho, vx, vy, vz, p, T, a};
}

Conservative IdealGas::to_conservative(const Primitive& w, long long cell) const {
  validate_primitive(w, cell);

  const double ke = 0.5 * (w.u * w.u + w.v * w.v + w.w * w.w);
  const double rho_E = w.p / (gamma_ - 1.0) + w.rho * ke;
  Conservative out{w.rho, w.rho * w.u, w.rho * w.v, w.rho * w.w, rho_E};
  if (!std::isfinite(out.rho_u) || !std::isfinite(out.rho_v) ||
      !std::isfinite(out.rho_w) || !std::isfinite(out.rho_E)) {
    throw SolverError(ErrCode::NonFiniteState,
                      "non-finite conservative state from primitive conversion",
                      cell >= 0 ? "cell=" + std::to_string(cell) : "state");
  }
  return out;
}

void IdealGas::to_primitive_batch(std::span<const Conservative> states,
                                    std::vector<Primitive>& out) const {
  out.resize(states.size());
  for (std::size_t i = 0; i < states.size(); ++i) {
    out[i] = to_primitive(states[i], static_cast<long long>(i));
  }
}

}  // namespace rans
