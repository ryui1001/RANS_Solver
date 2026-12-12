#pragma once
// ============================================================================
// ① 役割 (Role):
//    CPU / GPU 共通（RANS_HD）の全 y+ 対応 Spalding 壁関数および Kader-Jayatilleke
//    熱壁関数を提供する。粘性底層 (y+ -> 0) から対数層 (y+ ~ 30-300+) まで
//    連続・滑らかに有効壁面粘性 mu_w_eff および有効熱伝導率 kappa_w_eff を評価する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::WallFunctionResult
//    - rans::evaluate_spalding_wall_function():
//        y+ = u+ + exp(-kappa*B)*(exp(kappa*u+) - 1 - kappa*u+ - (kappa*u+)^2/2 - (kappa*u+)^3/6)
//        mu_w_eff = mu_mol * (y+ / u+),  kappa_w_eff = (mu_mol * cp / Pr) * (Pr * y+ / T+)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3.4, docs/roadmap.md Stage 9
// ============================================================================
#include <cmath>

#include "rans/cuda/cuda_macros.hpp"

namespace rans {

struct WallFunctionResult {
  double u_tau = 0.0;
  double y_plus = 0.0;
  double u_plus = 0.0;
  double mu_w_eff = 0.0;
  double kappa_w_eff = 0.0;
};

RANS_HD inline WallFunctionResult evaluate_spalding_wall_function(
    double rho, double mu_mol, double cp, double Pr, double u_tan, double d_wall,
    double kappa = 0.41, double B = 5.0, double Pr_t = 0.9) {
  WallFunctionResult res{};
  const double mu_safe = (mu_mol > 1.0e-30) ? mu_mol : 1.0e-30;
  const double kappa_mol = mu_safe * cp / ((Pr > 1.0e-12) ? Pr : 0.72);
  res.mu_w_eff = mu_safe;
  res.kappa_w_eff = kappa_mol;

  if (!(rho > 0.0) || !(d_wall > 0.0) || !(u_tan > 1.0e-15)) {
    return res;
  }

  const double Re_y = rho * u_tan * d_wall / mu_safe;
  if (Re_y <= 1.0e-12) {
    res.u_tau = sqrt(mu_safe * u_tan / (rho * d_wall));
    res.y_plus = sqrt(Re_y);
    res.u_plus = res.y_plus;
    return res;
  }

  // Spalding constant E_inv = exp(-kappa * B)
  const double E_inv = exp(-kappa * B);

  // Smooth initial guess for u+: exact in viscous sublayer, log-law for high Re_y
  double up = (Re_y < 100.0) ? sqrt(Re_y) : (log(Re_y * 0.1) / kappa + B);
  if (up < 1.0e-6) up = sqrt(Re_y);

  // Solve g(u+) = u+ * y+(u+) - Re_y = 0 via safeguarded Newton-Raphson
  for (int it = 0; it < 12; ++it) {
    const double kup = kappa * up;
    // Clamp exponent argument to avoid overflow during intermediate Newton steps
    const double kup_c = (kup < 40.0) ? kup : 40.0;
    const double ek = exp(kup_c);
    const double poly = ek - 1.0 - kup_c - 0.5 * kup_c * kup_c - (1.0 / 6.0) * kup_c * kup_c * kup_c;
    const double yp = up + E_inv * poly;
    const double dyp_dup = 1.0 + kappa * E_inv * (ek - 1.0 - kup_c - 0.5 * kup_c * kup_c);
    const double g = up * yp - Re_y;
    const double dg = yp + up * dyp_dup;
    const double step = g / ((dg > 1.0e-30) ? dg : 1.0e-30);
    double up_new = up - step;
    if (up_new <= 0.1 * up) up_new = 0.5 * up;
    if (up_new > 2.0 * up + 5.0) up_new = 2.0 * up + 5.0;
    const double rel = fabs(up_new - up) / (up + 1.0e-30);
    up = up_new;
    if (rel < 1.0e-12) break;
  }

  const double u_tau = u_tan / up;
  const double yp = rho * u_tau * d_wall / mu_safe;
  const double mu_ratio = yp / up;

  res.u_tau = u_tau;
  res.y_plus = yp;
  res.u_plus = up;
  res.mu_w_eff = mu_safe * ((mu_ratio > 1.0) ? mu_ratio : 1.0);

  // Kader + Jayatilleke thermal wall function (exact laminar limit as y+ -> 0)
  const double pr_ratio = Pr / Pr_t;
  const double P_jay = 9.24 * (pow(pr_ratio, 0.75) - 1.0) *
                       (1.0 + 0.28 * exp(-0.007 * pr_ratio));
  const double T_log = Pr_t * (up + P_jay);
  const double pr_yp = Pr * yp;
  const double gamma_k = (0.01 * pow(pr_yp, 4.0)) / (1.0 + 5.0 * Pr * Pr * Pr * yp);
  const double T_plus = pr_yp * exp(-gamma_k) +
                        ((T_log > 1.0e-12) ? T_log : pr_yp) * exp(-1.0 / (gamma_k + 1.0e-30));
  const double k_ratio = (T_plus > 1.0e-30) ? (pr_yp / T_plus) : 1.0;
  res.kappa_w_eff = kappa_mol * ((k_ratio > 1.0) ? k_ratio : 1.0);
  return res;
}

}  // namespace rans
