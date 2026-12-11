#pragma once
// ============================================================================
// ① 役割 (Role):
//    非定常 URANS の Dual-Time Stepping (BDF1 / BDF2, 可変 Δt 対応) に用いる
//    共通データ構造と時間差分係数計算ヘルパ（CPU / GPU 共通）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - enum class rans::UnsteadyScheme { Bdf1 = 1, Bdf2 = 2 }
//    - struct rans::DualTimeCoeffs:
//        R*(U^{n+1}) = (V_c / dt_phys) * (a0 q^{n+1} + a1 q^n + a2 q^{n-1}) + R(U^{n+1}) = 0
//        可変 Δt (r = dt_curr / dt_prev):
//          a0 = (1 + 2r)/(1 + r), a1 = -(1 + r), a2 = r^2/(1 + r)
//        等間隔 (r = 1): a0 = 3/2, a1 = -2, a2 = 1/2
//    - struct rans::DualTimeState: CPU 連成 JFNK へ渡す履歴状態ビュー
//    - struct rans::UnsteadyConfig: 物理時間ステップ制御パラメータ
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §5, §6.2
// ============================================================================
#include <span>
#include <vector>

#include "rans/core/state.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans {

enum class UnsteadyScheme : int {
  Bdf1 = 1,
  Bdf2 = 2,
};

struct DualTimeCoeffs {
  double alpha0 = 0.0;
  double alpha1 = 0.0;
  double alpha2 = 0.0;
  double dt_phys = 0.0;

  bool active() const { return alpha0 > 0.0 && dt_phys > 0.0; }
  double diag_coeff() const { return active() ? (alpha0 / dt_phys) : 0.0; }
};

inline DualTimeCoeffs compute_bdf_coeffs(UnsteadyScheme scheme, double dt_curr,
                                         double dt_prev = 0.0) {
  DualTimeCoeffs c{};
  if (!(dt_curr > 0.0)) return c;
  c.dt_phys = dt_curr;
  if (scheme == UnsteadyScheme::Bdf1 || !(dt_prev > 0.0)) {
    c.alpha0 = 1.0;
    c.alpha1 = -1.0;
    c.alpha2 = 0.0;
  } else {
    const double r = dt_curr / dt_prev;
    c.alpha0 = (1.0 + 2.0 * r) / (1.0 + r);
    c.alpha1 = -(1.0 + r);
    c.alpha2 = (r * r) / (1.0 + r);
  }
  return c;
}

struct DualTimeState {
  DualTimeCoeffs coeffs{};
  // true for density-weighted turbulence equations (SST: d(rho*phi)/dt),
  // false for kinematic turbulence equations (SA / SA-neg: d(nu_tilde)/dt).
  bool turb_density_weighted = false;
  const StateField* u_n = nullptr;
  const TurbField* turb_n = nullptr;
  const StateField* u_nm1 = nullptr;
  const TurbField* turb_nm1 = nullptr;
};

struct UnsteadyConfig {
  UnsteadyScheme scheme = UnsteadyScheme::Bdf2;
  double dt_phys = 1.0e-3;
  int num_steps = 100;
  double inner_rel_tol = 1.0e-3;
  double inner_abs_tol = 1.0e-9;
  int max_inner_steps = 25;
  bool extrapolate_init = true;
};

inline void compute_dual_time_history_aos(int nv, std::span<const double> cell_vol,
                                          const DualTimeCoeffs& coeffs,
                                          bool turb_density_weighted,
                                          std::span<const double> u_n,
                                          std::span<const double> u_nm1,
                                          std::vector<double>& hist_src_out) {
  const std::size_t nc = cell_vol.size();
  const std::size_t n_dof = nc * static_cast<std::size_t>(nv);
  hist_src_out.assign(n_dof, 0.0);
  const double inv_dt = 1.0 / coeffs.dt_phys;
  const bool has_nm1 = (coeffs.alpha2 != 0.0 && u_nm1.size() == n_dof);
  for (std::size_t c = 0; c < nc; ++c) {
    const std::size_t b = c * static_cast<std::size_t>(nv);
    const double fac = cell_vol[c] * inv_dt;
    const double rho_n = u_n[b];
    const double rho_nm1 = has_nm1 ? u_nm1[b] : 0.0;
    for (int m = 0; m < nv; ++m) {
      const double wn = (m >= 5 && turb_density_weighted) ? rho_n : 1.0;
      const double wnm1 = (m >= 5 && turb_density_weighted) ? rho_nm1 : 1.0;
      const double qn = wn * u_n[b + static_cast<std::size_t>(m)];
      const double qnm1 = has_nm1 ? (wnm1 * u_nm1[b + static_cast<std::size_t>(m)]) : 0.0;
      hist_src_out[b + static_cast<std::size_t>(m)] =
          fac * (coeffs.alpha1 * qn + coeffs.alpha2 * qnm1);
    }
  }
}

inline void add_dual_time_residual_aos(int nv, std::span<const double> cell_vol,
                                       double alpha0_over_dt, bool turb_density_weighted,
                                       std::span<const double> u,
                                       std::span<const double> hist_src,
                                       std::span<double> r_io) {
  const std::size_t nc = cell_vol.size();
  for (std::size_t c = 0; c < nc; ++c) {
    const std::size_t b = c * static_cast<std::size_t>(nv);
    const double fac0 = cell_vol[c] * alpha0_over_dt;
    const double rho_c = u[b];
    for (int m = 0; m < nv; ++m) {
      const double w0 = (m >= 5 && turb_density_weighted) ? rho_c : 1.0;
      r_io[b + static_cast<std::size_t>(m)] +=
          fac0 * (w0 * u[b + static_cast<std::size_t>(m)]) +
          hist_src[b + static_cast<std::size_t>(m)];
    }
  }
}

}  // namespace rans
