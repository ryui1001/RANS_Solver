// ============================================================================
// ① 役割 (Role):
//    NS + k-ω SST（Menter 1994 SSTm）連成系の MMS 検証ドライバ（7.2）。
//    μ_t / κ_t フィードバックと k・ω 2 変数輸送の空間収束次数 p_obs を
//    3 格子系列（32² / 64² / 128²）で実測し、JSON へ報告する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - 多項式製造解: ψ = α(x³+y³) + βx²y² + c_x x + c_y y（∇·u=0、u,v 符号反転）、
//      ρ, T は 2 次多項式、p = ρRT、k = k0 + k1 x + k2 y + k3(x²+y²)、
//      ω = w0 + w1 x + w2 y + w3(x²+y²)。a_1 ω > Ω を全域で満たす係数を選び
//      μ_t = ρ k / ω が C^∞ 滑らかかつ μ_t/μ_mol ∈ [25, 45] となるように構成。
//    - 源項: NS 源 S_NS = ∇·F_inv − ∇·F_visc、SST 源
//      S_k = ∇·(ρuk) − ∇·(Γ_k ∇k) + Λ_k k − s_k、
//      S_ω = ∇·(ρuω) − ∇·(Γ_ω ∇ω) + Λ_ω ω − s_ω
//      を 4×4 Gauss 積分でセルごとに 1 回事前計算する。
//    - 境界条件: 平均流はテスト局所 MmsDirichletBc、k/ω は ShiftDirichletBc +
//      ExactInflowMultiReconstructor（製品コード不変）。
//    - 判定: criteria 未設定のため verdict = "report_only"（pass にしない）。
// ③ 対応する設計書セクション (Design Reference):
//    - openspec/changes/s6-turbulence-2d/tasks.md 7.2
//    - docs/superpowers/specs/2026-11-25-s6-5b-coupled-mms-design.md
// ============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/flux/slau_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/solver/coupled_solver.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/source_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/integrator_factory.hpp"
#include "rans/turb/scalar_reconstructor.hpp"
#include "rans/turb/scalar_slope_limiter.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/sst_model.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

namespace {

using namespace rans;

constexpr double kL = 1.0;
constexpr double kGammaGas = 1.4;
constexpr double kGasR = 1.0;
constexpr double kPr = 0.72;
constexpr double kMuMol = 0.004;

// 流線関数 ψ（SA 連成 MMS と同形）
constexpr double kPsiAlpha = 0.15;
constexpr double kPsiBeta = 0.12;
constexpr double kPsiCx = -0.25;
constexpr double kPsiCy = -0.25;

// 密度・温度（SA 連成 MMS と同形）
constexpr double kRho0 = 1.0;
constexpr double kR1 = 0.08, kR2 = 0.06, kR3 = 0.04, kR4 = 0.03, kR5 = 0.04;
constexpr double kT0 = 1.0;
constexpr double kT1 = 0.10, kT2 = 0.08, kT3 = 0.04, kT4 = 0.03, kT5 = 0.05;

// k, ω（xy 交差項なし。a_1 ω ≥ 2.48 > Ω_max = 2.28 により μ_t = ρk/ω が C^∞）
constexpr double kK0 = 0.80, kK1 = 0.20, kK2 = 0.15, kK3 = 0.08;
constexpr double kW0 = 8.00, kW1 = 1.00, kW2 = 0.80, kW3 = 0.30;

double wall_exact(double x, double y) {
  return 0.5 + 0.1 * (1.0 + std::sin(M_PI * x / kL) * std::cos(M_PI * y / kL));
}

double k_exact(double x, double y) {
  return kK0 + kK1 * x + kK2 * y + kK3 * (x * x + y * y);
}

double w_exact(double x, double y) {
  return kW0 + kW1 * x + kW2 * y + kW3 * (x * x + y * y);
}

Flux5 add_f5(const Flux5& a, const Flux5& b) {
  return {a.mass + b.mass, a.mx + b.mx, a.my + b.my, a.mz + b.mz, a.energy + b.energy};
}
Flux5 sub_f5(const Flux5& a, const Flux5& b) {
  return {a.mass - b.mass, a.mx - b.mx, a.my - b.my, a.mz - b.mz, a.energy - b.energy};
}
Flux5 scale_f5(const Flux5& a, double s) {
  return {a.mass * s, a.mx * s, a.my * s, a.mz * s, a.energy * s};
}

struct ExactPoint {
  double rho = 0.0, u = 0.0, v = 0.0, T = 0.0, p = 0.0, E = 0.0;
  double k = 0.0, w = 0.0, nu = 0.0;
  double ux = 0.0, uy = 0.0, vx = 0.0, vy = 0.0, omega_vort = 0.0;
  double k_x = 0.0, k_y = 0.0, w_x = 0.0, w_y = 0.0;
  double f1 = 0.0, f2 = 0.0, mu_t = 0.0, mu_eff = 0.0, kappa_eff = 0.0;
  double gamma_k = 0.0, gamma_w = 0.0;
  Flux5 s_ns{};
  double conv_k = 0.0, conv_w = 0.0;
};

ExactPoint eval_exact_base(double x, double y, const IdealGas& gas) {
  ExactPoint e;
  e.u = kPsiCy + 3.0 * kPsiAlpha * y * y + 2.0 * kPsiBeta * x * x * y;
  e.v = -(kPsiCx + 3.0 * kPsiAlpha * x * x + 2.0 * kPsiBeta * x * y * y);
  e.ux = 4.0 * kPsiBeta * x * y;
  e.uy = 6.0 * kPsiAlpha * y + 2.0 * kPsiBeta * x * x;
  e.vx = -(6.0 * kPsiAlpha * x + 2.0 * kPsiBeta * y * y);
  e.vy = -4.0 * kPsiBeta * x * y;
  const double uxx = 4.0 * kPsiBeta * y;
  const double uxy = 4.0 * kPsiBeta * x;
  const double uyy = 6.0 * kPsiAlpha;
  const double vxx = -6.0 * kPsiAlpha;
  const double vxy = -4.0 * kPsiBeta * y;
  const double vyy = -4.0 * kPsiBeta * x;
  const double div = e.ux + e.vy;
  const double div_x = uxx + vxy;
  const double div_y = uxy + vyy;
  e.omega_vort = std::fabs(e.vx - e.uy);

  e.rho = kRho0 * (1.0 + kR1 * x + kR2 * y + kR3 * x * x + kR4 * x * y + kR5 * y * y);
  const double rho_x = kRho0 * (kR1 + 2.0 * kR3 * x + kR4 * y);
  const double rho_y = kRho0 * (kR2 + kR4 * x + 2.0 * kR5 * y);

  e.T = kT0 + kT1 * x + kT2 * y + kT3 * x * x + kT4 * x * y + kT5 * y * y;
  const double T_x = kT1 + 2.0 * kT3 * x + kT4 * y;
  const double T_y = kT2 + kT4 * x + 2.0 * kT5 * y;
  const double T_xx = 2.0 * kT3;
  const double T_yy = 2.0 * kT5;

  const double R = gas.R();
  const double gm1 = gas.gamma() - 1.0;
  e.p = e.rho * R * e.T;
  const double p_x = R * (rho_x * e.T + e.rho * T_x);
  const double p_y = R * (rho_y * e.T + e.rho * T_y);

  const double q2 = e.u * e.u + e.v * e.v;
  e.E = e.p / gm1 + 0.5 * e.rho * q2;
  const double E_x = p_x / gm1 + 0.5 * rho_x * q2 + e.rho * (e.u * e.ux + e.v * e.vx);
  const double E_y = p_y / gm1 + 0.5 * rho_y * q2 + e.rho * (e.u * e.uy + e.v * e.vy);

  const double div_mass = rho_x * e.u + rho_y * e.v + e.rho * div;
  const double div_momx = div_mass * e.u + e.rho * (e.u * e.ux + e.v * e.uy) + p_x;
  const double div_momy = div_mass * e.v + e.rho * (e.u * e.vx + e.v * e.vy) + p_y;
  const double div_E = (E_x + p_x) * e.u + (E_y + p_y) * e.v + (e.E + e.p) * div;

  e.k = k_exact(x, y);
  e.w = w_exact(x, y);
  e.k_x = kK1 + 2.0 * kK3 * x;
  e.k_y = kK2 + 2.0 * kK3 * y;
  e.w_x = kW1 + 2.0 * kW3 * x;
  e.w_y = kW2 + 2.0 * kW3 * y;
  e.nu = kMuMol / e.rho;

  const double d = wall_exact(x, y);
  e.f1 = SstModel::blending_f1(e.k, e.w, d, e.nu, e.rho, e.k_x * e.w_x + e.k_y * e.w_y);
  e.f2 = SstModel::blending_f2(e.k, e.w, d, e.nu);
  // a_1 ω > Ω F_2 が全域で成り立つため μ_t = ρ k / ω（厳密解析微分）
  e.mu_t = SstModel::eddy_viscosity(e.rho, e.k, e.w, e.omega_vort, e.f2);
  const double mu_t_x = ((rho_x * e.k + e.rho * e.k_x) * e.w - e.rho * e.k * e.w_x) / (e.w * e.w);
  const double mu_t_y = ((rho_y * e.k + e.rho * e.k_y) * e.w - e.rho * e.k * e.w_y) / (e.w * e.w);

  e.mu_eff = kMuMol + e.mu_t;
  const double cp = gas.cp();
  const double kappa_mol = cp * kMuMol / gas.Pr();
  const double cp_over_prt = cp / SstModel::kPrT;
  e.kappa_eff = kappa_mol + cp_over_prt * e.mu_t;
  const double kappa_eff_x = cp_over_prt * mu_t_x;
  const double kappa_eff_y = cp_over_prt * mu_t_y;

  const double sigma_k = SstModel::blend(e.f1, SstModel::kSigmaK1, SstModel::kSigmaK2);
  const double sigma_w = SstModel::blend(e.f1, SstModel::kSigmaW1, SstModel::kSigmaW2);
  e.gamma_k = kMuMol + sigma_k * e.mu_t;
  e.gamma_w = kMuMol + sigma_w * e.mu_t;

  const double sxx = 2.0 * e.ux - (2.0 / 3.0) * div;
  const double syy = 2.0 * e.vy - (2.0 / 3.0) * div;
  const double sxy = e.uy + e.vx;
  const double sxx_x = 2.0 * uxx - (2.0 / 3.0) * div_x;
  const double syy_y = 2.0 * vyy - (2.0 / 3.0) * div_y;
  const double sxy_x = uxy + vxx;
  const double sxy_y = uyy + vxy;

  const double tau_xx = e.mu_eff * sxx;
  const double tau_yy = e.mu_eff * syy;
  const double tau_xy = e.mu_eff * sxy;
  const double div_tau_x = (mu_t_x * sxx + e.mu_eff * sxx_x) + (mu_t_y * sxy + e.mu_eff * sxy_y);
  const double div_tau_y = (mu_t_x * sxy + e.mu_eff * sxy_x) + (mu_t_y * syy + e.mu_eff * syy_y);
  const double div_q = kappa_eff_x * T_x + kappa_eff_y * T_y + e.kappa_eff * (T_xx + T_yy);
  const double div_work =
      e.u * div_tau_x + e.v * div_tau_y + tau_xx * e.ux + tau_xy * (e.uy + e.vx) + tau_yy * e.vy;

  e.s_ns = Flux5{div_mass, div_momx - div_tau_x, div_momy - div_tau_y, 0.0,
                 div_E - (div_q + div_work)};
  e.conv_k = div_mass * e.k + e.rho * (e.u * e.k_x + e.v * e.k_y);
  e.conv_w = div_mass * e.w + e.rho * (e.u * e.w_x + e.v * e.w_y);
  return e;
}

// ∇·(Γ_s ∇φ_s) = Γ_s ∇²φ_s + ∇Γ_s · ∇φ_s（∇Γ_s は 4 次中心差分で O(1e-13) 精度）
void eval_sst_diff(double x, double y, const IdealGas& gas, double& diff_k, double& diff_w) {
  const ExactPoint p0 = eval_exact_base(x, y, gas);
  constexpr double h = 1.0e-4;
  const ExactPoint px1 = eval_exact_base(x + h, y, gas);
  const ExactPoint mx1 = eval_exact_base(x - h, y, gas);
  const ExactPoint px2 = eval_exact_base(x + 2.0 * h, y, gas);
  const ExactPoint mx2 = eval_exact_base(x - 2.0 * h, y, gas);
  const ExactPoint py1 = eval_exact_base(x, y + h, gas);
  const ExactPoint my1 = eval_exact_base(x, y - h, gas);
  const ExactPoint py2 = eval_exact_base(x, y + 2.0 * h, gas);
  const ExactPoint my2 = eval_exact_base(x, y - 2.0 * h, gas);
  auto d4 = [&](double m2, double m1, double p1, double p2) {
    return (-p2 + 8.0 * p1 - 8.0 * m1 + m2) / (12.0 * h);
  };
  const double gk_x = d4(mx2.gamma_k, mx1.gamma_k, px1.gamma_k, px2.gamma_k);
  const double gk_y = d4(my2.gamma_k, my1.gamma_k, py1.gamma_k, py2.gamma_k);
  const double gw_x = d4(mx2.gamma_w, mx1.gamma_w, px1.gamma_w, px2.gamma_w);
  const double gw_y = d4(my2.gamma_w, my1.gamma_w, py1.gamma_w, py2.gamma_w);
  diff_k = p0.gamma_k * (4.0 * kK3) + gk_x * p0.k_x + gk_y * p0.k_y;
  diff_w = p0.gamma_w * (4.0 * kW3) + gw_x * p0.w_x + gw_y * p0.w_y;
}

double verify_analytic_source_fd(const IdealGas& gas) {
  const double x = 0.37, y = 0.61, h = 1.0e-6;
  const ExactPoint p0 = eval_exact_base(x, y, gas);
  auto inv_x = [&](double xx, double yy) -> Flux5 {
    const ExactPoint e = eval_exact_base(xx, yy, gas);
    return {e.rho * e.u, e.rho * e.u * e.u + e.p, e.rho * e.u * e.v, 0.0, e.u * (e.E + e.p)};
  };
  auto inv_y = [&](double xx, double yy) -> Flux5 {
    const ExactPoint e = eval_exact_base(xx, yy, gas);
    return {e.rho * e.v, e.rho * e.u * e.v, e.rho * e.v * e.v + e.p, 0.0, e.v * (e.E + e.p)};
  };
  auto visc_x = [&](double xx, double yy) -> Flux5 {
    const ExactPoint e = eval_exact_base(xx, yy, gas);
    const double T_x = kT1 + 2.0 * kT3 * xx + kT4 * yy;
    const double tau_xx = e.mu_eff * (2.0 * e.ux - (2.0 / 3.0) * (e.ux + e.vy));
    const double tau_xy = e.mu_eff * (e.uy + e.vx);
    return {0.0, tau_xx, tau_xy, 0.0, e.kappa_eff * T_x + tau_xx * e.u + tau_xy * e.v};
  };
  auto visc_y = [&](double xx, double yy) -> Flux5 {
    const ExactPoint e = eval_exact_base(xx, yy, gas);
    const double T_y = kT2 + kT4 * xx + 2.0 * kT5 * yy;
    const double tau_xy = e.mu_eff * (e.uy + e.vx);
    const double tau_yy = e.mu_eff * (2.0 * e.vy - (2.0 / 3.0) * (e.ux + e.vy));
    return {0.0, tau_xy, tau_yy, 0.0, e.kappa_eff * T_y + tau_xy * e.u + tau_yy * e.v};
  };
  const Flux5 fd = add_f5(
      scale_f5(sub_f5(sub_f5(inv_x(x + h, y), visc_x(x + h, y)),
                      sub_f5(inv_x(x - h, y), visc_x(x - h, y))),
               0.5 / h),
      scale_f5(sub_f5(sub_f5(inv_y(x, y + h), visc_y(x, y + h)),
                      sub_f5(inv_y(x, y - h), visc_y(x, y - h))),
               0.5 / h));
  const double fa[5] = {fd.mass, fd.mx, fd.my, fd.mz, fd.energy};
  const double aa[5] = {p0.s_ns.mass, p0.s_ns.mx, p0.s_ns.my, p0.s_ns.mz, p0.s_ns.energy};
  double err = 0.0;
  for (int i = 0; i < 5; ++i) {
    err = std::max(err, std::fabs(fa[i] - aa[i]) / std::max(1.0, std::fabs(aa[i])));
  }
  double dk = 0.0, dw = 0.0;
  eval_sst_diff(x, y, gas, dk, dw);
  auto kf_x = [&](double xx, double yy) {
    const ExactPoint e = eval_exact_base(xx, yy, gas);
    return e.rho * e.u * e.k - e.gamma_k * e.k_x;
  };
  auto kf_y = [&](double xx, double yy) {
    const ExactPoint e = eval_exact_base(xx, yy, gas);
    return e.rho * e.v * e.k - e.gamma_k * e.k_y;
  };
  const double k_fd = (kf_x(x + h, y) - kf_x(x - h, y) + kf_y(x, y + h) - kf_y(x, y - h)) *
                      (0.5 / h);
  err = std::max(err, std::fabs(k_fd - (p0.conv_k - dk)) /
                          std::max(1.0, std::fabs(p0.conv_k - dk)));
  auto wf_x = [&](double xx, double yy) {
    const ExactPoint e = eval_exact_base(xx, yy, gas);
    return e.rho * e.u * e.w - e.gamma_w * e.w_x;
  };
  auto wf_y = [&](double xx, double yy) {
    const ExactPoint e = eval_exact_base(xx, yy, gas);
    return e.rho * e.v * e.w - e.gamma_w * e.w_y;
  };
  const double w_fd = (wf_x(x + h, y) - wf_x(x - h, y) + wf_y(x, y + h) - wf_y(x, y - h)) *
                      (0.5 / h);
  err = std::max(err, std::fabs(w_fd - (p0.conv_w - dw)) /
                          std::max(1.0, std::fabs(p0.conv_w - dw)));
  return err;
}

template <class F>
double gauss4_2d_scalar(F f, double cx, double cy, double hx, double hy) {
  static constexpr double xg[4] = {-0.8611363115940526, -0.3399810435848563,
                                    0.3399810435848563, 0.8611363115940526};
  static constexpr double wg[4] = {0.3478548451374538, 0.6521451548625461,
                                    0.6521451548625461, 0.3478548451374538};
  double sum = 0.0;
  for (int i = 0; i < 4; ++i) {
    for (int j = 0; j < 4; ++j) {
      sum += f(cx + 0.5 * hx * xg[i], cy + 0.5 * hy * xg[j]) * (wg[i] * wg[j]);
    }
  }
  return sum * 0.25;
}

template <class F>
Flux5 gauss4_2d_f5(F f, double cx, double cy, double hx, double hy) {
  static constexpr double xg[4] = {-0.8611363115940526, -0.3399810435848563,
                                    0.3399810435848563, 0.8611363115940526};
  static constexpr double wg[4] = {0.3478548451374538, 0.6521451548625461,
                                    0.6521451548625461, 0.3478548451374538};
  Flux5 sum{};
  for (int i = 0; i < 4; ++i) {
    for (int j = 0; j < 4; ++j) {
      sum = add_f5(sum, scale_f5(f(cx + 0.5 * hx * xg[i], cy + 0.5 * hy * xg[j]),
                                 wg[i] * wg[j]));
    }
  }
  return scale_f5(sum, 0.25);
}

class MmsDirichletBc final : public BoundaryCondition {
 public:
  void apply_inviscid(const Mesh& mesh, const BoundaryPatch& patch, const IdealGas& gas,
                      const InviscidFlux& flux, std::span<const Primitive> prim,
                      const StateField& states, ResidualWorkspace& ws) const override {
    const auto& opp = get_opposite(mesh, patch);
    for (std::size_t pi = 0; pi < patch.face_ids.size(); ++pi) {
      const std::size_t idx = static_cast<std::size_t>(patch.face_ids[pi]);
      const FaceGeom& f = mesh.faces[idx];
      const std::size_t own = static_cast<std::size_t>(f.owner);
      const ExactPoint ex = eval_exact_base(f.centroid[0], f.centroid[1], gas);
      const Primitive fw{ex.rho, ex.u, ex.v, 0.0, ex.p, ex.T,
                         std::sqrt(gas.gamma() * ex.p / ex.rho)};
      const Conservative fu = gas.to_conservative(fw);
      Conservative qL = states[own];
      if (opp[pi] >= 0) {
        const Primitive& w1 = prim[own];
        const Primitive& w2 = prim[static_cast<std::size_t>(opp[pi])];
        double rho, u, v, w, p;
        if (opp2_[pi] >= 0) {
          const Primitive& w3 = prim[static_cast<std::size_t>(opp2_[pi])];
          constexpr double c1 = 11.0 / 6.0;
          constexpr double c2 = -7.0 / 6.0;
          constexpr double c3 = 1.0 / 3.0;
          rho = c1 * w1.rho + c2 * w2.rho + c3 * w3.rho;
          p   = c1 * w1.p   + c2 * w2.p   + c3 * w3.p;
          u   = c1 * w1.u   + c2 * w2.u   + c3 * w3.u;
          v   = c1 * w1.v   + c2 * w2.v   + c3 * w3.v;
          w   = c1 * w1.w   + c2 * w2.w   + c3 * w3.w;
        } else {
          rho = 1.5 * w1.rho - 0.5 * w2.rho;
          p   = 1.5 * w1.p   - 0.5 * w2.p;
          u   = 1.5 * w1.u   - 0.5 * w2.u;
          v   = 1.5 * w1.v   - 0.5 * w2.v;
          w   = 1.5 * w1.w   - 0.5 * w2.w;
        }
        if (rho > 0.0 && p > 0.0) {
          const double T = p / (rho * gas.R());
          qL = gas.to_conservative(Primitive{rho, u, v, w, p, T, std::sqrt(gas.gamma() * p / rho)});
        }
      }
      double spec = 0.0;
      const Flux5 fl = flux.evaluate_single(gas, qL, fu, f.normal, f.area, &spec);
      ws.face_spec_rad[idx] = spec;
      ws.residual[own] += fl;
      ws.boundary_flux += fl;
    }
  }

  void apply_viscous(const Mesh& mesh, const BoundaryPatch& patch, const IdealGas& gas,
                     std::span<const Primitive> prim, std::span<const double> grad_u,
                     std::span<const double> grad_v, std::span<const double> grad_w,
                     std::span<const double> grad_T, std::span<const double>,
                     std::span<const double>, ResidualWorkspace& ws,
                     std::vector<WallMeasure>*) const override {
    const auto& opp = get_opposite(mesh, patch);
    for (std::size_t pi = 0; pi < patch.face_ids.size(); ++pi) {
      const std::size_t idx = static_cast<std::size_t>(patch.face_ids[pi]);
      const FaceGeom& f = mesh.faces[idx];
      const std::size_t own = static_cast<std::size_t>(f.owner);
      const Primitive& w = prim[own];
      const ExactPoint ex = eval_exact_base(f.centroid[0], f.centroid[1], gas);
      const double* n = f.normal;

      double G[4][3];
      for (int k = 0; k < 3; ++k) {
        G[0][k] = grad_u[3 * own + static_cast<std::size_t>(k)];
        G[1][k] = grad_v[3 * own + static_cast<std::size_t>(k)];
        G[2][k] = grad_w[3 * own + static_cast<std::size_t>(k)];
        G[3][k] = grad_T[3 * own + static_cast<std::size_t>(k)];
      }
      const double d1 = f.d_owner;
      double mu = ex.mu_eff;
      double u_f = ex.u;
      double v_f = ex.v;
      double kappa = ex.kappa_eff;
      if (d1 > 0.0) {
        const double tx = -n[1];
        const double ty = n[0];
        const double half_gp = 0.5 * (2.0 * d1) / std::sqrt(3.0);
        const ExactPoint ex_vp = eval_exact_base(f.centroid[0] + half_gp * tx,
                                                 f.centroid[1] + half_gp * ty, gas);
        const ExactPoint ex_vm = eval_exact_base(f.centroid[0] - half_gp * tx,
                                                 f.centroid[1] - half_gp * ty, gas);
        const double phi_o[4] = {w.u, w.v, w.w, w.T};
        const double phi_f[4] = {0.5 * (ex_vp.u + ex_vm.u), 0.5 * (ex_vp.v + ex_vm.v),
                                 0.0, 0.5 * (ex_vp.T + ex_vm.T)};
        mu = 0.5 * (ex_vp.mu_eff + ex_vm.mu_eff);
        u_f = phi_f[0];
        v_f = phi_f[1];
        kappa = 0.5 * (ex_vp.kappa_eff + ex_vm.kappa_eff);
        const long long c2 = opp[pi];
        if (c2 >= 0) {
          const std::size_t u2 = static_cast<std::size_t>(c2);
          const Primitive& w2 = prim[u2];
          const double phi_2[4] = {w2.u, w2.v, w2.w, w2.T};
          const double g2[4][3] = {
              {grad_u[3 * u2], grad_u[3 * u2 + 1], grad_u[3 * u2 + 2]},
              {grad_v[3 * u2], grad_v[3 * u2 + 1], grad_v[3 * u2 + 2]},
              {grad_w[3 * u2], grad_w[3 * u2 + 1], grad_w[3 * u2 + 2]},
              {grad_T[3 * u2], grad_T[3 * u2 + 1], grad_T[3 * u2 + 2]},
          };
          const double h = 2.0 * d1;
          for (int i = 0; i < 4; ++i) {
            const double gn_face = ((8.0 / 3.0) * phi_f[i] - 3.0 * phi_o[i] + (1.0 / 3.0) * phi_2[i]) / h;
            const double gn1 = G[i][0] * n[0] + G[i][1] * n[1] + G[i][2] * n[2];
            const double gn2 = g2[i][0] * n[0] + g2[i][1] * n[1] + g2[i][2] * n[2];
            for (int k = 0; k < 3; ++k) {
              const double gt1 = G[i][k] - gn1 * n[k];
              const double gt2 = g2[i][k] - gn2 * n[k];
              G[i][k] = (1.5 * gt1 - 0.5 * gt2) + gn_face * n[k];
            }
          }
        } else {
          for (int i = 0; i < 4; ++i) {
            const double gn = G[i][0] * n[0] + G[i][1] * n[1] + G[i][2] * n[2];
            const double gn_face = 2.0 * (phi_f[i] - phi_o[i]) / d1 - gn;
            const double corr = gn_face - gn;
            for (int k = 0; k < 3; ++k) G[i][k] += corr * n[k];
          }
        }
      }
      const double div = G[0][0] + G[1][1] + G[2][2];
      double m[3]{};
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
          const double tau_ij =
              mu * (G[i][j] + G[j][i] - (i == j ? (2.0 / 3.0) * div : 0.0));
          m[i] += tau_ij * n[j];
        }
      }
      const double work = u_f * m[0] + v_f * m[1];
      const double qn = -kappa * (G[3][0] * n[0] + G[3][1] * n[1] + G[3][2] * n[2]);
      const Flux5 fv{0.0, -m[0] * f.area, -m[1] * f.area, -m[2] * f.area,
                     -(work - qn) * f.area};
      ws.residual[own] += fv;
      ws.boundary_flux += fv;
    }
  }

 private:
  const std::vector<long long>& get_opposite(const Mesh& mesh, const BoundaryPatch& patch) const {
    if (cached_mesh_ == &mesh && cached_patch_ == patch.name &&
        opp_.size() == patch.face_ids.size()) {
      return opp_;
    }
    cached_mesh_ = &mesh;
    cached_patch_ = patch.name;
    opp_.assign(patch.face_ids.size(), -1);
    opp2_.assign(patch.face_ids.size(), -1);
    std::vector<std::vector<long long>> cell_ifaces(static_cast<std::size_t>(mesh.n_cells));
    for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
      const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
      cell_ifaces[static_cast<std::size_t>(f.owner)].push_back(fi);
      cell_ifaces[static_cast<std::size_t>(f.neighbour)].push_back(fi);
    }
    auto find_inward = [&](long long cell, const double nrm[3]) -> long long {
      double best_dot = 0.0;
      long long best_nb = -1;
      for (long long ifi : cell_ifaces[static_cast<std::size_t>(cell)]) {
        const FaceGeom& inf = mesh.faces[static_cast<std::size_t>(ifi)];
        const double sgn = (inf.owner == cell) ? 1.0 : -1.0;
        const double dot = sgn * (inf.normal[0] * nrm[0] +
                                  inf.normal[1] * nrm[1] +
                                  inf.normal[2] * nrm[2]);
        if (dot < -0.9 && dot < best_dot) {
          best_dot = dot;
          best_nb = (inf.owner == cell) ? inf.neighbour : inf.owner;
        }
      }
      return best_nb;
    };
    for (std::size_t pi = 0; pi < patch.face_ids.size(); ++pi) {
      const FaceGeom& bf = mesh.faces[static_cast<std::size_t>(patch.face_ids[pi])];
      const long long c2 = find_inward(bf.owner, bf.normal);
      opp_[pi] = c2;
      if (c2 >= 0) opp2_[pi] = find_inward(c2, bf.normal);
    }
    return opp_;
  }
  mutable const Mesh* cached_mesh_ = nullptr;
  mutable std::string cached_patch_;
  mutable std::vector<long long> opp_;
  mutable std::vector<long long> opp2_;
};

class ShiftDirichletBc final : public TurbBc {
 public:
  using TurbBc::face_value;
  explicit ShiftDirichletBc(double shift) : shift_(shift) {}
  double face_value(double interior, double) const override { return interior + shift_; }

 private:
  double shift_;
};

class MmsSstSource final : public MultiTransportSource {
 public:
  MmsSstSource(const SstModel& sst, const std::vector<double>& extra_k,
               const std::vector<double>& extra_w)
      : sst_(sst), extra_k_(extra_k), extra_w_(extra_w) {}

  int n_scalars() const override { return 2; }

  void evaluate_cell(const MultiTransportCellContext& ctx,
                     MultiTransportCellResult& out) const override {
    sst_.evaluate_cell(ctx, out);
    const auto idx = static_cast<std::size_t>(ctx.cell);
    out.s_explicit[0] += extra_k_[idx];
    out.s_explicit[1] += extra_w_[idx];
  }

  double clip_floor(int s) const override { return sst_.clip_floor(s); }

 private:
  const SstModel& sst_;
  const std::vector<double>& extra_k_;
  const std::vector<double>& extra_w_;
};

struct VarError {
  double l2 = 0.0;
  double linf = 0.0;
  double l2_interior = 0.0;
  double linf_interior = 0.0;
};

struct LevelResult {
  int n = 0;
  std::size_t cells = 0;
  int outer_iters = 0;
  bool converged = false;
  double mean_res_init = 0.0;
  double mean_res_final = 0.0;
  double turb_res_init = 0.0;
  double turb_res_final = 0.0;
  std::size_t clip_total = 0;
  double wall_seconds = 0.0;
  VarError rho, u, v, T, k, omega;
};

LevelResult run_level(int n, int max_outer, int mean_steps, int turb_steps,
                      double turb_cfl, bool disable_mu_t = false) {
  const auto t0 = std::chrono::steady_clock::now();
  const IdealGas gas(kGammaGas, kGasR, kPr);

  BoxSpec b{.nx = n, .ny = n, .nz = 1, .lx = kL, .ly = kL, .lz = 1.0};
  b.periodic_axes = {false, false, true};
  const Mesh mesh = BoxMeshGenerator(b).build();
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const double hx = kL / static_cast<double>(n);
  const double hy = kL / static_cast<double>(n);

  WallDistanceField dist;
  dist.n_cells = mesh.n_cells;
  dist.distance.resize(nc);
  dist.defined.assign(nc, 1);
  dist.n_undefined = 0;
  dist.d_min = 1e300;
  dist.d_max = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    const double x = mesh.cell_centroid[3 * c];
    const double y = mesh.cell_centroid[3 * c + 1];
    dist.distance[c] = wall_exact(x, y);
    dist.d_min = std::min(dist.d_min, dist.distance[c]);
    dist.d_max = std::max(dist.d_max, dist.distance[c]);
  }

  TurbField turb;
  turb.resize(nc, 2);
  SstModel sst_probe(turb, dist);

  std::vector<Primitive> w_exact_avg(nc);
  std::vector<double> k_exact_avg(nc, 0.0), w_exact_s_avg(nc, 0.0);
  std::vector<Flux5> s_ns_vol(nc);
  std::vector<double> s_k_extra(nc, 0.0), s_w_extra(nc, 0.0);

  for (std::size_t c = 0; c < nc; ++c) {
    const double cx = mesh.cell_centroid[3 * c];
    const double cy = mesh.cell_centroid[3 * c + 1];
    const double vol = mesh.cell_volume[c];

    const Flux5 u_avg = gauss4_2d_f5(
        [&](double x, double y) -> Flux5 {
          const ExactPoint e = eval_exact_base(x, y, gas);
          return {e.rho, e.rho * e.u, e.rho * e.v, 0.0, e.E};
        },
        cx, cy, hx, hy);
    w_exact_avg[c] = gas.to_primitive(
        Conservative{u_avg.mass, u_avg.mx, u_avg.my, u_avg.mz, u_avg.energy},
        static_cast<long long>(c));

    k_exact_avg[c] = gauss4_2d_scalar(k_exact, cx, cy, hx, hy);
    w_exact_s_avg[c] = gauss4_2d_scalar(w_exact, cx, cy, hx, hy);

    const Flux5 s_avg = gauss4_2d_f5(
        [&](double x, double y) -> Flux5 { return eval_exact_base(x, y, gas).s_ns; },
        cx, cy, hx, hy);
    s_ns_vol[c] = scale_f5(s_avg, vol);

    s_k_extra[c] = gauss4_2d_scalar(
        [&](double x, double y) -> double {
          const ExactPoint e = eval_exact_base(x, y, gas);
          double dk = 0.0, dw = 0.0;
          eval_sst_diff(x, y, gas, dk, dw);
          const MultiTransportCellContext ctx{
              .phi = {e.k, e.w},
              .d_wall = wall_exact(x, y),
              .nu = e.nu,
              .mu_mol = kMuMol,
              .rho = e.rho,
              .du_dx = e.ux,
              .du_dy = e.uy,
              .dv_dx = e.vx,
              .dv_dy = e.vy,
              .omega_vort = e.omega_vort,
              .grad_phi0_dot_grad_phi1 = e.k_x * e.w_x + e.k_y * e.w_y,
              .cell = static_cast<long long>(c)};
          MultiTransportCellResult r{};
          sst_probe.evaluate_cell(ctx, r);
          return e.conv_k - dk + r.d_implicit[0] * e.k - r.s_explicit[0];
        },
        cx, cy, hx, hy);

    s_w_extra[c] = gauss4_2d_scalar(
        [&](double x, double y) -> double {
          const ExactPoint e = eval_exact_base(x, y, gas);
          double dk = 0.0, dw = 0.0;
          eval_sst_diff(x, y, gas, dk, dw);
          const MultiTransportCellContext ctx{
              .phi = {e.k, e.w},
              .d_wall = wall_exact(x, y),
              .nu = e.nu,
              .mu_mol = kMuMol,
              .rho = e.rho,
              .du_dx = e.ux,
              .du_dy = e.uy,
              .dv_dx = e.vx,
              .dv_dy = e.vy,
              .omega_vort = e.omega_vort,
              .grad_phi0_dot_grad_phi1 = e.k_x * e.w_x + e.k_y * e.w_y,
              .cell = static_cast<long long>(c)};
          MultiTransportCellResult r{};
          sst_probe.evaluate_cell(ctx, r);
          return e.conv_w - dw + r.d_implicit[1] * e.w - r.s_explicit[1];
        },
        cx, cy, hx, hy);
  }

  StateField states(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    Primitive w = w_exact_avg[c];
    w.rho *= 1.02;
    w.u += 0.02;
    w.v -= 0.02;
    w.T *= 1.02;
    w.p = w.rho * gas.R() * w.T;
    w.a = std::sqrt(gas.gamma() * w.p / w.rho);
    states[c] = gas.to_conservative(w);
    turb.scalar(0)[c] = k_exact_avg[c] + 0.02;
    turb.scalar(1)[c] = w_exact_s_avg[c] + 0.10;
  }

  BoundarySet bcs;
  bcs.add("xmin", std::make_unique<MmsDirichletBc>());
  bcs.add("xmax", std::make_unique<MmsDirichletBc>());
  bcs.add("ymin", std::make_unique<MmsDirichletBc>());
  bcs.add("ymax", std::make_unique<MmsDirichletBc>());

  std::unique_ptr<TurbulenceModel> turb_model;
  if (disable_mu_t) {
    turb_model = std::make_unique<LaminarModel>();
  } else {
    turb_model = std::make_unique<SstModel>(turb, dist);
  }

  auto src_ns = std::make_unique<AnalyticSourceTerm>(
      [&](long long cell, const Conservative&) -> Flux5 {
        return s_ns_vol[static_cast<std::size_t>(cell)];
      });

class BoundaryExtrapGradient final : public GradientEvaluator {
 public:
  explicit BoundaryExtrapGradient(const Mesh& mesh) : lsq_(mesh) {
    const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
    std::vector<std::vector<long long>> cell_ifaces(nc);
    for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
      const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
      cell_ifaces[static_cast<std::size_t>(f.owner)].push_back(fi);
      cell_ifaces[static_cast<std::size_t>(f.neighbour)].push_back(fi);
    }
    auto find_inward = [&](long long cell, const double nrm[3]) -> long long {
      double best_dot = 0.0;
      long long best_nb = -1;
      for (long long ifi : cell_ifaces[static_cast<std::size_t>(cell)]) {
        const FaceGeom& inf = mesh.faces[static_cast<std::size_t>(ifi)];
        const double sgn = (inf.owner == cell) ? 1.0 : -1.0;
        const double dot = sgn * (inf.normal[0] * nrm[0] +
                                  inf.normal[1] * nrm[1] +
                                  inf.normal[2] * nrm[2]);
        if (dot < -0.7 && dot < best_dot) {
          best_dot = dot;
          best_nb = (inf.owner == cell) ? inf.neighbour : inf.owner;
        }
      }
      return best_nb;
    };
    for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(mesh.faces.size()); ++fi) {
      const FaceGeom& bf = mesh.faces[static_cast<std::size_t>(fi)];
      if (bf.neighbour >= 0) continue;
      const long long own = bf.owner;
      const long long c1 = find_inward(own, bf.normal);
      if (c1 < 0) continue;
      const long long c2 = find_inward(c1, bf.normal);
      if (c2 < 0) continue;
      const double* p0 = &mesh.cell_centroid[3 * static_cast<std::size_t>(own)];
      const double* p1 = &mesh.cell_centroid[3 * static_cast<std::size_t>(c1)];
      const double* p2 = &mesh.cell_centroid[3 * static_cast<std::size_t>(c2)];
      const double d01 = std::hypot(p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]);
      const double d12 = std::hypot(p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]);
      if (d01 <= 0.0 || d12 <= 0.0) continue;
      chains_.push_back({own, c1, c2, d01 / d12,
                         {bf.normal[0], bf.normal[1], bf.normal[2]}});
    }
  }

  void compute_gradients(
      const Mesh& mesh, std::span<const Primitive> prim,
      std::vector<double>& grad_u, std::vector<double>& grad_v,
      std::vector<double>& grad_w, std::vector<double>& grad_T) const override {
    lsq_.compute_gradients(mesh, prim, grad_u, grad_v, grad_w, grad_T);
    auto fix_field = [&](std::vector<double>& g) {
      std::vector<double> new_gn(chains_.size());
      for (std::size_t k = 0; k < chains_.size(); ++k) {
        const auto& ch = chains_[k];
        const double* g1 = &g[3 * static_cast<std::size_t>(ch.c1)];
        const double* g2 = &g[3 * static_cast<std::size_t>(ch.c2)];
        const double gn1 = g1[0] * ch.n[0] + g1[1] * ch.n[1] + g1[2] * ch.n[2];
        const double gn2 = g2[0] * ch.n[0] + g2[1] * ch.n[1] + g2[2] * ch.n[2];
        new_gn[k] = gn1 + ch.ratio * (gn1 - gn2);
      }
      for (std::size_t k = 0; k < chains_.size(); ++k) {
        const auto& ch = chains_[k];
        double* g0 = &g[3 * static_cast<std::size_t>(ch.own)];
        const double gn0 = g0[0] * ch.n[0] + g0[1] * ch.n[1] + g0[2] * ch.n[2];
        const double delta = new_gn[k] - gn0;
        g0[0] += delta * ch.n[0];
        g0[1] += delta * ch.n[1];
        g0[2] += delta * ch.n[2];
      }
    };
    fix_field(grad_u);
    fix_field(grad_v);
    fix_field(grad_w);
    fix_field(grad_T);
  }

 private:
  struct Chain {
    long long own = -1;
    long long c1 = -1;
    long long c2 = -1;
    double ratio = 1.0;
    double n[3]{0.0, 0.0, 0.0};
  };
  LeastSquaresGradient lsq_;
  std::vector<Chain> chains_;
};

  EquationSystem eq(
      std::make_unique<InviscidTerm>(
          std::make_unique<MusclReconstructor>(std::make_unique<NoLimiter>(), 0.0, false, true),
          std::make_unique<SlauFlux>()),
      std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                    std::make_unique<ConstantViscosity>(kMuMol),
                                    std::move(turb_model)),
      std::move(src_ns), std::move(bcs), std::make_unique<SteadyLocalTimeTerm>(10.0));
  Solver mean_solver(mesh, gas, std::move(eq), make_time_integrator("newton"));

  auto make_shift_bcs = [&](double c1, double c2, double c3) {
    TurbBcSet set;
    const double cx = c3 * hx * hx / 4.0;
    const double cy = c3 * hy * hy / 4.0;
    set.add("xmin", std::make_unique<ShiftDirichletBc>(-(c1 * hx / 2.0 + c3 * hx * hx / 4.0) + cx));
    set.add("xmax", std::make_unique<ShiftDirichletBc>(c1 * hx / 2.0 + c3 * (kL * hx - hx * hx / 4.0) + cx));
    set.add("ymin", std::make_unique<ShiftDirichletBc>(-(c2 * hy / 2.0 + c3 * hy * hy / 4.0) + cy));
    set.add("ymax", std::make_unique<ShiftDirichletBc>(c2 * hy / 2.0 + c3 * (kL * hy - hy * hy / 4.0) + cy));
    return set;
  };
  TurbBcSet bc_k = make_shift_bcs(kK1, kK2, kK3);
  TurbBcSet bc_w = make_shift_bcs(kW1, kW2, kW3);

  ScalarTransport transport(mesh, gas, dist);
  MmsSstSource mms_sst_src(sst_probe, s_k_extra, s_w_extra);
  transport.set_multi_source(&mms_sst_src);
  transport.set_bc(0, &bc_k);
  transport.set_bc(1, &bc_w);

  const double mean_res_init = mean_solver.evaluate_residual_l2(states);
  std::vector<Primitive> prim_init(nc);
  gas.to_primitive_batch(states, prim_init);
  std::vector<double> mu_mol_vec(nc, kMuMol);
  const auto r0 = transport.residual_l2(turb, prim_init, mu_mol_vec);
  const double turb_res_init = std::hypot(r0[0], r0[1]);

  CoupledSolver coupled(mean_solver, transport);
  OuterControl outer;
  outer.max_outer = max_outer;
  outer.transport_rel_tol = 1e-7;
  outer.transport_steps_per_outer = turb_steps;
  outer.transport_spec.cfl = turb_cfl;

  const CoupledReport rep = coupled.run(
      states, turb, {.max_steps = mean_steps, .residual_tol = 1e-4, .reset_integrator = false},
      outer);

  const double mean_res_final = mean_solver.evaluate_residual_l2(states);
  gas.to_primitive_batch(states, prim_init);
  const auto rf = transport.residual_l2(turb, prim_init, mu_mol_vec);
  const double turb_res_final = std::hypot(rf[0], rf[1]);

  LevelResult res;
  res.n = n;
  res.cells = nc;
  res.outer_iters = rep.outer_iterations;
  res.converged = rep.converged;
  res.mean_res_init = mean_res_init;
  res.mean_res_final = mean_res_final;
  res.turb_res_init = turb_res_init;
  res.turb_res_final = turb_res_final;
  res.clip_total = transport.clip_cells_total();

  auto accum = [&](VarError& ve, double diff, double vol, bool interior) {
    const double ad = std::fabs(diff);
    ve.l2 += vol * ad * ad;
    ve.linf = std::max(ve.linf, ad);
    if (interior) {
      ve.l2_interior += vol * ad * ad;
      ve.linf_interior = std::max(ve.linf_interior, ad);
    }
  };

  double vol_total = 0.0, vol_int = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    const int i = static_cast<int>(c % static_cast<std::size_t>(n));
    const int j = static_cast<int>(c / static_cast<std::size_t>(n));
    const bool interior = (i >= 2 && i + 2 < n && j >= 2 && j + 2 < n);
    const double vol = mesh.cell_volume[c];
    vol_total += vol;
    if (interior) vol_int += vol;
    const Primitive w = gas.to_primitive(states[c], static_cast<long long>(c));
    accum(res.rho, w.rho - w_exact_avg[c].rho, vol, interior);
    accum(res.u, w.u - w_exact_avg[c].u, vol, interior);
    accum(res.v, w.v - w_exact_avg[c].v, vol, interior);
    accum(res.T, w.T - w_exact_avg[c].T, vol, interior);
    accum(res.k, turb.scalar(0)[c] - k_exact_avg[c], vol, interior);
    accum(res.omega, turb.scalar(1)[c] - w_exact_s_avg[c], vol, interior);
  }
  auto finalize = [&](VarError& ve) {
    ve.l2 = std::sqrt(ve.l2 / std::max(vol_total, 1e-300));
    ve.l2_interior = std::sqrt(ve.l2_interior / std::max(vol_int, 1e-300));
  };
  finalize(res.rho);
  finalize(res.u);
  finalize(res.v);
  finalize(res.T);
  finalize(res.k);
  finalize(res.omega);

  res.wall_seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return res;
}

double obs_order(double ec, double ef) {
  if (!(ec > 0.0) || !(ef > 0.0)) return std::numeric_limits<double>::quiet_NaN();
  return std::log2(ec / ef);
}

}  // namespace

int main(int argc, char** argv) {
  bool quick = false;
  bool skip_sens = false;
  std::string json_path;
  int max_outer = 10;
  int mean_steps = 8;
  int turb_steps = 250;
  double turb_cfl = 1000.0;

  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--quick") quick = true;
    else if (arg == "--no-sens") skip_sens = true;
    else if (arg == "--json" && i + 1 < argc) json_path = argv[++i];
    else if (arg == "--max-outer" && i + 1 < argc) max_outer = std::stoi(argv[++i]);
    else if (arg == "--mean-steps" && i + 1 < argc) mean_steps = std::stoi(argv[++i]);
    else if (arg == "--turb-steps" && i + 1 < argc) turb_steps = std::stoi(argv[++i]);
    else if (arg == "--turb-cfl" && i + 1 < argc) turb_cfl = std::stod(argv[++i]);
    else {
      std::cerr << "unknown option: " << arg << "\n";
      return 2;
    }
  }

  const IdealGas gas(kGammaGas, kGasR, kPr);
  const double fd_err = verify_analytic_source_fd(gas);
  std::cout << std::setprecision(6)
            << "sst_coupled_mms: analytic_source_fd_err=" << fd_err << "\n" << std::flush;
  if (!(fd_err < 1e-6)) {
    std::cerr << "FAIL: analytic source mismatch against finite difference\n";
    return 1;
  }

  const std::vector<int> grids = quick ? std::vector<int>{16, 32}
                                       : std::vector<int>{32, 64, 128};
  std::vector<LevelResult> results;
  results.reserve(grids.size());
  for (int n : grids) {
    const int scale = std::max(1, (n / 32) * (n / 32));
    const int n_turb = std::min(turb_steps * scale, 8000);
    const LevelResult r = run_level(n, max_outer, mean_steps, n_turb, turb_cfl, false);
    std::cout << "  N=" << n << " outer=" << r.outer_iters
              << " conv=" << (r.converged ? "true" : "false")
              << " mean_res=" << r.mean_res_init << "->" << r.mean_res_final
              << " turb_res=" << r.turb_res_init << "->" << r.turb_res_final
              << " clip=" << r.clip_total
              << " E_L2(rho,u,v,T,k,w)=(" << r.rho.l2 << "," << r.u.l2 << "," << r.v.l2
              << "," << r.T.l2 << "," << r.k.l2 << "," << r.omega.l2 << ")"
              << " t=" << r.wall_seconds << "s\n" << std::flush;
    results.push_back(r);
  }

  const LevelResult no_mut =
      run_level(grids.front(), max_outer, mean_steps, turb_steps, turb_cfl, true);
  std::cout << "  no_mu_t_check(N=" << grids.front() << "): E_L2(u)=" << no_mut.u.l2
            << " (coupled=" << results.front().u.l2 << ") E_L2(T)=" << no_mut.T.l2
            << " (coupled=" << results.front().T.l2 << ")\n" << std::flush;

  double sens_max = 0.0;
  if (!quick && !skip_sens) {
    const LevelResult d = run_level(grids.front(), max_outer * 2, mean_steps * 2,
                                    turb_steps * 2, turb_cfl, false);
    const auto& a = results[0];
    const auto& b = results[1];
    auto s = [&](double ea, double eb, double ed) {
      return std::fabs(ed - ea) / std::max(1e-300, std::fabs(ea - eb));
    };
    sens_max = std::max({s(a.rho.l2, b.rho.l2, d.rho.l2), s(a.u.l2, b.u.l2, d.u.l2),
                         s(a.v.l2, b.v.l2, d.v.l2), s(a.T.l2, b.T.l2, d.T.l2),
                         s(a.k.l2, b.k.l2, d.k.l2), s(a.omega.l2, b.omega.l2, d.omega.l2)});
    std::cout << "  iter_sensitivity(N=" << grids.front() << "): max_rel_change=" << sens_max
              << " (target <= 0.01)\n";
  }

  for (std::size_t idx = 0; idx + 1 < results.size(); ++idx) {
    const auto& a = results[idx];
    const auto& b = results[idx + 1];
    std::cout << "  p_obs(" << a.n << "->" << b.n << ") L2: "
              << "rho=" << obs_order(a.rho.l2, b.rho.l2)
              << " u=" << obs_order(a.u.l2, b.u.l2)
              << " v=" << obs_order(a.v.l2, b.v.l2)
              << " T=" << obs_order(a.T.l2, b.T.l2)
              << " k=" << obs_order(a.k.l2, b.k.l2)
              << " omega=" << obs_order(a.omega.l2, b.omega.l2) << "\n";
    std::cout << "  p_obs(" << a.n << "->" << b.n << ") L2_int: "
              << "rho=" << obs_order(a.rho.l2_interior, b.rho.l2_interior)
              << " u=" << obs_order(a.u.l2_interior, b.u.l2_interior)
              << " v=" << obs_order(a.v.l2_interior, b.v.l2_interior)
              << " T=" << obs_order(a.T.l2_interior, b.T.l2_interior)
              << " k=" << obs_order(a.k.l2_interior, b.k.l2_interior)
              << " omega=" << obs_order(a.omega.l2_interior, b.omega.l2_interior) << "\n";
  }

  if (!json_path.empty()) {
    std::ofstream os(json_path);
    auto write_ve = [&](const VarError& v) {
      os << "{\"l2\":" << v.l2 << ",\"linf\":" << v.linf
         << ",\"l2_interior\":" << v.l2_interior
         << ",\"linf_interior\":" << v.linf_interior << "}";
    };
    os << std::setprecision(17)
       << "{\n  \"verdict\": \"report_only\",\n"
       << "  \"analytic_source_fd_err\": " << fd_err << ",\n"
       << "  \"iter_sensitivity_max_rel_change\": " << sens_max << ",\n"
       << "  \"no_mu_t_check\": {\"n\":" << no_mut.n
       << ",\"u_l2_no_mut\":" << no_mut.u.l2
       << ",\"u_l2_coupled\":" << results.front().u.l2
       << ",\"T_l2_no_mut\":" << no_mut.T.l2
       << ",\"T_l2_coupled\":" << results.front().T.l2 << "},\n"
       << "  \"levels\": [\n";
    for (std::size_t idx = 0; idx < results.size(); ++idx) {
      const auto& r = results[idx];
      os << "    {\"n\":" << r.n << ",\"cells\":" << r.cells
         << ",\"outer_iters\":" << r.outer_iters
         << ",\"converged\":" << (r.converged ? "true" : "false")
         << ",\"mean_res_init\":" << r.mean_res_init
         << ",\"mean_res_final\":" << r.mean_res_final
         << ",\"turb_res_init\":" << r.turb_res_init
         << ",\"turb_res_final\":" << r.turb_res_final
         << ",\"clip_total\":" << r.clip_total
         << ",\"wall_seconds\":" << r.wall_seconds
         << ",\"rho\":"; write_ve(r.rho);
      os << ",\"u\":"; write_ve(r.u);
      os << ",\"v\":"; write_ve(r.v);
      os << ",\"T\":"; write_ve(r.T);
      os << ",\"k\":"; write_ve(r.k);
      os << ",\"omega\":"; write_ve(r.omega);
      os << "}" << (idx + 1 < results.size() ? "," : "") << "\n";
    }
    os << "  ],\n  \"orders\": [\n";
    for (std::size_t idx = 0; idx + 1 < results.size(); ++idx) {
      const auto& a = results[idx];
      const auto& b = results[idx + 1];
      os << "    {\"pair\":\"" << a.n << "->" << b.n << "\""
         << ",\"p_l2\":{\"rho\":" << obs_order(a.rho.l2, b.rho.l2)
         << ",\"u\":" << obs_order(a.u.l2, b.u.l2)
         << ",\"v\":" << obs_order(a.v.l2, b.v.l2)
         << ",\"T\":" << obs_order(a.T.l2, b.T.l2)
         << ",\"k\":" << obs_order(a.k.l2, b.k.l2)
         << ",\"omega\":" << obs_order(a.omega.l2, b.omega.l2) << "}"
         << ",\"p_l2_interior\":{\"rho\":" << obs_order(a.rho.l2_interior, b.rho.l2_interior)
         << ",\"u\":" << obs_order(a.u.l2_interior, b.u.l2_interior)
         << ",\"v\":" << obs_order(a.v.l2_interior, b.v.l2_interior)
         << ",\"T\":" << obs_order(a.T.l2_interior, b.T.l2_interior)
         << ",\"k\":" << obs_order(a.k.l2_interior, b.k.l2_interior)
         << ",\"omega\":" << obs_order(a.omega.l2_interior, b.omega.l2_interior) << "}}"
         << (idx + 2 < results.size() ? "," : "") << "\n";
    }
    os << "  ]\n}\n";
  }

  if (!(no_mut.u.l2 > 5.0 * results.front().u.l2) ||
      !(no_mut.T.l2 > 5.0 * results.front().T.l2)) {
    std::cerr << "FAIL: mu_t/kappa_t feedback check did not separate coupled vs laminar\n";
    return 1;
  }
  return 0;
}
