// ============================================================================
// ① 役割 (Role):
//    NS + SA 連成系の MMS 検証ドライバ（5b.1）。
//    μ_t / κ_t のフィードバックを含む 2D 連成離散の空間収束次数 p_obs を
//    3 格子系列（32² / 64² / 128²）で実測し、JSON へ報告する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - 多項式製造解: ψ = α(x³+y³) + βx²y² + c_x x + c_y y（∇·u = 0、u,v 符号反転）、
//      ρ, T は 2 次多項式、p = ρRT、ν̂ = n0 + n1 x + n2 y + n3(x²+y²)（段階 1 と同形）。
//    - 源項: S_NS = ∇·F_inv − ∇·F_visc、S_SA = ∇·(ρuν̂) − ∇·((ν+ν̂)/σ ∇ν̂) + Λν̂ − s_SA
//      を解析偏微分で評価し、セル外接矩形上の 4×4 Gauss 積分で 1 回だけ事前計算する。
//    - 境界条件: 4 辺（xmin/xmax/ymin/ymax）を製造解の面値で囲う Dirichlet。
//      平均流はテスト局所 MmsDirichletBc、SA 側は ShiftDirichletBc（製品コード不変）。
//    - 進行: 製品経路（Solver + make_time_integrator("newton") + ScalarTransport +
//      CoupledSolver）。時間反復誤差感度検査（最細格子 2 倍 step）と μ_t=0 自己検査を含む。
//    - 判定: 5b の criteria は未設定のため verdict = "report_only"（pass にしない）。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/specs/2026-11-25-s6-5b-coupled-mms-design.md
//    - openspec/changes/s6-turbulence-2d/tasks.md 5b.1
// ============================================================================
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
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
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/coupled_solver.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/source_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/integrator_factory.hpp"
#include "rans/turb/sa_model.hpp"
#include "rans/turb/scalar_reconstructor.hpp"
#include "rans/turb/scalar_slope_limiter.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

namespace {

using namespace rans;

// 領域と無次元ガス定数（解のスケールを O(1)、マッハ数 ≤ 0.53、μ_t/μ ∈ [24, 50] に調整）。
constexpr double kL = 1.0;
constexpr double kGammaGas = 1.4;
constexpr double kGasR = 1.0;
constexpr double kPr = 0.72;
constexpr double kMuMol = 0.004;

// 流線関数 ψ = α(x³+y³) + βx²y² + c_x x + c_y y（∇·u = 0、u,v ともに符号反転）
constexpr double kPsiAlpha = 0.15;
constexpr double kPsiBeta = 0.12;
constexpr double kPsiCx = -0.25;
constexpr double kPsiCy = -0.25;

// 密度 ρ = r0(1 + r1 x + r2 y + r3 x² + r4 xy + r5 y²) > 0
constexpr double kRho0 = 1.0;
constexpr double kR1 = 0.08, kR2 = 0.06, kR3 = 0.04, kR4 = 0.03, kR5 = 0.04;

// 温度 T = t0 + t1 x + t2 y + t3 x² + t4 xy + t5 y² > 0（∇T ≠ 0 で κ_t 経路を必ず活性化）
constexpr double kT0 = 1.0;
constexpr double kT1 = 0.10, kT2 = 0.08, kT3 = 0.04, kT4 = 0.03, kT5 = 0.05;

// ν̂ = n0 + n1 x + n2 y + n3(x² + y²)（段階 1 と同形・xy 交差項なしで BC シフト定数）
constexpr double kN0 = 0.10, kN1 = 0.03, kN2 = 0.02, kN3 = 0.01;

// 滑らかな正値壁距離場（段階 1 と同形）
double wall_exact(double x, double y) {
  return 0.5 + 0.1 * (1.0 + std::sin(M_PI * x / kL) * std::cos(M_PI * y / kL));
}

struct ExactPoint {
  double rho = 0.0, u = 0.0, v = 0.0, T = 0.0, p = 0.0, E = 0.0;
  double nh = 0.0, nu = 0.0, omega = 0.0;
  double mu_t = 0.0, mu_eff = 0.0, kappa_eff = 0.0;
  double nh_x = 0.0, nh_y = 0.0;
  Flux5 s_ns{};
  double sa_conv = 0.0;
  double sa_diff = 0.0;
};

ExactPoint eval_exact_point(double x, double y, const IdealGas& gas) {
  ExactPoint e;
  // 速度（発散零）
  e.u = kPsiCy + 3.0 * kPsiAlpha * y * y + 2.0 * kPsiBeta * x * x * y;
  e.v = -(kPsiCx + 3.0 * kPsiAlpha * x * x + 2.0 * kPsiBeta * x * y * y);
  const double ux = 4.0 * kPsiBeta * x * y;
  const double uy = 6.0 * kPsiAlpha * y + 2.0 * kPsiBeta * x * x;
  const double vx = -(6.0 * kPsiAlpha * x + 2.0 * kPsiBeta * y * y);
  const double vy = -4.0 * kPsiBeta * x * y;
  const double uxx = 4.0 * kPsiBeta * y;
  const double uxy = 4.0 * kPsiBeta * x;
  const double uyy = 6.0 * kPsiAlpha;
  const double vxx = -6.0 * kPsiAlpha;
  const double vxy = -4.0 * kPsiBeta * y;
  const double vyy = -4.0 * kPsiBeta * x;
  const double div = ux + vy;
  const double div_x = uxx + vxy;
  const double div_y = uxy + vyy;
  e.omega = std::fabs(vx - uy);

  // 密度・温度・圧力・全エネルギー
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
  const double E_x = p_x / gm1 + 0.5 * rho_x * q2 + e.rho * (e.u * ux + e.v * vx);
  const double E_y = p_y / gm1 + 0.5 * rho_y * q2 + e.rho * (e.u * uy + e.v * vy);

  // 非粘性発散
  const double div_mass = rho_x * e.u + rho_y * e.v + e.rho * div;
  const double div_momx = div_mass * e.u + e.rho * (e.u * ux + e.v * uy) + p_x;
  const double div_momy = div_mass * e.v + e.rho * (e.u * vx + e.v * vy) + p_y;
  const double H_rho = e.E + e.p;
  const double div_E = (E_x + p_x) * e.u + (E_y + p_y) * e.v + H_rho * div;

  // ν̂ と SA 渦粘性・乱流熱伝導
  e.nh = kN0 + kN1 * x + kN2 * y + kN3 * (x * x + y * y);
  e.nh_x = kN1 + 2.0 * kN3 * x;
  e.nh_y = kN2 + 2.0 * kN3 * y;
  const double nh_lap = 4.0 * kN3;

  e.nu = kMuMol / e.rho;
  const double nu_x = -kMuMol * rho_x / (e.rho * e.rho);
  const double nu_y = -kMuMol * rho_y / (e.rho * e.rho);

  const double chi = e.rho * e.nh / kMuMol;
  const double chi_x = (rho_x * e.nh + e.rho * e.nh_x) / kMuMol;
  const double chi_y = (rho_y * e.nh + e.rho * e.nh_y) / kMuMol;

  const double fv1 = SaModel::f_v1(chi);
  const double dfv1_dchi = 3.0 * fv1 * (1.0 - fv1) / chi;

  e.mu_t = e.rho * e.nh * fv1;
  const double mu_t_x =
      (rho_x * e.nh + e.rho * e.nh_x) * fv1 + e.rho * e.nh * dfv1_dchi * chi_x;
  const double mu_t_y =
      (rho_y * e.nh + e.rho * e.nh_y) * fv1 + e.rho * e.nh * dfv1_dchi * chi_y;

  e.mu_eff = kMuMol + e.mu_t;
  const double cp = gas.cp();
  const double kappa_mol = cp * kMuMol / gas.Pr();
  const double cp_over_prt = cp / SaModel::kPrT;
  e.kappa_eff = kappa_mol + cp_over_prt * e.mu_t;
  const double kappa_eff_x = cp_over_prt * mu_t_x;
  const double kappa_eff_y = cp_over_prt * mu_t_y;

  // 粘性応力・熱流束の発散
  const double sxx = 2.0 * ux - (2.0 / 3.0) * div;
  const double syy = 2.0 * vy - (2.0 / 3.0) * div;
  const double sxy = uy + vx;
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
      e.u * div_tau_x + e.v * div_tau_y + tau_xx * ux + tau_xy * (uy + vx) + tau_yy * vy;

  e.s_ns = Flux5{div_mass, div_momx - div_tau_x, div_momy - div_tau_y, 0.0,
                 div_E - (div_q + div_work)};

  // SA 輸送の対流・拡散発散（製品コードと同じ非保存形 u·∇ν̂ + 2 点拡散、∇·u=0）
  e.sa_conv = e.u * e.nh_x + e.v * e.nh_y;
  e.sa_diff = ((e.nu + e.nh) / SaModel::kSigma) * nh_lap +
              ((nu_x + e.nh_x) * e.nh_x + (nu_y + e.nh_y) * e.nh_y) / SaModel::kSigma;
  return e;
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

// 解析源項を有限差分と照合する自己検証（代数ミス防止）。
double verify_analytic_source_fd(const IdealGas& gas) {
  const double x = 0.37, y = 0.61, h = 1.0e-6;
  const ExactPoint p0 = eval_exact_point(x, y, gas);
  auto inv_flux_x = [&](double xx, double yy) -> Flux5 {
    const ExactPoint e = eval_exact_point(xx, yy, gas);
    return Flux5{e.rho * e.u, e.rho * e.u * e.u + e.p, e.rho * e.u * e.v, 0.0,
                 e.u * (e.E + e.p)};
  };
  auto inv_flux_y = [&](double xx, double yy) -> Flux5 {
    const ExactPoint e = eval_exact_point(xx, yy, gas);
    return Flux5{e.rho * e.v, e.rho * e.u * e.v, e.rho * e.v * e.v + e.p, 0.0,
                 e.v * (e.E + e.p)};
  };
  auto visc_flux_x = [&](double xx, double yy) -> Flux5 {
    const ExactPoint e = eval_exact_point(xx, yy, gas);
    const double ux = 4.0 * kPsiBeta * xx * yy;
    const double uy = 6.0 * kPsiAlpha * yy + 2.0 * kPsiBeta * xx * xx;
    const double vx = -(6.0 * kPsiAlpha * xx + 2.0 * kPsiBeta * yy * yy);
    const double vy = -4.0 * kPsiBeta * xx * yy;
    const double T_x = kT1 + 2.0 * kT3 * xx + kT4 * yy;
    const double tau_xx = e.mu_eff * (2.0 * ux - (2.0 / 3.0) * (ux + vy));
    const double tau_xy = e.mu_eff * (uy + vx);
    return Flux5{0.0, tau_xx, tau_xy, 0.0, e.kappa_eff * T_x + tau_xx * e.u + tau_xy * e.v};
  };
  auto visc_flux_y = [&](double xx, double yy) -> Flux5 {
    const ExactPoint e = eval_exact_point(xx, yy, gas);
    const double ux = 4.0 * kPsiBeta * xx * yy;
    const double uy = 6.0 * kPsiAlpha * yy + 2.0 * kPsiBeta * xx * xx;
    const double vx = -(6.0 * kPsiAlpha * xx + 2.0 * kPsiBeta * yy * yy);
    const double vy = -4.0 * kPsiBeta * xx * yy;
    const double T_y = kT2 + kT4 * xx + 2.0 * kT5 * yy;
    const double tau_xy = e.mu_eff * (uy + vx);
    const double tau_yy = e.mu_eff * (2.0 * vy - (2.0 / 3.0) * (ux + vy));
    return Flux5{0.0, tau_xy, tau_yy, 0.0, e.kappa_eff * T_y + tau_xy * e.u + tau_yy * e.v};
  };
  const Flux5 fx_p = sub_f5(inv_flux_x(x + h, y), visc_flux_x(x + h, y));
  const Flux5 fx_m = sub_f5(inv_flux_x(x - h, y), visc_flux_x(x - h, y));
  const Flux5 fy_p = sub_f5(inv_flux_y(x, y + h), visc_flux_y(x, y + h));
  const Flux5 fy_m = sub_f5(inv_flux_y(x, y - h), visc_flux_y(x, y - h));
  const Flux5 fd =
      add_f5(scale_f5(sub_f5(fx_p, fx_m), 0.5 / h), scale_f5(sub_f5(fy_p, fy_m), 0.5 / h));
  const double fd_arr[5] = {fd.mass, fd.mx, fd.my, fd.mz, fd.energy};
  const double ana_arr[5] = {p0.s_ns.mass, p0.s_ns.mx, p0.s_ns.my, p0.s_ns.mz, p0.s_ns.energy};
  double max_err = 0.0;
  for (int k = 0; k < 5; ++k) {
    max_err = std::max(max_err, std::fabs(fd_arr[k] - ana_arr[k]) /
                                    std::max(1.0, std::fabs(ana_arr[k])));
  }
  auto sa_fx = [&](double xx, double yy) {
    const ExactPoint e = eval_exact_point(xx, yy, gas);
    return e.u * e.nh - ((e.nu + e.nh) / SaModel::kSigma) * e.nh_x;
  };
  auto sa_fy = [&](double xx, double yy) {
    const ExactPoint e = eval_exact_point(xx, yy, gas);
    return e.v * e.nh - ((e.nu + e.nh) / SaModel::kSigma) * e.nh_y;
  };
  const double sa_fd = (sa_fx(x + h, y) - sa_fx(x - h, y) +
                        sa_fy(x, y + h) - sa_fy(x, y - h)) * (0.5 / h);
  const double sa_ana = p0.sa_conv - p0.sa_diff;
  max_err = std::max(max_err, std::fabs(sa_fd - sa_ana) / std::max(1.0, std::fabs(sa_ana)));
  return max_err;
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

// テスト局所の 2 次精度平均流 Dirichlet BC（境界面線形外挿 + 3 点 2 次法線微分。製品コード不変）。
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
      const ExactPoint ex = eval_exact_point(f.centroid[0], f.centroid[1], gas);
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
                     std::span<const double> grad_T, std::span<const double> mu_eff,
                     std::span<const double> kappa_eff, ResidualWorkspace& ws,
                     std::vector<WallMeasure>*) const override {
    const auto& opp = get_opposite(mesh, patch);
    for (std::size_t pi = 0; pi < patch.face_ids.size(); ++pi) {
      const std::size_t idx = static_cast<std::size_t>(patch.face_ids[pi]);
      const FaceGeom& f = mesh.faces[idx];
      const std::size_t own = static_cast<std::size_t>(f.owner);
      const Primitive& w = prim[own];
      const ExactPoint ex = eval_exact_point(f.centroid[0], f.centroid[1], gas);
      const double* n = f.normal;

      double G[4][3];
      for (int k = 0; k < 3; ++k) {
        G[0][k] = grad_u[3 * own + static_cast<std::size_t>(k)];
        G[1][k] = grad_v[3 * own + static_cast<std::size_t>(k)];
        G[2][k] = grad_w[3 * own + static_cast<std::size_t>(k)];
        G[3][k] = grad_T[3 * own + static_cast<std::size_t>(k)];
      }
      const double d1 = f.d_owner;
      if (d1 > 0.0) {
        const double phi_o[4] = {w.u, w.v, w.w, w.T};
        const double phi_f[4] = {ex.u, ex.v, 0.0, ex.T};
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
      // 面上の実効粘性・熱伝導はセル値と面値のいずれか。Dirichlet 面上値を用いる。
      (void)mu_eff;
      (void)kappa_eff;
      const double mu = ex.mu_eff;
      double m[3]{};
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
          const double tau_ij =
              mu * (G[i][j] + G[j][i] - (i == j ? (2.0 / 3.0) * div : 0.0));
          m[i] += tau_ij * n[j];
        }
      }
      const double work = ex.u * m[0] + ex.v * m[1];
      const double qn = -ex.kappa_eff * (G[3][0] * n[0] + G[3][1] * n[1] + G[3][2] * n[2]);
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
  explicit ShiftDirichletBc(double shift) : shift_(shift) {}
  double face_value(double interior, double) const override { return interior + shift_; }

 private:
  double shift_;
};

// 流入側 phi_R に境界面の厳密 Dirichlet 値を入れるラッパ（段階 1 と同じ扱い）。
class ExactInflowReconstructor final : public ScalarReconstructor {
 public:
  explicit ExactInflowReconstructor(std::unique_ptr<ScalarReconstructor> inner)
      : inner_(std::move(inner)) {}

  void reconstruct(const Mesh& mesh, std::span<const ScalarFaceGeom> faces,
                   std::span<const double> q, std::span<const double> grad3,
                   std::span<const double> external, std::span<const double> bc_flag,
                   std::span<double> phi_L, std::span<double> phi_R) const override {
    inner_->reconstruct(mesh, faces, q, grad3, external, bc_flag, phi_L, phi_R);
    for (std::size_t fi = 0; fi < faces.size(); ++fi) {
      if (faces[fi].active != 0.0 || bc_flag[fi] == 0.0) continue;
      const double xf = faces[fi].centroid[0];
      const double yf = faces[fi].centroid[1];
      phi_R[fi] = kN0 + kN1 * xf + kN2 * yf + kN3 * (xf * xf + yf * yf);
    }
  }

 private:
  std::unique_ptr<ScalarReconstructor> inner_;
};

class MmsSaSource final : public TransportSource {
 public:
  MmsSaSource(const SaModel& sa, const std::vector<double>& extra) : sa_(sa), extra_(extra) {}
  void evaluate(const TransportCellContext& ctx, double& s_out,
                double& d_implicit_out) const override {
    sa_.evaluate(ctx, s_out, d_implicit_out);
    s_out += extra_[static_cast<std::size_t>(ctx.cell)];
  }

 private:
  const SaModel& sa_;
  const std::vector<double>& extra_;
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
  VarError rho, u, v, T, nu_hat;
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
    const double x = mesh.cell_centroid[3 * c + 0];
    const double y = mesh.cell_centroid[3 * c + 1];
    dist.distance[c] = wall_exact(x, y);
    dist.d_min = std::min(dist.d_min, dist.distance[c]);
    dist.d_max = std::max(dist.d_max, dist.distance[c]);
  }

  TurbField turb;
  turb.resize(nc, 1);
  SaModel sa_probe(turb, dist);

  // 厳密セル平均（4×4 Gauss）と製造源を格子ごとに 1 回事前計算する。
  std::vector<Conservative> u_exact_avg(nc);
  std::vector<Primitive> w_exact_avg(nc);
  std::vector<double> nh_exact_avg(nc, 0.0);
  std::vector<Flux5> s_ns_vol(nc);
  std::vector<double> s_sa_extra(nc, 0.0);

  for (std::size_t c = 0; c < nc; ++c) {
    const double cx = mesh.cell_centroid[3 * c + 0];
    const double cy = mesh.cell_centroid[3 * c + 1];
    const double vol = mesh.cell_volume[c];

    const Flux5 u_avg = gauss4_2d_f5(
        [&](double x, double y) -> Flux5 {
          const ExactPoint e = eval_exact_point(x, y, gas);
          return Flux5{e.rho, e.rho * e.u, e.rho * e.v, 0.0, e.E};
        },
        cx, cy, hx, hy);
    u_exact_avg[c] = Conservative{u_avg.mass, u_avg.mx, u_avg.my, u_avg.mz, u_avg.energy};
    w_exact_avg[c] = gas.to_primitive(u_exact_avg[c], static_cast<long long>(c));

    nh_exact_avg[c] = gauss4_2d_scalar(
        [&](double x, double y) -> double {
          return kN0 + kN1 * x + kN2 * y + kN3 * (x * x + y * y);
        },
        cx, cy, hx, hy);

    const Flux5 s_avg = gauss4_2d_f5(
        [&](double x, double y) -> Flux5 { return eval_exact_point(x, y, gas).s_ns; },
        cx, cy, hx, hy);
    s_ns_vol[c] = scale_f5(s_avg, vol);

    s_sa_extra[c] = gauss4_2d_scalar(
        [&](double x, double y) -> double {
          const ExactPoint e = eval_exact_point(x, y, gas);
          const double grad2 = e.nh_x * e.nh_x + e.nh_y * e.nh_y;
          TransportCellContext ctx{e.nh, wall_exact(x, y), e.nu, e.rho, e.omega, grad2,
                                   static_cast<long long>(c)};
          double s_sa = 0.0, lam = 0.0;
          sa_probe.evaluate(ctx, s_sa, lam);
          return e.sa_conv - e.sa_diff + lam * e.nh - s_sa;
        },
        cx, cy, hx, hy);
  }

  // 初期条件: 厳密セル平均から微小摂動（+2% / +0.01）を加えて非自明に収束させる。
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
    turb.scalar(0)[c] = nh_exact_avg[c] + 0.01;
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
    turb_model = std::make_unique<SaModel>(turb, dist);
  }

  auto src_ns = std::make_unique<AnalyticSourceTerm>(
      [&](long long cell, const Conservative&) -> Flux5 {
        return s_ns_vol[static_cast<std::size_t>(cell)];
      });

  EquationSystem eq(
      std::make_unique<InviscidTerm>(
          std::make_unique<MusclReconstructor>(std::make_unique<NoLimiter>(), 0.0, false, true),
          std::make_unique<SlauFlux>()),
      std::make_unique<ViscousTerm>(
          std::make_unique<LeastSquaresGradient>(mesh),
          std::make_unique<ConstantViscosity>(kMuMol),
          std::move(turb_model)),
      std::move(src_ns), std::move(bcs), std::make_unique<SteadyLocalTimeTerm>(10.0));

  Solver mean_solver(mesh, gas, std::move(eq), make_time_integrator("newton"));

  // SA 側 Dirichlet BC（セル平均→面値の厳密定数シフト、段階 1 と同じ）
  const double cavg_x = kN3 * hx * hx / 4.0;
  const double cavg_y = kN3 * hy * hy / 4.0;
  TurbBcSet turb_bcs;
  turb_bcs.add("xmin", std::make_unique<ShiftDirichletBc>(
                           -(kN1 * hx / 2.0 + kN3 * hx * hx / 4.0) + cavg_x));
  turb_bcs.add("xmax", std::make_unique<ShiftDirichletBc>(
                           kN1 * hx / 2.0 + kN3 * (kL * hx - hx * hx / 4.0) + cavg_x));
  turb_bcs.add("ymin", std::make_unique<ShiftDirichletBc>(
                           -(kN2 * hy / 2.0 + kN3 * hy * hy / 4.0) + cavg_y));
  turb_bcs.add("ymax", std::make_unique<ShiftDirichletBc>(
                           kN2 * hy / 2.0 + kN3 * (kL * hy - hy * hy / 4.0) + cavg_y));

  ScalarTransport transport(
      mesh, gas, dist,
      std::make_unique<ExactInflowReconstructor>(
          std::make_unique<MusclScalarReconstructor>(
              std::make_unique<ScalarVenkatakrishnanLimiter>(1.0), 0.0)));
  MmsSaSource mms_sa_src(sa_probe, s_sa_extra);
  transport.set_source(&mms_sa_src);
  transport.set_bc(&turb_bcs);

  const double mean_res_init = mean_solver.evaluate_residual_l2(states);
  std::vector<Primitive> prim_init(nc);
  gas.to_primitive_batch(states, prim_init);
  std::vector<double> mu_mol_vec(nc, kMuMol);
  const double turb_res_init = transport.residual_l2(turb, prim_init, mu_mol_vec)[0];

  CoupledSolver coupled(mean_solver, transport);
  OuterControl outer;
  outer.max_outer = max_outer;
  outer.transport_rel_tol = 1e-7;
  outer.transport_steps_per_outer = turb_steps;
  outer.transport_spec.cfl = turb_cfl;

  // 外側反復ごとに SER CFL を初期値へ戻さず、Newton の二次収束を維持する。
  const CoupledReport rep = coupled.run(
      states, turb,
      {.max_steps = mean_steps, .residual_tol = 1e-4, .reset_integrator = false}, outer);

  const double mean_res_final = mean_solver.evaluate_residual_l2(states);
  gas.to_primitive_batch(states, prim_init);
  const double turb_res_final = transport.residual_l2(turb, prim_init, mu_mol_vec)[0];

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
    accum(res.nu_hat, turb.scalar(0)[c] - nh_exact_avg[c], vol, interior);
  }
  auto finalize = [&](VarError& ve) {
    ve.l2 = std::sqrt(ve.l2 / std::max(vol_total, 1e-300));
    ve.l2_interior = std::sqrt(ve.l2_interior / std::max(vol_int, 1e-300));
  };
  finalize(res.rho);
  finalize(res.u);
  finalize(res.v);
  finalize(res.T);
  finalize(res.nu_hat);

  res.wall_seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return res;
}

double obs_order(double e_coarse, double e_fine) {
  if (!(e_coarse > 0.0) || !(e_fine > 0.0)) return std::numeric_limits<double>::quiet_NaN();
  return std::log2(e_coarse / e_fine);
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
    if (arg == "--quick") {
      quick = true;
    } else if (arg == "--no-sens") {
      skip_sens = true;
    } else if (arg == "--json" && i + 1 < argc) {
      json_path = argv[++i];
    } else if (arg == "--max-outer" && i + 1 < argc) {
      max_outer = std::stoi(argv[++i]);
    } else if (arg == "--mean-steps" && i + 1 < argc) {
      mean_steps = std::stoi(argv[++i]);
    } else if (arg == "--turb-steps" && i + 1 < argc) {
      turb_steps = std::stoi(argv[++i]);
    } else if (arg == "--turb-cfl" && i + 1 < argc) {
      turb_cfl = std::stod(argv[++i]);
    } else {
      std::cerr << "unknown option: " << arg << "\n";
      return 2;
    }
  }

  const IdealGas gas(kGammaGas, kGasR, kPr);
  const double fd_err = verify_analytic_source_fd(gas);
  std::cout << std::setprecision(6)
            << "sa_coupled_mms: analytic_source_fd_err=" << fd_err << "\n";
  if (!(fd_err < 1e-6)) {
    std::cerr << "FAIL: analytic source mismatch against finite difference\n";
    return 1;
  }

  const std::vector<int> grids = quick ? std::vector<int>{16, 32}
                                       : std::vector<int>{32, 64, 128};
  std::vector<LevelResult> results;
  results.reserve(grids.size());
  for (int n : grids) {
    // 拡散支配の 1-sweep LU-SGS は格子数 N の 2 乗に比例して反復が必要なため、
    // N=32 を基準に輸送ステップ数をスケーリングする（平均流 Newton は固定）。
    const int scale = std::max(1, (n / 32) * (n / 32));
    const int n_turb_steps = std::min(turb_steps * scale, 2500);
    const LevelResult r =
        run_level(n, max_outer, mean_steps, n_turb_steps, turb_cfl, false);
    std::cout << "  N=" << n << " outer=" << r.outer_iters
              << " conv=" << (r.converged ? "true" : "false")
              << " mean_res=" << r.mean_res_init << "->" << r.mean_res_final
              << " turb_res=" << r.turb_res_init << "->" << r.turb_res_final
              << " clip=" << r.clip_total
              << " E_L2(rho,u,v,T,nh)=(" << r.rho.l2 << "," << r.u.l2 << "," << r.v.l2
              << "," << r.T.l2 << "," << r.nu_hat.l2 << ")"
              << " E_L2_int=(" << r.rho.l2_interior << "," << r.u.l2_interior << ","
              << r.v.l2_interior << "," << r.T.l2_interior << "," << r.nu_hat.l2_interior << ")"
              << " t=" << r.wall_seconds << "s\n" << std::flush;
    results.push_back(r);
  }

  // 自己検証 1: μ_t = 0（LaminarModel）との比較で粘性・熱流束フィードバックが有効か確認。
  const LevelResult no_mut =
      run_level(grids.front(), max_outer, mean_steps, turb_steps, turb_cfl, true);
  std::cout << "  no_mu_t_check(N=" << grids.front() << "): E_L2(u)=" << no_mut.u.l2
            << " (coupled=" << results.front().u.l2 << ") E_L2(T)=" << no_mut.T.l2
            << " (coupled=" << results.front().T.l2 << ")\n";

  // 自己検証 2: 最細格子で反復 2 倍の感度検査（--quick / --no-sens 時は省略）。
  double sens_max = 0.0;
  if (!quick && !skip_sens) {
    const int fine_n = grids.back();
    const int fine_scale = std::max(1, (fine_n / 32) * (fine_n / 32));
    const int fine_turb_steps = std::min(turb_steps * fine_scale, 2500);
    const LevelResult double_iter =
        run_level(fine_n, max_outer + 2, mean_steps * 2, fine_turb_steps * 2, turb_cfl, false);
    const auto& coarse = results[results.size() - 2];
    const auto& fine = results.back();
    auto iter_sens = [&](double ec, double ef, double ef2) {
      return std::fabs(ef2 - ef) / std::max(1e-300, std::fabs(ec - ef));
    };
    sens_max = std::max({
        iter_sens(coarse.rho.l2, fine.rho.l2, double_iter.rho.l2),
        iter_sens(coarse.u.l2, fine.u.l2, double_iter.u.l2),
        iter_sens(coarse.v.l2, fine.v.l2, double_iter.v.l2),
        iter_sens(coarse.T.l2, fine.T.l2, double_iter.T.l2),
        iter_sens(coarse.nu_hat.l2, fine.nu_hat.l2, double_iter.nu_hat.l2),
    });
    std::cout << "  iter_sensitivity(N=" << grids.back() << "): max_rel_change=" << sens_max
              << " (target <= 0.01)\n";
  }

  // 観測次数の表示
  for (std::size_t k = 0; k + 1 < results.size(); ++k) {
    const auto& a = results[k];
    const auto& b = results[k + 1];
    std::cout << "  p_obs(" << a.n << "->" << b.n << ") L2: "
              << "rho=" << obs_order(a.rho.l2, b.rho.l2)
              << " u=" << obs_order(a.u.l2, b.u.l2)
              << " v=" << obs_order(a.v.l2, b.v.l2)
              << " T=" << obs_order(a.T.l2, b.T.l2)
              << " nu_hat=" << obs_order(a.nu_hat.l2, b.nu_hat.l2) << "\n";
    std::cout << "  p_obs(" << a.n << "->" << b.n << ") L2_int: "
              << "rho=" << obs_order(a.rho.l2_interior, b.rho.l2_interior)
              << " u=" << obs_order(a.u.l2_interior, b.u.l2_interior)
              << " v=" << obs_order(a.v.l2_interior, b.v.l2_interior)
              << " T=" << obs_order(a.T.l2_interior, b.T.l2_interior)
              << " nu_hat=" << obs_order(a.nu_hat.l2_interior, b.nu_hat.l2_interior) << "\n";
    std::cout << "  p_obs(" << a.n << "->" << b.n << ") Linf: "
              << "rho=" << obs_order(a.rho.linf, b.rho.linf)
              << " u=" << obs_order(a.u.linf, b.u.linf)
              << " v=" << obs_order(a.v.linf, b.v.linf)
              << " T=" << obs_order(a.T.linf, b.T.linf)
              << " nu_hat=" << obs_order(a.nu_hat.linf, b.nu_hat.linf) << "\n";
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
    for (std::size_t k = 0; k < results.size(); ++k) {
      const auto& r = results[k];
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
      os << ",\"nu_hat\":"; write_ve(r.nu_hat);
      os << "}" << (k + 1 < results.size() ? "," : "") << "\n";
    }
    os << "  ],\n  \"orders\": [\n";
    for (std::size_t k = 0; k + 1 < results.size(); ++k) {
      const auto& a = results[k];
      const auto& b = results[k + 1];
      os << "    {\"pair\":\"" << a.n << "->" << b.n << "\""
         << ",\"p_l2\":{\"rho\":" << obs_order(a.rho.l2, b.rho.l2)
         << ",\"u\":" << obs_order(a.u.l2, b.u.l2)
         << ",\"v\":" << obs_order(a.v.l2, b.v.l2)
         << ",\"T\":" << obs_order(a.T.l2, b.T.l2)
         << ",\"nu_hat\":" << obs_order(a.nu_hat.l2, b.nu_hat.l2) << "}"
         << ",\"p_l2_interior\":{\"rho\":" << obs_order(a.rho.l2_interior, b.rho.l2_interior)
         << ",\"u\":" << obs_order(a.u.l2_interior, b.u.l2_interior)
         << ",\"v\":" << obs_order(a.v.l2_interior, b.v.l2_interior)
         << ",\"T\":" << obs_order(a.T.l2_interior, b.T.l2_interior)
         << ",\"nu_hat\":" << obs_order(a.nu_hat.l2_interior, b.nu_hat.l2_interior) << "}"
         << ",\"p_linf\":{\"rho\":" << obs_order(a.rho.linf, b.rho.linf)
         << ",\"u\":" << obs_order(a.u.linf, b.u.linf)
         << ",\"v\":" << obs_order(a.v.linf, b.v.linf)
         << ",\"T\":" << obs_order(a.T.linf, b.T.linf)
         << ",\"nu_hat\":" << obs_order(a.nu_hat.linf, b.nu_hat.linf) << "}}"
         << (k + 2 < results.size() ? "," : "") << "\n";
    }
    os << "  ]\n}\n";
  }

  // quick モードでも全変数が有限かつ μ_t フィードバックが明確に効いていることを確認。
  if (!(no_mut.u.l2 > 5.0 * results.front().u.l2) ||
      !(no_mut.T.l2 > 5.0 * results.front().T.l2)) {
    std::cerr << "FAIL: mu_t/kappa_t feedback check did not separate coupled vs laminar\n";
    return 1;
  }
  return 0;
}
