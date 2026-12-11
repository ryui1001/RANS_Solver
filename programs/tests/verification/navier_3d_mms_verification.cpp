// ============================================================================
// ① 役割 (Role):
//    3D 圧縮性 Navier-Stokes 方程式の空間精度次数検証（MMS: Method of Manufactured Solutions）。
//    3 重周期 3D 立方領域上で (u, v, w, rho, T) すべてが (x, y, z) の 3 変数に依存する
//    滑らかな解析解を構成し、3D MUSCL(NoLimiter)+SLAU+3D WLSQ+Nishikawa 粘性離散の
//    2 次空間収束次数 (p_obs ~ 2.0) を実測検証する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - 3D 発散零速度場:
//      u = u0 + a sin(kx) cos(ky) cos(kz)
//      v = v0 + a cos(kx) sin(ky) cos(kz)
//      w = w0 - 2a cos(kx) cos(ky) sin(kz)  (du/dx + dv/dy + dw/dz = 0)
//    - 密度 rho(x,y,z), 温度 T(x,y,z) の 3D 三角関数製造解
//    - セル平均源項 S_c = (1/V_c) ∫ (∇·F_inv - ∇·F_visc) dV を 2x2x2 Gauss 積分で評価
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §7.1, §8
// ============================================================================
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/flux/slau_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/source_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/integrator_factory.hpp"

namespace {

using namespace rans;

constexpr double kPi = 3.14159265358979323846;
constexpr double kK = 2.0 * kPi;
constexpr double kGamma = 1.4;
constexpr double kR = 1.0;
constexpr double kPr = 0.72;
constexpr double kMu = 0.02;

struct Mms3dState {
  double rho, u, v, w, T, p, E;
  Flux5 source;
};

Mms3dState eval_mms_3d(double x, double y, double z, const IdealGas& gas) {
  const double sx = std::sin(kK * x), cx = std::cos(kK * x);
  const double sy = std::sin(kK * y), cy = std::cos(kK * y);
  const double sz = std::sin(kK * z), cz = std::cos(kK * z);

  // Primitive fields
  const double rho = 1.0 + 0.12 * sx * sy * sz;
  const double u = 0.35 + 0.08 * sx * cy * cz;
  const double v = -0.25 + 0.08 * cx * sy * cz;
  const double w = 0.20 - 0.16 * cx * cy * sz;
  const double T = 1.0 + 0.10 * cx * cy * cz;
  const double p = rho * kR * T;
  const double ke = 0.5 * (u * u + v * v + w * w);
  const double E = p / ((kGamma - 1.0) * rho) + ke;

  // First derivatives
  const double rho_x = 0.12 * kK * cx * sy * sz;
  const double rho_y = 0.12 * kK * sx * cy * sz;
  const double rho_z = 0.12 * kK * sx * sy * cz;

  const double u_x = 0.08 * kK * cx * cy * cz;
  const double u_y = -0.08 * kK * sx * sy * cz;
  const double u_z = -0.08 * kK * sx * cy * sz;

  const double v_x = -0.08 * kK * sx * sy * cz;
  const double v_y = 0.08 * kK * cx * cy * cz;
  const double v_z = -0.08 * kK * cx * sy * sz;

  const double w_x = 0.16 * kK * sx * cy * sz;
  const double w_y = 0.16 * kK * cx * sy * sz;
  const double w_z = -0.16 * kK * cx * cy * cz;

  const double T_x = -0.10 * kK * sx * cy * cz;
  const double T_y = -0.10 * kK * cx * sy * cz;
  const double T_z = -0.10 * kK * cx * cy * sz;

  const double p_x = kR * (rho_x * T + rho * T_x);
  const double p_y = kR * (rho_y * T + rho * T_y);
  const double p_z = kR * (rho_z * T + rho * T_z);

  const double H = E + p / rho;
  const double H_x = (kGamma / (kGamma - 1.0)) * kR * T_x + u * u_x + v * v_x + w * w_x;
  const double H_y = (kGamma / (kGamma - 1.0)) * kR * T_y + u * u_y + v * v_y + w * w_y;
  const double H_z = (kGamma / (kGamma - 1.0)) * kR * T_z + u * u_z + v * v_z + w * w_z;

  // Note: div(u) = u_x + v_y + w_z == 0 identically
  const double div_u = u_x + v_y + w_z;
  const double div_rho_u = (rho_x * u + rho_y * v + rho_z * w) + rho * div_u;

  // Inviscid flux divergence: div(F_inv)
  const double inv_mass = div_rho_u;
  const double inv_mx = div_rho_u * u + rho * (u * u_x + v * u_y + w * u_z) + p_x;
  const double inv_my = div_rho_u * v + rho * (u * v_x + v * v_y + w * v_z) + p_y;
  const double inv_mz = div_rho_u * w + rho * (u * w_x + v * w_y + w * w_z) + p_z;
  const double inv_E = div_rho_u * H + rho * (u * H_x + v * H_y + w * H_z);

  // Second derivatives (eigenfunctions of Laplacian: d2f/dx2 = -k^2 f_osc, etc.)
  const double k2 = kK * kK;
  const double u_osc = u - 0.35;
  const double v_osc = v + 0.25;
  const double w_osc = w - 0.20;
  const double T_osc = T - 1.0;

  // Laplacian of each component = -3 k^2 * osc
  const double lap_u = -3.0 * k2 * u_osc;
  const double lap_v = -3.0 * k2 * v_osc;
  const double lap_w = -3.0 * k2 * w_osc;
  const double lap_T = -3.0 * k2 * T_osc;

  // Since div(u) == 0 everywhere, grad(div(u)) == 0, so div(tau) = mu * lap(u)!
  const double div_tau_x = kMu * lap_u;
  const double div_tau_y = kMu * lap_v;
  const double div_tau_z = kMu * lap_w;

  // Viscous stress tensor components for energy equation div(tau . u)
  const double txx = 2.0 * kMu * u_x;
  const double tyy = 2.0 * kMu * v_y;
  const double tzz = 2.0 * kMu * w_z;
  const double txy = kMu * (u_y + v_x);
  const double txz = kMu * (u_z + w_x);
  const double tyz = kMu * (v_z + w_y);

  const double work_diss = txx * u_x + tyy * v_y + tzz * w_z +
                           txy * (u_y + v_x) + txz * (u_z + w_x) + tyz * (v_z + w_y);
  const double div_tau_u = u * div_tau_x + v * div_tau_y + w * div_tau_z + work_diss;
  const double kappa = kMu * gas.cp() / kPr;
  const double div_q = -kappa * lap_T;  // q = -kappa grad T -> -div(q) = +kappa lap T

  // Residual convention in RANS_Solver: R = div(F_inv) - div(F_visc) - S = 0
  // -> S = div(F_inv) - div(F_visc)
  Flux5 src{};
  src.mass = inv_mass;
  src.mx = inv_mx - div_tau_x;
  src.my = inv_my - div_tau_y;
  src.mz = inv_mz - div_tau_z;
  src.energy = inv_E - (div_tau_u - div_q);

  return Mms3dState{rho, u, v, w, T, p, E, src};
}

class Mms3dSourceTerm final : public SourceTerm {
 public:
  Mms3dSourceTerm(const Mesh& mesh, const IdealGas& gas, int n) {
    const double h = 1.0 / static_cast<double>(n);
    const double gp[2] = {-1.0 / std::sqrt(3.0), 1.0 / std::sqrt(3.0)};
    src_.resize(static_cast<std::size_t>(mesh.n_cells));
    for (long long c = 0; c < mesh.n_cells; ++c) {
      const std::size_t ci = static_cast<std::size_t>(c);
      const double cx = mesh.cell_centroid[3 * ci + 0];
      const double cy = mesh.cell_centroid[3 * ci + 1];
      const double cz = mesh.cell_centroid[3 * ci + 2];
      Flux5 acc{};
      for (int ix = 0; ix < 2; ++ix) {
        for (int iy = 0; iy < 2; ++iy) {
          for (int iz = 0; iz < 2; ++iz) {
            const double x = cx + 0.5 * h * gp[ix];
            const double y = cy + 0.5 * h * gp[iy];
            const double z = cz + 0.5 * h * gp[iz];
            acc += eval_mms_3d(x, y, z, gas).source;
          }
        }
      }
      const double fac = mesh.cell_volume[ci] / 8.0;
      src_[ci] = Flux5{acc.mass * fac, acc.mx * fac, acc.my * fac, acc.mz * fac, acc.energy * fac};
    }
  }

  void accumulate(const Mesh& mesh, const IdealGas&, const StateField&,
                  ResidualWorkspace& ws) const override {
    for (long long c = 0; c < mesh.n_cells; ++c) {
      ws.residual[static_cast<std::size_t>(c)] -= src_[static_cast<std::size_t>(c)];
    }
  }

 private:
  std::vector<Flux5> src_;
};

struct GridResult {
  int n = 0;
  double h = 0.0;
  double res_trunc_l2 = 0.0;
  double err_rho = 0.0, err_u = 0.0, err_v = 0.0, err_w = 0.0, err_T = 0.0;
};

GridResult run_level(int n) {
  IdealGas gas(kGamma, kR, kPr);
  BoxSpec spec;
  spec.nx = n;
  spec.ny = n;
  spec.nz = n;
  spec.lx = 1.0;
  spec.ly = 1.0;
  spec.lz = 1.0;
  spec.periodic_axes = {true, true, true};
  Mesh mesh = BoxMeshGenerator(spec).build();

  StateField exact(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t ci = static_cast<std::size_t>(c);
    const Mms3dState s = eval_mms_3d(mesh.cell_centroid[3 * ci + 0],
                                     mesh.cell_centroid[3 * ci + 1],
                                     mesh.cell_centroid[3 * ci + 2], gas);
    const double a = std::sqrt(kGamma * kR * s.T);
    exact[ci] = gas.to_conservative(Primitive{s.rho, s.u, s.v, s.w, s.p, s.T, a});
  }

  EquationSystem eq(
      std::make_unique<InviscidTerm>(
          std::make_unique<MusclReconstructor>(std::make_unique<NoLimiter>()),
          std::make_unique<SlauFlux>()),
      std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                    std::make_unique<ConstantViscosity>(kMu),
                                    std::make_unique<LaminarModel>()),
      std::make_unique<Mms3dSourceTerm>(mesh, gas, n),
      BoundarySet{},
      std::make_unique<SteadyLocalTimeTerm>(10.0));

  Solver solver(mesh, gas, std::move(eq), make_time_integrator("newton"));
  const double res_trunc = solver.evaluate_residual_l2(exact);

  // Solve from exact initial condition (preserves exact mean mass/energy on triply-periodic box)
  StateField states = exact;
  const auto rep = solver.run(states, {.max_steps = 60, .residual_tol = 1e-11});
  if (rep.aborted) {
    std::cerr << "navier_3d_mms_verification: aborted on n=" << n << ": " << rep.abort_detail << "\n";
    std::exit(1);
  }

  double s_rho = 0.0, s_u = 0.0, s_v = 0.0, s_w = 0.0, s_T = 0.0;
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t ci = static_cast<std::size_t>(c);
    const Primitive q = gas.to_primitive(states[ci], c);
    const Primitive qe = gas.to_primitive(exact[ci], c);
    const double vol = mesh.cell_volume[ci];
    s_rho += vol * (q.rho - qe.rho) * (q.rho - qe.rho);
    s_u += vol * (q.u - qe.u) * (q.u - qe.u);
    s_v += vol * (q.v - qe.v) * (q.v - qe.v);
    s_w += vol * (q.w - qe.w) * (q.w - qe.w);
    s_T += vol * (q.T - qe.T) * (q.T - qe.T);
  }
  return GridResult{n, 1.0 / static_cast<double>(n), res_trunc,
                    std::sqrt(s_rho), std::sqrt(s_u), std::sqrt(s_v),
                    std::sqrt(s_w), std::sqrt(s_T)};
}

}  // namespace

int main(int argc, char** argv) {
  bool quick = false;
  for (int i = 1; i < argc; ++i) {
    if (std::string(argv[i]) == "--quick") quick = true;
  }

  const std::vector<int> levels = quick ? std::vector<int>{6, 12} : std::vector<int>{6, 12, 24};
  std::vector<GridResult> res;
  for (int n : levels) res.push_back(run_level(n));

  std::cout << std::fixed << std::setprecision(4);
  for (std::size_t i = 0; i < res.size(); ++i) {
    std::cout << "N=" << res[i].n << "^3  res_trunc=" << std::scientific << res[i].res_trunc_l2
              << "  err(rho,u,v,w,T)=(" << res[i].err_rho << ", " << res[i].err_u << ", "
              << res[i].err_v << ", " << res[i].err_w << ", " << res[i].err_T << ")\n";
  }

  const auto& a = res[res.size() - 2];
  const auto& b = res[res.size() - 1];
  const double lr = std::log(a.h / b.h);
  const double p_res = std::log(a.res_trunc_l2 / b.res_trunc_l2) / lr;
  const double p_rho = std::log(a.err_rho / b.err_rho) / lr;
  const double p_u = std::log(a.err_u / b.err_u) / lr;
  const double p_v = std::log(a.err_v / b.err_v) / lr;
  const double p_w = std::log(a.err_w / b.err_w) / lr;
  const double p_T = std::log(a.err_T / b.err_T) / lr;

  std::cout << std::fixed << std::setprecision(3)
            << "Observed 3D orders: p_res=" << p_res << " p_rho=" << p_rho
            << " p_u=" << p_u << " p_v=" << p_v << " p_w=" << p_w << " p_T=" << p_T << "\n";

  if (p_res < 1.85 || p_rho < 1.80 || p_u < 1.80 || p_v < 1.80 || p_w < 1.80 || p_T < 1.80) {
    std::cerr << "FAIL: 3D Navier-Stokes MMS observed order below 2nd-order threshold\n";
    return 1;
  }
  std::cout << "navier_3d_mms_verification: PASS\n";
  return 0;
}
