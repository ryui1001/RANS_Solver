// ============================================================================
// ① 役割 (Role):
//    非定常 URANS U2 検証ゲート: 2D 周期箱内の圧縮性等エントロピー移流渦
//    (Shu-Osher / Yee vortex) を BDF2 Dual-Time Stepping で 1 周期移流し、
//    大域保存性 (質量・運動量・全エネルギー < 1e-11)、空間・時間 2 次精度
//    (L2 誤差収束次数 >= 1.75)、振幅・位相保存、および CPU/GPU パリティ (< 1e-10)
//    を検証する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - v_theta(r) = (beta / (2 pi)) * r * exp((1 - r^2) / 2)
//    - T / T_inf = 1 - ((gamma - 1) beta^2 / (8 gamma pi^2)) * exp(1 - r^2)
//    - rho = (T/T_inf)^(1/(gamma-1)), p = (T/T_inf)^(gamma/(gamma-1))
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §5, §6.2
// ============================================================================
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "rans/bc/wall_bc.hpp"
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
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/time/coupled_newton_krylov.hpp"
#include "rans/time/dual_time.hpp"
#include "rans/time/unsteady_stats.hpp"

#ifdef RANS_ENABLE_CUDA
#include "rans/cuda/cuda_coupled_nk.hpp"
#include "rans/cuda/cuda_line_sgs.hpp"
#include "rans/cuda/cuda_residual.hpp"
#include "rans/cuda/device_mesh.hpp"
#endif

namespace {

using namespace rans;

constexpr double kPi = 3.14159265358979323846;
constexpr double kL = 10.0;
constexpr double kGamma = 1.4;
constexpr double kRgas = 1.0;
constexpr double kUinf = 0.5;
constexpr double kVinf = 0.0;
constexpr double kBeta = 3.0;
constexpr double kR0 = 1.0;

StateField make_vortex_state(const Mesh& mesh, const IdealGas& gas, double x0, double y0) {
  StateField u(static_cast<std::size_t>(mesh.n_cells));
  const double g = gas.gamma();
  const double inv_gm1 = 1.0 / (g - 1.0);
  const double c_v = kBeta / (2.0 * kPi);
  const double c_t = (g - 1.0) * kBeta * kBeta / (8.0 * g * kPi * kPi);

  for (long long c = 0; c < mesh.n_cells; ++c) {
    const double cx = mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 0];
    const double cy = mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
    double dx = cx - x0;
    double dy = cy - y0;
    if (dx > 0.5 * kL) dx -= kL;
    if (dx < -0.5 * kL) dx += kL;
    if (dy > 0.5 * kL) dy -= kL;
    if (dy < -0.5 * kL) dy += kL;

    const double r2 = (dx * dx + dy * dy) / (kR0 * kR0);
    const double e_half = std::exp(0.5 * (1.0 - r2));
    const double du = -c_v * e_half * (dy / kR0);
    const double dv = +c_v * e_half * (dx / kR0);
    const double T = 1.0 - c_t * std::exp(1.0 - r2);
    const double rho = std::pow(T, inv_gm1);
    const double p = std::pow(T, g * inv_gm1);

    Primitive q{};
    q.rho = rho;
    q.u = kUinf + du;
    q.v = kVinf + dv;
    q.w = 0.0;
    q.p = p;
    q.T = T;
    q.a = std::sqrt(g * p / rho);
    u[static_cast<std::size_t>(c)] = gas.to_conservative(q);
  }
  return u;
}

std::array<double, 4> global_integrals(const Mesh& mesh, const StateField& u) {
  std::array<double, 4> s{0.0, 0.0, 0.0, 0.0};
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const double vol = mesh.cell_volume[static_cast<std::size_t>(c)];
    const Conservative& uc = u[static_cast<std::size_t>(c)];
    s[0] += vol * uc.rho;
    s[1] += vol * uc.rho_u;
    s[2] += vol * uc.rho_v;
    s[3] += vol * uc.rho_E;
  }
  return s;
}

double max_conservation_drift(const std::array<double, 4>& s0, const std::array<double, 4>& s1) {
  double err = 0.0;
  for (int i = 0; i < 4; ++i) {
    const double denom = std::max(std::abs(s0[i]), 1.0);
    err = std::max(err, std::abs(s1[i] - s0[i]) / denom);
  }
  return err;
}

double l2_rho_error(const Mesh& mesh, const StateField& a, const StateField& b) {
  double num = 0.0, den = 0.0;
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const double vol = mesh.cell_volume[static_cast<std::size_t>(c)];
    const double d = a[static_cast<std::size_t>(c)].rho - b[static_cast<std::size_t>(c)].rho;
    num += vol * d * d;
    den += vol;
  }
  return std::sqrt(num / std::max(den, 1.0e-30));
}

double max_rel_state_diff(const StateField& a, const StateField& b) {
  double diff = 0.0, ref = 1.0;
  for (std::size_t c = 0; c < a.size(); ++c) {
    const double va[5] = {a[c].rho, a[c].rho_u, a[c].rho_v, a[c].rho_w, a[c].rho_E};
    const double vb[5] = {b[c].rho, b[c].rho_u, b[c].rho_v, b[c].rho_w, b[c].rho_E};
    for (int m = 0; m < 5; ++m) {
      diff = std::max(diff, std::abs(va[m] - vb[m]));
      ref = std::max(ref, std::abs(va[m]));
    }
  }
  return diff / ref;
}

StateField run_cpu_vortex(const Mesh& mesh, const IdealGas& gas, const StateField& u0,
                          int nt, double dt) {
  auto lim = std::make_unique<NoLimiter>();
  auto recon = std::make_unique<MusclReconstructor>(std::move(lim), 1.0 / 3.0, false, true);
  auto inv = std::make_unique<InviscidTerm>(std::move(recon), std::make_unique<SlauFlux>());
  BoundarySet bcs;
  bcs.add("zmin", std::make_unique<SlipWallBc>());
  bcs.add("zmax", std::make_unique<SlipWallBc>());
  auto time_term = std::make_unique<SteadyLocalTimeTerm>(1.0);
  EquationSystem eq(std::move(inv), nullptr, nullptr, std::move(bcs), std::move(time_term));

  CoupledJfnkConfig cfg;
  cfg.n_vars = 5;
  cfg.precond_mode = CoupledPrecondMode::FullBlock;
  cfg.max_steps = 25;
  cfg.residual_tol = 1.0e-12;
  cfg.inner_rel_tol = 1.0e-11;
  cfg.cfl0 = 1.0e6;
  cfg.cfl_max = 1.0e10;
  cfg.cfl_min = 1.0;
  cfg.gmres.restart = 40;
  cfg.gmres.max_iter = 40;
  cfg.gmres.tol = 1.0e-4;
  CoupledNewtonKrylovSolver solver(cfg);

  StateField u = u0;
  StateField u_nm1 = u0;
  double dt_prev = 0.0;
  for (int it = 0; it < nt; ++it) {
    const bool use_bdf2 = (it > 0);
    StateField u_n = u;
    if (use_bdf2) {
      extrapolate_initial_guess(gas, dt, dt_prev, u_n, u_nm1, u, nullptr, nullptr, nullptr);
    }
    DualTimeState dts{};
    dts.coeffs = compute_bdf_coeffs(use_bdf2 ? UnsteadyScheme::Bdf2 : UnsteadyScheme::Bdf1,
                                    dt, dt_prev);
    dts.u_n = &u_n;
    dts.u_nm1 = use_bdf2 ? &u_nm1 : nullptr;
    const auto rep = solver.solve(mesh, gas, eq, u, nullptr, nullptr, &dts);
    if (rep.aborted) {
      std::cerr << "CPU vortex aborted at step " << it + 1 << "\n";
      std::exit(2);
    }
    u_nm1 = std::move(u_n);
    dt_prev = dt;
  }
  return u;
}

#ifdef RANS_ENABLE_CUDA
StateField run_gpu_vortex(const Mesh& mesh, const IdealGas& gas, const StateField& u0,
                          int nt, double dt) {
  const FreestreamState fs{1.0, 1.0, kUinf, kVinf, 0.0};
  std::vector<cuda::BoundaryPatchDesc> bcs{
      {"zmin", cuda::BcKind::SlipWall, fs, 1.0, 1.0, 0.0, 0.0, 0.0},
      {"zmax", cuda::BcKind::SlipWall, fs, 1.0, 1.0, 0.0, 0.0, 0.0},
  };
  cuda::DeviceMesh dm = cuda::DeviceMesh::upload(mesh, bcs, true);
  cuda::ResidualConfig rcfg;
  rcfg.gamma = gas.gamma();
  rcfg.R = gas.R();
  rcfg.Pr = gas.Pr();
  rcfg.first_order = false;
  rcfg.limiter = cuda::LimiterKind::None;
  rcfg.muscl_kappa = 1.0 / 3.0;
  rcfg.bnd_grad_extrap = true;
  rcfg.flux = cuda::FluxKind::Slau;
  rcfg.enable_viscous = false;
  cuda::CudaResidualEvaluator eval(dm, rcfg);

  cuda::LineSgsConfig lcfg;
  lcfg.nsweeps = 2;
  cuda::CudaLineSgsPreconditioner precond(dm, gas.gamma(), gas.R(), lcfg);

  cuda::CoupledNkConfig cfg;
  cfg.max_steps = 25;
  cfg.residual_tol = 1.0e-12;
  cfg.inner_rel_tol = 1.0e-11;
  cfg.cfl0 = 1.0e6;
  cfg.cfl_max = 1.0e10;
  cfg.gmres_restart = 40;
  cfg.gmres_max_iter = 40;
  cfg.gmres_tol = 1.0e-4;
  cfg.precond_mode = cuda::CoupledPrecondKind::CoupledLineSgs;
  cuda::CudaCoupledNewtonKrylovSolver solver(eval, precond, nullptr, cfg);

  StateField u = u0;
  StateField u_nm1 = u0;
  double dt_prev = 0.0;
  for (int it = 0; it < nt; ++it) {
    const bool use_bdf2 = (it > 0);
    StateField u_n = u;
    if (use_bdf2) {
      extrapolate_initial_guess(gas, dt, dt_prev, u_n, u_nm1, u, nullptr, nullptr, nullptr);
    }
    DualTimeState dts{};
    dts.coeffs = compute_bdf_coeffs(use_bdf2 ? UnsteadyScheme::Bdf2 : UnsteadyScheme::Bdf1,
                                    dt, dt_prev);
    dts.u_n = &u_n;
    dts.u_nm1 = use_bdf2 ? &u_nm1 : nullptr;
    const auto rep = solver.solve(u, nullptr, &dts);
    if (rep.aborted) {
      std::cerr << "GPU vortex aborted at step " << it + 1 << "\n";
      std::exit(2);
    }
    u_nm1 = std::move(u_n);
    dt_prev = dt;
  }
  return u;
}
#endif

}  // namespace

int main() {
  const IdealGas gas(kGamma, kRgas, 0.72);
  const double t_period = kL / kUinf;  // 20.0 (1 full periodic advection)

  // 1. Coarse 16x16x1: CPU vs GPU parity + global conservation
  BoxSpec sp16;
  sp16.nx = 16;
  sp16.ny = 16;
  sp16.nz = 1;
  sp16.lx = kL;
  sp16.ly = kL;
  sp16.lz = 1.0;
  sp16.periodic_axes = {true, true, false};
  const Mesh m16 = BoxMeshGenerator(sp16).build();
  const StateField u0_16 = make_vortex_state(m16, gas, 0.5 * kL, 0.5 * kL);
  const auto s0_16 = global_integrals(m16, u0_16);

  const int nt16 = 32;
  const double dt16 = t_period / nt16;
  const StateField u_cpu_16 = run_cpu_vortex(m16, gas, u0_16, nt16, dt16);
  const double cons_cpu_16 = max_conservation_drift(s0_16, global_integrals(m16, u_cpu_16));
  const double err_cpu_16 = l2_rho_error(m16, u_cpu_16, u0_16);

  std::cout << std::setprecision(6)
            << "[U2 Vortex 16x16] CPU: L2(rho)=" << err_cpu_16
            << " cons_drift=" << cons_cpu_16 << "\n";
  if (cons_cpu_16 > 1.0e-10) {
    std::cerr << "FAIL: CPU global conservation drift too large: " << cons_cpu_16 << "\n";
    return 1;
  }

#ifdef RANS_ENABLE_CUDA
  const StateField u_gpu_16 = run_gpu_vortex(m16, gas, u0_16, nt16, dt16);
  const double cons_gpu_16 = max_conservation_drift(s0_16, global_integrals(m16, u_gpu_16));
  const double err_gpu_16 = l2_rho_error(m16, u_gpu_16, u0_16);
  const double parity_16 = max_rel_state_diff(u_cpu_16, u_gpu_16);
  std::cout << "[U2 Vortex 16x16] GPU: L2(rho)=" << err_gpu_16
            << " cons_drift=" << cons_gpu_16 << " cpu_gpu_parity=" << parity_16 << "\n";
  if (cons_gpu_16 > 1.0e-10 || parity_16 > 1.0e-10) {
    std::cerr << "FAIL: GPU 16x16 conservation/parity failed\n";
    return 1;
  }

  // 2. Refined 32x32x1 -> 64x64x1 on GPU: 2nd-order space-time convergence + amplitude & phase preservation
  auto run_gpu_level = [&](int n, int nt) {
    BoxSpec sp = sp16;
    sp.nx = n;
    sp.ny = n;
    const Mesh m = BoxMeshGenerator(sp).build();
    const StateField u0 = make_vortex_state(m, gas, 0.5 * kL, 0.5 * kL);
    const auto s0 = global_integrals(m, u0);
    const StateField u1 = run_gpu_vortex(m, gas, u0, nt, t_period / nt);
    const double cons = max_conservation_drift(s0, global_integrals(m, u1));
    const double err = l2_rho_error(m, u1, u0);
    double pmin0 = 1.0e30, pmin1 = 1.0e30;
    long long cmin1 = 0;
    for (long long c = 0; c < m.n_cells; ++c) {
      const double p0 = gas.to_primitive(u0[static_cast<std::size_t>(c)], c).p;
      const double p1 = gas.to_primitive(u1[static_cast<std::size_t>(c)], c).p;
      pmin0 = std::min(pmin0, p0);
      if (p1 < pmin1) {
        pmin1 = p1;
        cmin1 = c;
      }
    }
    const double dp_ratio = (1.0 - pmin1) / std::max(1.0 - pmin0, 1.0e-30);
    const double x_core = m.cell_centroid[3 * static_cast<std::size_t>(cmin1) + 0];
    const double y_core = m.cell_centroid[3 * static_cast<std::size_t>(cmin1) + 1];
    const double core_dist = std::hypot(x_core - 0.5 * kL, y_core - 0.5 * kL);
    return std::array<double, 4>{err, cons, dp_ratio, core_dist};
  };

  const auto r32 = run_gpu_level(32, 64);
  const auto r64 = run_gpu_level(64, 128);
  const double order = std::log2(r32[0] / std::max(r64[0], 1.0e-30));
  const double dx64 = kL / 64.0;

  std::cout << "[U2 Vortex 32x32] GPU: L2(rho)=" << r32[0]
            << " cons_drift=" << r32[1] << " dp_preserve=" << r32[2] << "\n";
  std::cout << "[U2 Vortex 64x64] GPU: L2(rho)=" << r64[0]
            << " order=" << order << " cons_drift=" << r64[1]
            << " dp_preserve=" << r64[2] << " core_err=" << r64[3]
            << " (dx=" << dx64 << ")\n";

  if (r32[1] > 1.0e-10 || r64[1] > 1.0e-10 || order < 1.85 || r64[2] < 0.90 ||
      r64[3] > 1.5 * dx64) {
    std::cerr << "FAIL: U2 vortex accuracy/preservation gate failed\n";
    return 1;
  }
#endif

  std::cout << "urans_vortex_verification: PASS\n";
  return 0;
}
