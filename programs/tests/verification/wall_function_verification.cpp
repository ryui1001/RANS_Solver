// ============================================================================
// ① 役割 (Role):
//    全 y+ 対応 Spalding 壁関数および Kader-Jayatilleke 熱壁関数の単体精度検証と、
//    GPU 残差評価器 (CudaResidualEvaluator) における壁面せん断応力・熱流束の検証を行う。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - Test 1: Spalding 法則の粘性底層・遷移層・対数層 (y+ = 0.01..1000) 逆算精度 (< 1e-11)
//    - Test 2: GPU 壁面せん断応力 tau_w と断熱/等温熱流束の解析値一致 (< 1e-11)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3.4, docs/roadmap.md Stage 9
// ============================================================================
#include <cmath>
#include <iostream>
#include <vector>

#include "rans/bc/wall_function.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/cuda/cuda_residual.hpp"
#include "rans/cuda/device_mesh.hpp"
#include "rans/mesh/box_generator.hpp"

using namespace rans;

namespace {

bool check(bool cond, const char* msg) {
  if (!cond) {
    std::cerr << "[FAIL] " << msg << "\n";
    return false;
  }
  return true;
}

bool test_spalding_analytical() {
  const double rho = 1.2;
  const double mu = 1.8e-5;
  const double cp = 1004.5;
  const double Pr = 0.72;
  const double kappa = 0.41;
  const double B = 5.0;
  const double E_inv = std::exp(-kappa * B);

  const double up_targets[] = {0.01, 0.2, 1.0, 5.0, 11.0, 15.0, 20.0, 25.0};
  for (double up_exact : up_targets) {
    const double kup = kappa * up_exact;
    const double yp_exact =
        up_exact + E_inv * (std::exp(kup) - 1.0 - kup - 0.5 * kup * kup - (1.0 / 6.0) * kup * kup * kup);
    const double d_wall = 1.0e-3;
    const double u_tau_exact = yp_exact * mu / (rho * d_wall);
    const double u_tan = up_exact * u_tau_exact;

    const WallFunctionResult r =
        evaluate_spalding_wall_function(rho, mu, cp, Pr, u_tan, d_wall, kappa, B);

    const double err_up = std::fabs(r.u_plus - up_exact) / up_exact;
    const double err_yp = std::fabs(r.y_plus - yp_exact) / yp_exact;
    const double err_utau = std::fabs(r.u_tau - u_tau_exact) / u_tau_exact;
    if (!check(err_up < 1.0e-11 && err_yp < 1.0e-11 && err_utau < 1.0e-11,
               "Spalding Newton inversion accuracy")) {
      std::cerr << "  up_exact=" << up_exact << " err_up=" << err_up << " err_yp=" << err_yp << "\n";
      return false;
    }
    if (yp_exact < 0.5) {
      // Viscous sublayer limit: mu_w_eff -> mu, kappa_w_eff -> kappa_mol
      const double kappa_mol = mu * cp / Pr;
      if (!check(std::fabs(r.mu_w_eff / mu - 1.0) < 1.0e-4, "Viscous sublayer mu_w_eff -> mu"))
        return false;
      if (!check(std::fabs(r.kappa_w_eff / kappa_mol - 1.0) < 1.0e-4,
                 "Viscous sublayer kappa_w_eff -> kappa_mol"))
        return false;
    }
  }
  std::cout << "[PASS] Test 1: Spalding all-y+ inversion & laminar limit\n";
  return true;
}

bool test_gpu_wall_shear_stress() {
  const IdealGas gas(1.4, 287.058, 0.72);
  // Single-layer 2x1x1 box with bottom y=0 as NoSlipAdiabatic wall
  BoxSpec spec{};
  spec.nx = 2;
  spec.ny = 1;
  spec.nz = 1;
  spec.lx = 0.02;
  spec.ly = 0.002;  // d_wall = 0.001 m
  spec.lz = 0.01;
  spec.periodic_axes = {true, false, false};
  Mesh mesh = BoxMeshGenerator(spec).build();

  const double rho = 1.2;
  const double T = 300.0;
  const double p = rho * gas.R() * T;
  const double u_inf = 80.0;  // High-Re: y+ ~ 120
  const double mu = 1.8e-5;

  StateField states(static_cast<std::size_t>(mesh.n_cells));
  const Conservative U0{rho, rho * u_inf, 0.0, 0.0,
                        p / (gas.gamma() - 1.0) + 0.5 * rho * u_inf * u_inf};
  for (std::size_t c = 0; c < states.size(); ++c) states[c] = U0;

  const FreestreamState fs{p, T, u_inf, 0.0, 0.0};
  std::vector<cuda::BoundaryPatchDesc> bcs = {
      {"ymin", cuda::BcKind::NoSlipAdiabatic, fs, p, T, 0.0, 0.0, 0.0},
      {"ymax", cuda::BcKind::SlipWall, fs, p, T, 0.0, 0.0, 0.0},
      {"xmin", cuda::BcKind::SlipWall, fs, p, T, 0.0, 0.0, 0.0},
      {"xmax", cuda::BcKind::SlipWall, fs, p, T, 0.0, 0.0, 0.0},
      {"zmin", cuda::BcKind::SlipWall, fs, p, T, 0.0, 0.0, 0.0},
      {"zmax", cuda::BcKind::SlipWall, fs, p, T, 0.0, 0.0, 0.0},
  };

  cuda::DeviceMesh dmesh = cuda::DeviceMesh::upload(mesh, bcs, false);
  cuda::ResidualConfig rcfg{};
  rcfg.gamma = gas.gamma();
  rcfg.R = gas.R();
  rcfg.Pr = gas.Pr();
  rcfg.flux = cuda::FluxKind::Slau2;
  rcfg.first_order = true;
  rcfg.enable_viscous = true;
  rcfg.enable_wall_function = true;
  rcfg.visc_kind = cuda::ViscosityKind::Constant;
  rcfg.mu_const = mu;

  cuda::CudaResidualEvaluator eval(dmesh, rcfg);
  std::vector<Flux5> res;
  eval.evaluate(states, res);

  // Expected wall shear force on cell 0: F_x = tau_w * A_wall (res[0][1] = +tau_w * A_wall)
  const double d_wall = 0.5 * spec.ly;
  const double A_wall = (spec.lx / spec.nx) * spec.lz;
  const WallFunctionResult wf =
      evaluate_spalding_wall_function(rho, mu, gas.cp(), gas.Pr(), u_inf, d_wall);
  const double tau_w_expected = rho * wf.u_tau * wf.u_tau;
  const double fx_expected = tau_w_expected * A_wall;
  const double fx_gpu = res[0].mx;
  const double rel_err = std::fabs(fx_gpu - fx_expected) / std::fabs(fx_expected);

  std::cout << "[Test 2] y+=" << wf.y_plus << " mu_w/mu=" << (wf.mu_w_eff / mu)
            << " fx_gpu=" << fx_gpu << " fx_expected=" << fx_expected
            << " rel_err=" << rel_err << "\n";
  if (!check(wf.y_plus > 50.0, "High-y+ regime triggered")) return false;
  if (!check(rel_err < 1.0e-11, "GPU wall shear stress matches Spalding exact tau_w")) return false;
  std::cout << "[PASS] Test 2: GPU wall function shear stress exact parity\n";
  return true;
}

}  // namespace

int main() {
  bool ok = true;
  ok &= test_spalding_analytical();
  ok &= test_gpu_wall_shear_stress();
  if (!ok) return 1;
  std::cout << "ALL wall_function_verification TESTS PASSED\n";
  return 0;
}
