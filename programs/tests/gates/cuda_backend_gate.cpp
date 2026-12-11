// ============================================================================
// ① 役割 (Role):
//    CUDA バックエンド（DeviceMesh / CudaResidualEvaluator / CudaLineSgsPreconditioner /
//    CudaNewtonKrylovSolver）の統合 Gate テスト。
//    CPU EquationSystem との残差精度一致・FP32 Line-SGS 前処理有効性・
//    GPU 常駐 Newton–Krylov 収束性を一括検証する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - test_residual_parity(): CPU vs GPU 残差相対 L2 誤差 < 1e-12
//    - test_newton_krylov_convergence(): GPU 常駐 Newton–Krylov 残差低下・正値性検証
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §5
// ============================================================================
#include <cmath>
#include <iostream>
#include <memory>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/cuda/cuda_line_sgs.hpp"
#include "rans/cuda/cuda_macros.hpp"
#include "rans/cuda/cuda_newton_krylov.hpp"
#include "rans/cuda/cuda_residual.hpp"
#include "rans/cuda/device_mesh.hpp"
#include "rans/flux/slau_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/flat_plate_generator.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"

namespace {

using namespace rans;
using namespace rans::cuda;

inline double flux_comp(const Flux5& f, int m) {
  switch (m) {
    case 0: return f.mass;
    case 1: return f.mx;
    case 2: return f.my;
    case 3: return f.mz;
    case 4: return f.energy;
  }
  return 0.0;
}

struct TestSetup {
  Mesh mesh;
  IdealGas gas{1.4, 287.05, 0.72};
  FreestreamState fs{};
  double mu = 1.7894e-5;
  StateField states;
  std::vector<BoundaryPatchDesc> patch_descs;
};

TestSetup make_flat_plate_case(int nx, int ny) {
  TestSetup s;
  FlatPlateSpec spec;
  spec.nx = nx;
  spec.ny = ny;
  spec.nz = 1;
  spec.eta = blasius_eta_nodes(ny);
  s.mesh = FlatPlateGenerator(spec).build();
  s.fs.p = 101325.0;
  s.fs.T = 300.0;
  s.fs.u = spec.U;
  s.fs.v = 0.0;
  s.fs.w = 0.0;

  const double rho_inf = s.fs.p / (s.gas.R() * s.fs.T);
  s.mu = rho_inf * spec.nu;
  s.states.resize(static_cast<std::size_t>(s.mesh.n_cells));
  for (long long c = 0; c < s.mesh.n_cells; ++c) {
    const double x = s.mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 0];
    const double y = s.mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
    Primitive w{};
    w.rho = rho_inf * (1.0 + 0.02 * std::sin(8.0 * x) * std::cos(15.0 * y));
    w.u = s.fs.u * (0.25 + 0.75 * std::tanh(80.0 * y));
    w.v = 0.02 * s.fs.u * std::sin(5.0 * x) * std::sin(10.0 * y);
    w.w = 0.0;
    w.p = s.fs.p * (1.0 + 0.01 * std::cos(5.0 * x));
    w.T = w.p / (w.rho * s.gas.R());
    w.a = std::sqrt(s.gas.gamma() * w.p / w.rho);
    s.states[static_cast<std::size_t>(c)] = s.gas.to_conservative(w);
  }

  s.patch_descs = {
      {"plate", BcKind::NoSlipAdiabatic, s.fs, s.fs.p, s.fs.T, 0.0, 0.0, 0.0},
      {"inflow", BcKind::InflowRiemann, s.fs, s.fs.p, s.fs.T, 0.0, 0.0, 0.0},
      {"outflow", BcKind::OutflowPressure, s.fs, s.fs.p, s.fs.T, 0.0, 0.0, 0.0},
      {"farfield", BcKind::FarfieldRiemann, s.fs, s.fs.p, s.fs.T, 0.0, 0.0, 0.0},
      {"symmetry", BcKind::SlipWall, s.fs, s.fs.p, s.fs.T, 0.0, 0.0, 0.0},
  };
  return s;
}

EquationSystem make_cpu_eq(const TestSetup& s) {
  auto lim = std::make_unique<VenkatakrishnanLimiter>(5.0);
  auto recon = std::make_unique<MusclReconstructor>(std::move(lim), 1.0 / 3.0, false, true);
  auto flux = std::make_unique<SlauFlux>();
  auto inv = std::make_unique<InviscidTerm>(std::move(recon), std::move(flux));
  auto grad = std::make_unique<LeastSquaresGradient>(s.mesh);
  auto visc_model = std::make_unique<ConstantViscosity>(s.mu);
  auto turb = std::make_unique<LaminarModel>();
  auto visc = std::make_unique<ViscousTerm>(std::move(grad), std::move(visc_model), std::move(turb));
  BoundarySet bcs;
  bcs.add("plate", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
  bcs.add("inflow", std::make_unique<SubsonicInflowBc>(s.fs, InflowMode::Riemann));
  bcs.add("outflow", std::make_unique<SubsonicOutflowBc>(s.fs.p));
  bcs.add("farfield", std::make_unique<FarfieldBc>(s.fs, FarfieldMode::Riemann));
  bcs.add("symmetry", std::make_unique<SlipWallBc>());
  return EquationSystem(std::move(inv), std::move(visc), nullptr, std::move(bcs),
                        std::make_unique<SteadyLocalTimeTerm>(8.0));
}

bool test_residual_parity() {
  const TestSetup s = make_flat_plate_case(32, 24);
  EquationSystem eq = make_cpu_eq(s);
  ResidualWorkspace ws;
  ws.resize(s.mesh.n_cells, static_cast<long long>(s.mesh.faces.size()));
  eq.evaluate_residual_only(s.mesh, s.gas, s.states, ws);

  DeviceMesh dm = DeviceMesh::upload(s.mesh, s.patch_descs, true);
  ResidualConfig cfg;
  cfg.gamma = s.gas.gamma();
  cfg.R = s.gas.R();
  cfg.Pr = s.gas.Pr();
  cfg.flux = FluxKind::Slau;
  cfg.first_order = false;
  cfg.muscl_kappa = 1.0 / 3.0;
  cfg.limiter = LimiterKind::Venkatakrishnan;
  cfg.vk_k = 5.0;
  cfg.bnd_grad_extrap = true;
  cfg.enable_viscous = true;
  cfg.visc_kind = ViscosityKind::Constant;
  cfg.mu_const = s.mu;
  cfg.cfl = 8.0;

  CudaResidualEvaluator gpu_eval(dm, cfg);
  std::vector<Flux5> gpu_res;
  gpu_eval.evaluate(s.states, gpu_res);

  double diff_sq = 0.0, ref_sq = 0.0, max_rel = 0.0;
  for (std::size_t c = 0; c < gpu_res.size(); ++c) {
    for (int m = 0; m < 5; ++m) {
      const double a = flux_comp(ws.residual[c], m);
      const double b = flux_comp(gpu_res[c], m);
      const double d = std::fabs(a - b);
      diff_sq += d * d;
      ref_sq += a * a;
      const double rel = d / std::max(1.0, std::fabs(a));
      if (rel > max_rel) max_rel = rel;
    }
  }
  const double rel_l2 = std::sqrt(diff_sq / std::max(ref_sq, 1e-300));
  std::cout << "[residual_parity] rel_L2=" << rel_l2 << " max_rel=" << max_rel << "\n";
  return (rel_l2 < 1e-12 && max_rel < 1e-11);
}

bool test_newton_krylov_convergence() {
  // Moderate-Re laminar flat plate where Newton-Krylov converges cleanly in < 20 steps
  TestSetup s = make_flat_plate_case(16, 16);
  const double rho_inf = s.fs.p / (s.gas.R() * s.fs.T);
  s.mu = rho_inf * 2.0e-3;
  // Smooth boundary-layer-like initial velocity with uniform pressure/temperature
  for (long long c = 0; c < s.mesh.n_cells; ++c) {
    const double y = s.mesh.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
    Primitive w{};
    w.rho = rho_inf;
    w.u = s.fs.u * std::tanh(30.0 * y);
    w.v = 0.0;
    w.w = 0.0;
    w.p = s.fs.p;
    w.T = s.fs.T;
    w.a = std::sqrt(s.gas.gamma() * w.p / w.rho);
    s.states[static_cast<std::size_t>(c)] = s.gas.to_conservative(w);
  }

  DeviceMesh dm = DeviceMesh::upload(s.mesh, s.patch_descs, true);
  ResidualConfig cfg;
  cfg.gamma = s.gas.gamma();
  cfg.R = s.gas.R();
  cfg.Pr = s.gas.Pr();
  cfg.flux = FluxKind::Slau;
  cfg.first_order = true;
  cfg.muscl_kappa = 1.0 / 3.0;
  cfg.limiter = LimiterKind::Venkatakrishnan;
  cfg.vk_k = 5.0;
  cfg.bnd_grad_extrap = false;
  cfg.enable_viscous = true;
  cfg.visc_kind = ViscosityKind::Constant;
  cfg.mu_const = s.mu;
  cfg.cfl = 8.0;

  CudaResidualEvaluator gpu_eval(dm, cfg);
  CudaLineSgsPreconditioner gpu_precond(dm, cfg.gamma, cfg.R, {1.0, 1.0, 1});
  rans::cuda::NewtonKrylovConfig nk_cfg;
  nk_cfg.max_steps = 25;
  nk_cfg.gmres_restart = 60;
  nk_cfg.gmres_max_iter = 60;
  nk_cfg.gmres_tol = 1e-3;
  nk_cfg.ptc_cfl = 100.0;
  nk_cfg.use_preconditioner = true;

  CudaNewtonKrylovSolver solver(gpu_eval, gpu_precond, nk_cfg);
  const NewtonKrylovReport rep = solver.run(s.states);
  const double ratio = rep.final_res_l2 / std::max(rep.initial_res_l2, 1e-300);
  std::cout << "[nk_convergence] steps=" << rep.steps << " matvecs=" << rep.total_matvecs
            << " res0=" << rep.initial_res_l2 << " resF=" << rep.final_res_l2
            << " ratio=" << ratio << " time_ms=" << rep.total_ms << "\n";

  bool all_phys = true;
  for (const auto& u : s.states) {
    const Primitive w = s.gas.to_primitive(u);
    if (!(w.rho > 0.0) || !(w.p > 0.0) || !std::isfinite(w.T)) {
      all_phys = false;
      break;
    }
  }
  return all_phys && rep.steps > 0 && ratio < 0.5;
}

}  // namespace

int main() {
  try {
    const DeviceInfo info = query_device(0);
    std::cout << "CUDA Gate on GPU 0: " << info.name << " (CC " << info.cc_major << "."
              << info.cc_minor << ", " << (info.total_mem_bytes / (1024.0 * 1024.0 * 1024.0))
              << " GB)\n";
    if (!test_residual_parity()) {
      std::cerr << "FAIL: test_residual_parity\n";
      return 1;
    }
    if (!test_newton_krylov_convergence()) {
      std::cerr << "FAIL: test_newton_krylov_convergence\n";
      return 1;
    }
    std::cout << "PASS: cuda_backend_gate\n";
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "EXCEPTION: " << e.what() << "\n";
    return 1;
  }
}
