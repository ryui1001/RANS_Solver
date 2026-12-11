// ============================================================================
// ① 役割 (Role):
//    CPU バックエンド（EPYC 7402P）と CUDA バックエンド（RTX A6000 / 3090）の
//    残差評価精度一致・残差評価速度・Newton–Krylov 速度を同一格子で比較する
//    性能・精度検証ベンチマークドライバ（laminar NV=5 / SA-neg NV=6 / SST k-ln(ω) NV=7）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - main(): --model laminar|sa|sst, --nx, --ny, --res-iters, --nk-steps, --gmres-max
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §5
// ============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "blasius_report.hpp"
#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/parallel_for.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/cuda/cuda_coupled_nk.hpp"
#include "rans/cuda/cuda_line_sgs.hpp"
#include "rans/cuda/cuda_macros.hpp"
#include "rans/cuda/cuda_newton_krylov.hpp"
#include "rans/cuda/cuda_residual.hpp"
#include "rans/cuda/cuda_turb_transport.hpp"
#include "rans/cuda/device_mesh.hpp"
#include "rans/flux/slau_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/flat_plate_generator.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/coupled_newton_krylov.hpp"
#include "rans/time/line_sgs_preconditioner.hpp"
#include "rans/time/newton_krylov_integrator.hpp"
#include "rans/turb/sa_model.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/sst_model.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

using namespace rans;
using namespace rans::cuda;
using rans::verif::BlasiusCond;

namespace {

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

EquationSystem make_cpu_eq_with_turb(const Mesh& mesh, const FreestreamState& fs, double mu,
                                     double cfl, std::unique_ptr<TurbulenceModel> turb_model) {
  auto lim = std::make_unique<VenkatakrishnanLimiter>(5.0);
  auto recon = std::make_unique<MusclReconstructor>(std::move(lim), 1.0 / 3.0);
  auto flux = std::make_unique<SlauFlux>();
  auto inv = std::make_unique<InviscidTerm>(std::move(recon), std::move(flux));
  auto grad = std::make_unique<LeastSquaresGradient>(mesh);
  auto visc = std::make_unique<ViscousTerm>(std::move(grad),
                                            std::make_unique<ConstantViscosity>(mu),
                                            std::move(turb_model));
  BoundarySet bcs;
  bcs.add("plate", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
  bcs.add("inflow", std::make_unique<SubsonicInflowBc>(fs, InflowMode::Riemann));
  bcs.add("outflow", std::make_unique<SubsonicOutflowBc>(fs.p));
  bcs.add("farfield", std::make_unique<FarfieldBc>(fs, FarfieldMode::Riemann));
  bcs.add("symmetry", std::make_unique<SlipWallBc>());
  return EquationSystem(std::move(inv), std::move(visc), nullptr, std::move(bcs),
                        std::make_unique<SteadyLocalTimeTerm>(cfl));
}

int run_coupled_bench(const std::string& model, const Mesh& mesh, const IdealGas& gas,
                      const BlasiusCond& cond, const FreestreamState& fs,
                      const std::vector<BoundaryPatchDesc>& patch_descs,
                      int res_iters, int nk_steps, int gmres_max) {
  const bool is_sa = (model == "sa");
  const int ns = is_sa ? 1 : 2;
  const int nv = 5 + ns;
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);

  WallDistance wd_calc(WallDistanceSpec{{"plate"}});
  const WallDistanceField wall_dist = wd_calc.compute(mesh);

  // Smooth boundary-layer initial state for realistic turbulence production/dissipation
  StateField states0(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    const double y = mesh.cell_centroid[3 * c + 1];
    Primitive w{};
    w.rho = cond.rho;
    w.u = cond.U * (0.25 + 0.75 * std::tanh(80.0 * y));
    w.v = 0.0;
    w.w = 0.0;
    w.p = cond.p;
    w.T = cond.T;
    w.a = std::sqrt(gas.gamma() * cond.p / cond.rho);
    states0[c] = gas.to_conservative(w);
  }

  const double k_inf = 1.0e-4 * cond.U * cond.U;
  const double w_inf = 5.0 * cond.U;
  const double lw_inf = std::log(w_inf);

  TurbField turb0;
  turb0.resize(nc, ns);
  if (is_sa) {
    for (std::size_t c = 0; c < nc; ++c) {
      const double y = mesh.cell_centroid[3 * c + 1];
      turb0.scalar(0)[c] = 3.0 * cond.nu * (0.1 + 0.9 * std::tanh(50.0 * y));
    }
  } else {
    for (std::size_t c = 0; c < nc; ++c) {
      const double y = mesh.cell_centroid[3 * c + 1];
      turb0.scalar(0)[c] = k_inf * (0.2 + 0.8 * std::tanh(50.0 * y));
      turb0.scalar(1)[c] = std::log(w_inf * (1.0 + 5.0 * std::exp(-50.0 * y)));
    }
  }

  // CPU setup
  TurbField turb_cpu = turb0;
  std::unique_ptr<SaModel> sa_src;
  std::unique_ptr<SstModel> sst_src;
  std::unique_ptr<TurbulenceModel> turb_for_visc;
  TurbBcSet bc0_cpu, bc1_cpu;
  std::vector<TurbPatchDesc> turb_bc0, turb_bc1;

  if (is_sa) {
    turb_for_visc = std::make_unique<SaModel>(turb_cpu, wall_dist, false, true);
    sa_src = std::make_unique<SaModel>(turb_cpu, wall_dist, false, true);
    bc0_cpu.add("plate", std::make_unique<TurbWallZeroBc>());
    bc0_cpu.add("inflow", std::make_unique<TurbInletRatioBc>(3.0));
    bc0_cpu.add("farfield", std::make_unique<TurbInletRatioBc>(3.0));
    turb_bc0 = {
        {"plate", TurbBcKind::WallZero, 0.0},
        {"inflow", TurbBcKind::InletRatio, 3.0},
        {"farfield", TurbBcKind::InletRatio, 3.0},
    };
  } else {
    turb_for_visc = std::make_unique<SstModel>(turb_cpu, wall_dist, SstModel::kMinOmega, true);
    sst_src = std::make_unique<SstModel>(turb_cpu, wall_dist, SstModel::kMinOmega, true);
    bc0_cpu.add("plate", std::make_unique<TurbWallZeroBc>());
    bc0_cpu.add("inflow", std::make_unique<TurbInletFixedBc>(k_inf));
    bc0_cpu.add("farfield", std::make_unique<TurbInletFixedBc>(k_inf));
    bc1_cpu.add("plate", std::make_unique<TurbWallLogOmegaBc>(0.075));
    bc1_cpu.add("inflow", std::make_unique<TurbInletFixedBc>(lw_inf, true));
    bc1_cpu.add("farfield", std::make_unique<TurbInletFixedBc>(lw_inf, true));
    turb_bc0 = {
        {"plate", TurbBcKind::WallZero, 0.0},
        {"inflow", TurbBcKind::InletFixed, k_inf},
        {"farfield", TurbBcKind::InletFixed, k_inf},
    };
    turb_bc1 = {
        {"plate", TurbBcKind::WallLogOmega, 0.075},
        {"inflow", TurbBcKind::InletFixed, lw_inf},
        {"farfield", TurbBcKind::InletFixed, lw_inf},
    };
  }

  EquationSystem eq_cpu = make_cpu_eq_with_turb(mesh, fs, cond.mu, 1.0, std::move(turb_for_visc));
  ScalarTransport tr_cpu(mesh, gas, wall_dist, std::make_unique<FirstOrderScalarReconstructor>());
  if (is_sa) {
    tr_cpu.set_source(sa_src.get());
    tr_cpu.set_bc(&bc0_cpu);
  } else {
    tr_cpu.set_multi_source(sst_src.get());
    tr_cpu.set_bc(0, &bc0_cpu);
    tr_cpu.set_bc(1, &bc1_cpu);
  }

  // 1. CPU Coupled Residual Benchmark
  ResidualWorkspace ws_cpu;
  ws_cpu.resize(mesh.n_cells, static_cast<long long>(mesh.faces.size()));
  std::vector<Primitive> prim_cpu(nc);
  auto eval_cpu_once = [&]() {
    eq_cpu.evaluate_residual_only(mesh, gas, states0, ws_cpu);
    for (std::size_t c = 0; c < nc; ++c) prim_cpu[c] = gas.to_primitive(states0[c]);
    std::vector<double> r_last;
    for (int s = 0; s < ns; ++s) {
      r_last = tr_cpu.residual_cells(turb_cpu, prim_cpu, eq_cpu.viscous()->mu_mol(), s);
    }
    return r_last;
  };
  eval_cpu_once();  // warmup
  std::vector<double> r_t0_cpu, r_t1_cpu;
  const auto tc0 = std::chrono::steady_clock::now();
  for (int i = 0; i < res_iters; ++i) {
    eq_cpu.evaluate_residual_only(mesh, gas, states0, ws_cpu);
    for (std::size_t c = 0; c < nc; ++c) prim_cpu[c] = gas.to_primitive(states0[c]);
    r_t0_cpu = tr_cpu.residual_cells(turb_cpu, prim_cpu, eq_cpu.viscous()->mu_mol(), 0);
    if (ns == 2) {
      r_t1_cpu = tr_cpu.residual_cells(turb_cpu, prim_cpu, eq_cpu.viscous()->mu_mol(), 1);
    }
  }
  const double cpu_res_ms =
      1000.0 * std::chrono::duration<double>(std::chrono::steady_clock::now() - tc0).count() /
      res_iters;

  // 2. GPU Coupled Residual Benchmark + Accuracy Check
  const auto tu0 = std::chrono::steady_clock::now();
  DeviceMesh dm = DeviceMesh::upload(mesh, patch_descs, true, &wall_dist, turb_bc0, turb_bc1);
  ResidualConfig rcfg;
  rcfg.gamma = gas.gamma();
  rcfg.R = gas.R();
  rcfg.Pr = gas.Pr();
  rcfg.flux = FluxKind::Slau;
  rcfg.visc_kind = ViscosityKind::Constant;
  rcfg.mu_const = cond.mu;
  rcfg.cfl = 1.0;
  CudaResidualEvaluator gpu_eval(dm, rcfg);
  CudaLineSgsPreconditioner gpu_pc(dm, rcfg.gamma, rcfg.R, {1.0, 1.0, 1});
  TurbTransportConfig tcfg;
  tcfg.model = is_sa ? TurbModelKind::Sa : TurbModelKind::Sst;
  tcfg.sa_use_ft2 = false;
  tcfg.sa_neg = true;
  tcfg.sst_use_log_omega = true;
  tcfg.gamma = gas.gamma();
  tcfg.R = gas.R();
  CudaTurbTransport gpu_turb(dm, tcfg);
  const double upload_ms =
      1000.0 * std::chrono::duration<double>(std::chrono::steady_clock::now() - tu0).count();

  CoupledNkConfig nk_gpu_cfg;
  nk_gpu_cfg.precond_mode = CoupledPrecondKind::Decoupled;
  nk_gpu_cfg.cfl0 = 10.0;
  nk_gpu_cfg.max_steps = nk_steps;
  nk_gpu_cfg.gmres_restart = gmres_max;
  nk_gpu_cfg.gmres_max_iter = gmres_max;
  nk_gpu_cfg.gmres_tol = 1e-2;
  nk_gpu_cfg.allow_negative_turb0 = is_sa;
  nk_gpu_cfg.allow_negative_turb1 = true;

  CudaCoupledNewtonKrylovSolver gpu_nk(gpu_eval, gpu_pc, &gpu_turb, nk_gpu_cfg);

  std::vector<Flux5> r_mean_gpu;
  std::vector<double> r_turb_gpu;
  gpu_nk.evaluate_coupled(states0, &turb0, r_mean_gpu, &r_turb_gpu);

  double mean_err2 = 0.0, mean_ref2 = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    for (int m = 0; m < 5; ++m) {
      const double a = flux_comp(ws_cpu.residual[c], m);
      const double b = flux_comp(r_mean_gpu[c], m);
      mean_err2 += (a - b) * (a - b);
      mean_ref2 += a * a;
    }
  }
  const double mean_rel = std::sqrt(mean_err2 / std::max(mean_ref2, 1e-300));

  double t0_err2 = 0.0, t0_ref2 = 0.0, t1_err2 = 0.0, t1_ref2 = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    const double d0 = r_t0_cpu[c] - r_turb_gpu[c];
    t0_err2 += d0 * d0;
    t0_ref2 += r_t0_cpu[c] * r_t0_cpu[c];
    if (ns == 2) {
      const double d1 = r_t1_cpu[c] - r_turb_gpu[nc + c];
      t1_err2 += d1 * d1;
      t1_ref2 += r_t1_cpu[c] * r_t1_cpu[c];
    }
  }
  const double t0_rel = std::sqrt(t0_err2 / std::max(t0_ref2, 1e-300));
  const double t1_rel = (ns == 2) ? std::sqrt(t1_err2 / std::max(t1_ref2, 1e-300)) : 0.0;

  // Time pure GPU-resident coupled residual evaluation (zero PCIe copy)
  double* d_U_tmp = gpu_eval.d_state_buf();
  gpu_eval.upload_state(states0, d_U_tmp);
  // Use a separate turb device buffer via evaluate_coupled_on_device timing through CudaTurbTransport
  // We benchmark the exact 4-stage GPU-resident sequence with a one-time upload via cudaMalloc?
  // Better: call evaluate_coupled once to warm up, then measure pure GPU-resident stages using
  // CudaResidualEvaluator + CudaTurbTransport directly (no cuda_runtime.h in .cpp).
  // Note: CudaCoupledNewtonKrylovSolver::solve() measures residual_ms internally on pure device calls.
  // For pure residual throughput, run 1-step dummy or measure via evaluate_coupled minus H2D/D2H:
  // Actually let's measure via evaluate_coupled (includes PCIe) AND via solve() residual_ms/matvecs!
  const auto tg0 = std::chrono::steady_clock::now();
  for (int i = 0; i < res_iters; ++i) {
    gpu_nk.evaluate_coupled(states0, &turb0, r_mean_gpu, &r_turb_gpu);
  }
  const double gpu_res_host_ms =
      1000.0 * std::chrono::duration<double>(std::chrono::steady_clock::now() - tg0).count() /
      res_iters;

  std::cout << std::scientific << std::setprecision(3)
            << "[Accuracy NV=" << nv << " (" << model << ")] mean_rel_L2=" << mean_rel
            << ", turb0_rel_L2=" << t0_rel;
  if (ns == 2) std::cout << ", turb1_rel_L2=" << t1_rel;
  std::cout << "\n";
  std::cout << std::fixed << std::setprecision(3)
            << "[Residual (incl. H2D/D2H)] CPU=" << cpu_res_ms
            << " ms/eval | GPU(host-wrap)=" << gpu_res_host_ms
            << " ms/eval (one-time mesh upload=" << upload_ms << " ms)\n";

  // 3. Coupled JFNK Comparison (CPU vs GPU)
  if (nk_steps > 0) {
    StateField st_cpu = states0;
    TurbField tf_cpu = turb0;
    std::unique_ptr<SaModel> sa_src_nk;
    std::unique_ptr<SstModel> sst_src_nk;
    std::unique_ptr<TurbulenceModel> turb_visc_nk;
    if (is_sa) {
      turb_visc_nk = std::make_unique<SaModel>(tf_cpu, wall_dist, false, true);
      sa_src_nk = std::make_unique<SaModel>(tf_cpu, wall_dist, false, true);
    } else {
      turb_visc_nk = std::make_unique<SstModel>(tf_cpu, wall_dist, SstModel::kMinOmega, true);
      sst_src_nk = std::make_unique<SstModel>(tf_cpu, wall_dist, SstModel::kMinOmega, true);
    }
    EquationSystem eq_nk = make_cpu_eq_with_turb(mesh, fs, cond.mu, 1.0, std::move(turb_visc_nk));
    ScalarTransport tr_nk(mesh, gas, wall_dist, std::make_unique<FirstOrderScalarReconstructor>());
    if (is_sa) {
      tr_nk.set_source(sa_src_nk.get());
      tr_nk.set_bc(&bc0_cpu);
    } else {
      tr_nk.set_multi_source(sst_src_nk.get());
      tr_nk.set_bc(0, &bc0_cpu);
      tr_nk.set_bc(1, &bc1_cpu);
    }

    CoupledJfnkConfig cpu_cfg;
    cpu_cfg.n_vars = nv;
    cpu_cfg.precond_mode = CoupledPrecondMode::Decoupled;
    cpu_cfg.cfl0 = 10.0;
    cpu_cfg.max_steps = nk_steps;
    cpu_cfg.allow_negative_turb0 = is_sa;
    cpu_cfg.allow_negative_turb1 = true;
    cpu_cfg.gmres = {.restart = gmres_max, .max_iter = gmres_max, .tol = 1e-2,
                     .parallel_reductions = true};
    CoupledNewtonKrylovSolver cpu_nk(cpu_cfg);
    const auto tnk_c0 = std::chrono::steady_clock::now();
    const CoupledJfnkReport rep_cpu = cpu_nk.solve(mesh, gas, eq_nk, st_cpu, &tr_nk, &tf_cpu);
    const double cpu_nk_ms =
        1000.0 * std::chrono::duration<double>(std::chrono::steady_clock::now() - tnk_c0).count();

    StateField st_gpu = states0;
    TurbField tf_gpu = turb0;
    const CoupledNkReport rep_gpu = gpu_nk.solve(st_gpu, &tf_gpu);

    const double cpu_ms_per_mv = cpu_nk_ms / std::max(1, rep_cpu.total_gmres_matvecs);
    const double gpu_ms_per_mv = rep_gpu.total_ms / std::max(1, rep_gpu.total_matvecs);
    std::cout << "[Coupled JFNK NV=" << nv << " (" << model << ", " << nk_steps << " steps)]\n"
              << "  CPU: total=" << cpu_nk_ms << " ms, steps=" << rep_cpu.steps
              << ", matvecs=" << rep_cpu.total_gmres_matvecs << " (" << cpu_ms_per_mv
              << " ms/matvec), res=" << std::scientific << rep_cpu.initial_residual << " -> "
              << rep_cpu.final_residual << "\n"
              << std::fixed
              << "  GPU: total=" << rep_gpu.total_ms << " ms, steps=" << rep_gpu.steps
              << ", matvecs=" << rep_gpu.total_matvecs << " (" << gpu_ms_per_mv
              << " ms/matvec), res=" << std::scientific << rep_gpu.initial_residual << " -> "
              << rep_gpu.final_residual << "\n"
              << std::fixed
              << "  Speedup (total): " << (cpu_nk_ms / std::max(rep_gpu.total_ms, 1e-6))
              << "x | Speedup (per matvec): " << (cpu_ms_per_mv / std::max(gpu_ms_per_mv, 1e-6))
              << "x\n";
  }
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  std::string model = "laminar";
  int nx = 544;
  int ny = 384;
  int res_iters = 20;
  int nk_steps = 3;
  int gmres_max = 60;
  for (int i = 1; i + 1 < argc; i += 2) {
    const std::string arg = argv[i];
    if (arg == "--model") model = argv[i + 1];
    else if (arg == "--nx") nx = std::stoi(argv[i + 1]);
    else if (arg == "--ny") ny = std::stoi(argv[i + 1]);
    else if (arg == "--res-iters") res_iters = std::stoi(argv[i + 1]);
    else if (arg == "--nk-steps") nk_steps = std::stoi(argv[i + 1]);
    else if (arg == "--gmres-max") gmres_max = std::stoi(argv[i + 1]);
  }
  set_thread_env(max_threads());

  const DeviceInfo dev = query_device(0);
  std::cout << "=== CUDA vs CPU Benchmark (model=" << model << ") ===\n";
  std::cout << "GPU: " << dev.name << " (CC " << dev.cc_major << "." << dev.cc_minor
            << ", " << std::fixed << std::setprecision(1)
            << (dev.total_mem_bytes / (1024.0 * 1024.0 * 1024.0)) << " GB)\n";
  std::cout << "Grid: " << nx << " x " << ny << " (" << (nx * ny) << " cells), CPU threads="
            << max_threads() << "\n";

  BlasiusCond cond{};
  IdealGas gas(1.4, 287.05, 0.72);
  cond.rho = cond.p / (cond.R * cond.T);
  cond.mu = cond.rho * cond.nu;
  FlatPlateSpec spec;
  spec.nx = nx;
  spec.ny = ny;
  spec.nz = 1;
  spec.L = cond.L;
  spec.U = cond.U;
  spec.nu = cond.nu;
  spec.eta = blasius_eta_nodes(ny);
  const Mesh mesh = FlatPlateGenerator(spec).build();
  const FreestreamState fs{cond.p, cond.T, cond.U, 0.0, 0.0};

  std::vector<BoundaryPatchDesc> patch_descs = {
      {"plate", BcKind::NoSlipAdiabatic, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
      {"inflow", BcKind::InflowRiemann, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
      {"outflow", BcKind::OutflowPressure, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
      {"farfield", BcKind::FarfieldRiemann, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
      {"symmetry", BcKind::SlipWall, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
  };

  if (model == "sa" || model == "sst") {
    return run_coupled_bench(model, mesh, gas, cond, fs, patch_descs, res_iters, nk_steps,
                             gmres_max);
  }

  StateField states0 = make_uniform_field(
      mesh.n_cells, gas.to_conservative(Primitive{cond.rho, cond.U, 0.0, 0.0, cond.p, cond.T, 0.0}));

  // 1. CPU Residual Benchmark (laminar NV=5)
  EquationSystem eq_cpu =
      make_cpu_eq_with_turb(mesh, fs, cond.mu, 8.0, std::make_unique<LaminarModel>());
  ResidualWorkspace ws_cpu;
  ws_cpu.resize(mesh.n_cells, static_cast<long long>(mesh.faces.size()));
  eq_cpu.evaluate_residual_only(mesh, gas, states0, ws_cpu);  // warmup
  const auto tc0 = std::chrono::steady_clock::now();
  for (int i = 0; i < res_iters; ++i) {
    eq_cpu.evaluate_residual_only(mesh, gas, states0, ws_cpu);
  }
  const double cpu_res_ms =
      1000.0 * std::chrono::duration<double>(std::chrono::steady_clock::now() - tc0).count() /
      res_iters;

  // 2. GPU Residual Benchmark + Accuracy Check
  const auto tu0 = std::chrono::steady_clock::now();
  DeviceMesh dm = DeviceMesh::upload(mesh, patch_descs, true);
  ResidualConfig rcfg;
  rcfg.gamma = gas.gamma();
  rcfg.R = gas.R();
  rcfg.Pr = gas.Pr();
  rcfg.flux = FluxKind::Slau;
  rcfg.visc_kind = ViscosityKind::Constant;
  rcfg.mu_const = cond.mu;
  rcfg.cfl = 8.0;
  CudaResidualEvaluator gpu_eval(dm, rcfg);
  const double upload_ms =
      1000.0 * std::chrono::duration<double>(std::chrono::steady_clock::now() - tu0).count();

  gpu_eval.upload_state(states0, gpu_eval.d_state_buf());
  gpu_eval.evaluate_on_device(gpu_eval.d_state_buf(), gpu_eval.d_residual_buf(), true);
  synchronize_device();

  std::vector<Flux5> gpu_res;
  gpu_eval.download_residual(gpu_eval.d_residual_buf(), gpu_res);
  double diff_sq = 0.0, ref_sq = 0.0;
  for (std::size_t c = 0; c < gpu_res.size(); ++c) {
    for (int m = 0; m < 5; ++m) {
      const double a = flux_comp(ws_cpu.residual[c], m);
      const double b = flux_comp(gpu_res[c], m);
      diff_sq += (a - b) * (a - b);
      ref_sq += a * a;
    }
  }
  const double rel_l2 = std::sqrt(diff_sq / std::max(ref_sq, 1e-300));

  const auto tg0 = std::chrono::steady_clock::now();
  for (int i = 0; i < res_iters; ++i) {
    gpu_eval.evaluate_on_device(gpu_eval.d_state_buf(), gpu_eval.d_residual_buf(), false);
  }
  synchronize_device();
  const double gpu_res_ms =
      1000.0 * std::chrono::duration<double>(std::chrono::steady_clock::now() - tg0).count() /
      res_iters;

  std::cout << std::scientific << std::setprecision(3)
            << "[Accuracy] Residual CPU vs GPU rel_L2 = " << rel_l2 << "\n";
  std::cout << std::fixed << std::setprecision(3)
            << "[Residual] CPU = " << cpu_res_ms << " ms/eval | GPU = " << gpu_res_ms
            << " ms/eval | Speedup = " << (cpu_res_ms / gpu_res_ms)
            << "x (one-time H2D upload = " << upload_ms << " ms)\n";

  // 3. Newton-Krylov Comparison (CPU vs GPU)
  if (nk_steps > 0) {
    StateField st_cpu = states0;
    rans::NewtonKrylovConfig nk_cpu_cfg;
    nk_cpu_cfg.gmres.restart = gmres_max;
    nk_cpu_cfg.gmres.max_iter = gmres_max;
    nk_cpu_cfg.gmres.parallel_reductions = true;
    PrecondOptions popt;
    popt.scheme = StreamScheme::RedBlackGS;
    auto integ = std::make_unique<NewtonKrylovIntegrator>(
        nk_cpu_cfg, std::make_unique<LineSgsPreconditioner>(popt));
    NewtonKrylovIntegrator* probe = integ.get();
    Solver solver_cpu(
        mesh, gas,
        make_cpu_eq_with_turb(mesh, fs, cond.mu, 8.0, std::make_unique<LaminarModel>()),
        std::move(integ));
    const auto tnk_c0 = std::chrono::steady_clock::now();
    const StepReport rep_cpu = solver_cpu.run(st_cpu, {.max_steps = nk_steps, .residual_tol = 1e-12});
    const double cpu_nk_ms =
        1000.0 * std::chrono::duration<double>(std::chrono::steady_clock::now() - tnk_c0).count();

    StateField st_gpu = states0;
    CudaLineSgsPreconditioner gpu_pc(dm, rcfg.gamma, rcfg.R, {1.0, 1.0, 1});
    rans::cuda::NewtonKrylovConfig nk_gpu_cfg;
    nk_gpu_cfg.max_steps = nk_steps;
    nk_gpu_cfg.gmres_restart = gmres_max;
    nk_gpu_cfg.gmres_max_iter = gmres_max;
    nk_gpu_cfg.gmres_tol = 1e-2;
    nk_gpu_cfg.ptc_cfl = 8.0;
    nk_gpu_cfg.use_preconditioner = true;
    CudaNewtonKrylovSolver solver_gpu(gpu_eval, gpu_pc, nk_gpu_cfg);
    const NewtonKrylovReport rep_gpu = solver_gpu.run(st_gpu);

    const double cpu_ms_per_mv = cpu_nk_ms / std::max<long long>(1, probe->total_gmres_matvecs());
    const double gpu_ms_per_mv = rep_gpu.total_ms / std::max(1, rep_gpu.total_matvecs);
    std::cout << "[Newton-Krylov (" << nk_steps << " steps)]\n"
              << "  CPU: total=" << cpu_nk_ms << " ms, matvecs=" << probe->total_gmres_matvecs()
              << " (" << cpu_ms_per_mv << " ms/matvec), res=" << std::scientific
              << rep_cpu.initial_residual_l2 << " -> " << rep_cpu.final_residual_l2 << "\n"
              << std::fixed
              << "  GPU: total=" << rep_gpu.total_ms << " ms, matvecs=" << rep_gpu.total_matvecs
              << " (" << gpu_ms_per_mv << " ms/matvec), res=" << std::scientific
              << rep_gpu.initial_res_l2 << " -> " << rep_gpu.final_res_l2 << "\n"
              << std::fixed
              << "       GPU breakdown: residual=" << rep_gpu.residual_ms
              << " ms, precond=" << rep_gpu.precond_ms << " ms, gmres=" << rep_gpu.gmres_ms
              << " ms\n"
              << "  Speedup (total): " << (cpu_nk_ms / rep_gpu.total_ms)
              << "x | Speedup (per matvec): " << (cpu_ms_per_mv / gpu_ms_per_mv) << "x\n";
  }
  return 0;
}
