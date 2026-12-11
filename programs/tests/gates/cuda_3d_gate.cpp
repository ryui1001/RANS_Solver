// ============================================================================
// ① 役割 (Role):
//    真の 3D 格子（3D Box・bump3d Hex CGNS・bump3d Tet CGNS）における
//    CPU vs GPU 残差機械精度一致（InflowTotal 含む）および GPU 3D 連成 JFNK 収束 Gate テスト。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - 3D Box (InflowTotal + OutflowPressure + NoSlipAdiabatic + SlipWall) CPU/GPU 一致
//    - 3D bump3d Hex (3520 cells) SA-neg (NV=6) / SST k-ln(omega) (NV=7) CPU/GPU 一致
//    - 3D bump3d Tet SA-neg (NV=6) CPU/GPU 一致
//    - 3D bump3d Hex GPU SA-neg 連成 JFNK 収束検証
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §6
// ============================================================================
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/cuda/cuda_coupled_nk.hpp"
#include "rans/cuda/cuda_line_sgs.hpp"
#include "rans/cuda/cuda_residual.hpp"
#include "rans/cuda/cuda_turb_transport.hpp"
#include "rans/cuda/device_mesh.hpp"
#include "rans/flux/slau_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/cgns_reader.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/turb/sa_model.hpp"
#include "rans/turb/scalar_reconstructor.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/sst_model.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

#define GATE_CHECK(cond)                                                     \
  do {                                                                       \
    if (!(cond)) {                                                           \
      std::cerr << "FAIL at " << __FILE__ << ":" << __LINE__ << ": " #cond   \
                << "\n";                                                     \
      std::exit(1);                                                          \
    }                                                                        \
  } while (0)

namespace {

using namespace rans;

double rel_l2_flux5(const std::vector<Flux5>& a, const std::vector<Flux5>& b) {
  double num = 0.0, den = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    const double d0 = a[i].mass - b[i].mass;
    const double d1 = a[i].mx - b[i].mx;
    const double d2 = a[i].my - b[i].my;
    const double d3 = a[i].mz - b[i].mz;
    const double d4 = a[i].energy - b[i].energy;
    num += d0 * d0 + d1 * d1 + d2 * d2 + d3 * d3 + d4 * d4;
    den += a[i].mass * a[i].mass + a[i].mx * a[i].mx + a[i].my * a[i].my +
           a[i].mz * a[i].mz + a[i].energy * a[i].energy;
  }
  return std::sqrt(num / std::max(den, 1e-30));
}

double rel_l2_scalar(const double* a, const double* b, std::size_t n) {
  double num = 0.0, den = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double d = a[i] - b[i];
    num += d * d;
    den += a[i] * a[i];
  }
  return std::sqrt(num / std::max(den, 1e-30));
}

std::string find_bump3d_dir() {
  const std::vector<std::string> candidates = {
      "datasets/benchmarks/nasa_tmr/bump3d",
      "../datasets/benchmarks/nasa_tmr/bump3d",
      "../../datasets/benchmarks/nasa_tmr/bump3d",
  };
  for (const auto& dir : candidates) {
    if (std::filesystem::exists(dir + "/grid5x45x21_vol.cgns")) return dir;
  }
  return {};
}

StateField make_perturbed_3d_state(const Mesh& mesh, const IdealGas& gas,
                                   const FreestreamState& fs) {
  const double rho_inf = fs.p / (gas.R() * fs.T);
  const double a_inf = std::sqrt(gas.gamma() * gas.R() * fs.T);
  StateField states(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t ci = static_cast<std::size_t>(c);
    const double x = mesh.cell_centroid[3 * ci + 0];
    const double y = mesh.cell_centroid[3 * ci + 1];
    const double z = mesh.cell_centroid[3 * ci + 2];
    const double s = std::sin(2.0 * x + 3.0 * y - 4.0 * z);
    const double c1 = std::cos(1.5 * x - 2.5 * y + 3.5 * z);
    const double rho = rho_inf * (1.0 + 0.04 * s);
    const double u = fs.u * (1.0 + 0.05 * c1);
    const double v = fs.u * 0.06 * s;
    const double w = fs.u * 0.05 * (s - c1);
    const double T = fs.T * (1.0 + 0.03 * c1);
    const double p = rho * gas.R() * T;
    states[ci] = gas.to_conservative(Primitive{rho, u, v, w, p, T, a_inf});
  }
  return states;
}

void classify_bump3d_bcs(const Mesh& mesh, const FreestreamState& fs, double sa_ratio,
                         double k_inf, double w_inf, bool sst_log_omega,
                         BoundarySet& cpu_bcs,
                         std::vector<cuda::BoundaryPatchDesc>& gpu_bcs,
                         TurbBcSet& cpu_tbc0, TurbBcSet& cpu_tbc1,
                         std::vector<cuda::TurbPatchDesc>& gpu_tbc0,
                         std::vector<cuda::TurbPatchDesc>& gpu_tbc1,
                         std::vector<std::string>& wall_patches,
                         bool is_sst) {
  for (const BoundaryPatch& p : mesh.patches) {
    const std::string& n = p.name;
    if (n.rfind("4000_", 0) == 0 || n == "viscous_solid") {
      wall_patches.push_back(n);
      cpu_bcs.add(n, std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
      gpu_bcs.push_back({n, cuda::BcKind::NoSlipAdiabatic, fs, fs.p, fs.T, 0.0, 0.0, 0.0});
      cpu_tbc0.add(n, std::make_unique<TurbWallZeroBc>());
      gpu_tbc0.push_back({n, cuda::TurbBcKind::WallZero, 0.0});
      if (is_sst) {
        if (sst_log_omega) {
          cpu_tbc1.add(n, std::make_unique<TurbWallLogOmegaBc>(SstModel::kBeta1));
          gpu_tbc1.push_back({n, cuda::TurbBcKind::WallLogOmega, SstModel::kBeta1});
        } else {
          cpu_tbc1.add(n, std::make_unique<TurbWallOmegaBc>(SstModel::kBeta1));
          gpu_tbc1.push_back({n, cuda::TurbBcKind::WallOmega, SstModel::kBeta1});
        }
      }
    } else if (n.rfind("7011_", 0) == 0 || n == "subsonic_inflow_pt") {
      cpu_bcs.add(n, std::make_unique<SubsonicInflowBc>(fs, InflowMode::TotalConditions));
      gpu_bcs.push_back({n, cuda::BcKind::InflowTotal, fs, fs.p, fs.T, 0.0, 0.0, 0.0});
      if (is_sst) {
        cpu_tbc0.add(n, std::make_unique<TurbInletFixedBc>(k_inf));
        gpu_tbc0.push_back({n, cuda::TurbBcKind::InletFixed, k_inf});
        const double win = sst_log_omega ? std::log(w_inf) : w_inf;
        cpu_tbc1.add(n, std::make_unique<TurbInletFixedBc>(win));
        gpu_tbc1.push_back({n, cuda::TurbBcKind::InletFixed, win});
      } else {
        cpu_tbc0.add(n, std::make_unique<TurbInletRatioBc>(sa_ratio));
        gpu_tbc0.push_back({n, cuda::TurbBcKind::InletRatio, sa_ratio});
      }
    } else if (n.rfind("5051_", 0) == 0 || n == "back_pressure") {
      cpu_bcs.add(n, std::make_unique<SubsonicOutflowBc>(fs.p));
      gpu_bcs.push_back({n, cuda::BcKind::OutflowPressure, fs, fs.p, fs.T, 0.0, 0.0, 0.0});
    } else {
      cpu_bcs.add(n, std::make_unique<SlipWallBc>());
      gpu_bcs.push_back({n, cuda::BcKind::SlipWall, fs, fs.p, fs.T, 0.0, 0.0, 0.0});
    }
  }
}

void test_box3d_inflow_total_parity() {
  IdealGas gas(1.4, 287.05, 0.72);
  const double T_inf = 300.0;
  const double a_inf = std::sqrt(gas.gamma() * gas.R() * T_inf);
  const double u_inf = 0.25 * a_inf;
  const FreestreamState fs{101325.0, T_inf, u_inf, 0.02 * a_inf, -0.01 * a_inf};

  BoxSpec bspec;
  bspec.nx = 6;
  bspec.ny = 5;
  bspec.nz = 4;
  bspec.lx = 1.0;
  bspec.ly = 0.6;
  bspec.lz = 0.5;
  Mesh mesh = BoxMeshGenerator(bspec).build();
  StateField states = make_perturbed_3d_state(mesh, gas, fs);

  BoundarySet cpu_bcs;
  cpu_bcs.add("xmin", std::make_unique<SubsonicInflowBc>(fs, InflowMode::TotalConditions));
  cpu_bcs.add("xmax", std::make_unique<SubsonicOutflowBc>(fs.p));
  cpu_bcs.add("zmin", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
  cpu_bcs.add("zmax", std::make_unique<SlipWallBc>());
  cpu_bcs.add("ymin", std::make_unique<SlipWallBc>());
  cpu_bcs.add("ymax", std::make_unique<SlipWallBc>());

  std::vector<cuda::BoundaryPatchDesc> gpu_bcs = {
      {"xmin", cuda::BcKind::InflowTotal, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
      {"xmax", cuda::BcKind::OutflowPressure, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
      {"zmin", cuda::BcKind::NoSlipAdiabatic, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
      {"zmax", cuda::BcKind::SlipWall, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
      {"ymin", cuda::BcKind::SlipWall, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
      {"ymax", cuda::BcKind::SlipWall, fs, fs.p, fs.T, 0.0, 0.0, 0.0},
  };

  EquationSystem eq(
      std::make_unique<InviscidTerm>(
          std::make_unique<MusclReconstructor>(std::make_unique<VenkatakrishnanLimiter>(1.0),
                                               1.0 / 3.0, false, true),
          std::make_unique<SlauFlux>()),
      std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                    std::make_unique<SutherlandViscosity>(1.716e-5, 273.15, 110.4),
                                    std::make_unique<LaminarModel>()),
      nullptr, std::move(cpu_bcs), std::make_unique<SteadyLocalTimeTerm>(10.0));
  ResidualWorkspace ws;
  ws.resize(static_cast<std::size_t>(mesh.n_cells), mesh.faces.size());
  eq.evaluate_residual_only(mesh, gas, states, ws);

  cuda::DeviceMesh dm = cuda::DeviceMesh::upload(mesh, gpu_bcs, true);
  cuda::ResidualConfig rcfg;
  rcfg.gamma = gas.gamma();
  rcfg.R = gas.R();
  rcfg.Pr = gas.Pr();
  rcfg.flux = cuda::FluxKind::Slau;
  rcfg.limiter = cuda::LimiterKind::Venkatakrishnan;
  rcfg.vk_k = 1.0;
  rcfg.enable_viscous = true;
  rcfg.visc_kind = cuda::ViscosityKind::Sutherland;
  cuda::CudaResidualEvaluator eval(dm, rcfg);
  std::vector<Flux5> gpu_res;
  eval.evaluate(states, gpu_res);

  const double err = rel_l2_flux5(ws.residual, gpu_res);
  std::cout << "[3D Box InflowTotal] mean_rel_L2=" << err << "\n";
  GATE_CHECK(err < 1e-12);
}

void test_bump3d_parity_and_solve(const std::string& cgns_path, const char* tag,
                                  bool is_sst, bool run_gpu_solve) {
  IdealGas gas(1.4, 287.05, 0.72);
  const double T_inf = 300.0;
  const double a_inf = std::sqrt(gas.gamma() * gas.R() * T_inf);
  const double u_inf = 0.2 * a_inf;
  const double mu_suth = 1.716e-5 * std::pow(T_inf / 273.15, 1.5) *
                         (273.15 + 110.4) / (T_inf + 110.4);
  const double rho_inf = 3.0e6 * mu_suth / (u_inf * 1.0);
  const double p_inf = rho_inf * gas.R() * T_inf;
  const double nu_inf = mu_suth / rho_inf;
  const FreestreamState fs{p_inf, T_inf, u_inf, 0.0, 0.0};

  Mesh mesh = CgnsMeshReader(cgns_path).build();
  mesh.validate();

  const double sa_ratio = 3.0;
  const double k_inf = 9.0e-9 * a_inf * a_inf;
  const double w_inf = 1.0e-6 * rho_inf * a_inf * a_inf / mu_suth;
  const double omega_floor = std::max(SstModel::kMinOmega, 0.01 * w_inf);

  BoundarySet cpu_bcs;
  std::vector<cuda::BoundaryPatchDesc> gpu_bcs;
  TurbBcSet cpu_tbc0, cpu_tbc1;
  std::vector<cuda::TurbPatchDesc> gpu_tbc0, gpu_tbc1;
  std::vector<std::string> wall_patches;
  classify_bump3d_bcs(mesh, fs, sa_ratio, k_inf, w_inf, true, cpu_bcs, gpu_bcs,
                      cpu_tbc0, cpu_tbc1, gpu_tbc0, gpu_tbc1, wall_patches, is_sst);

  WallDistance wd({.wall_patch_names = wall_patches, .n_candidate_faces = 12});
  const WallDistanceField& wf = wd.compute(mesh);
  wf.check_all_defined(tag);

  StateField states = make_perturbed_3d_state(mesh, gas, fs);
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  TurbField turb;
  turb.resize(nc, is_sst ? 2 : 1);
  for (std::size_t c = 0; c < nc; ++c) {
    const double x = mesh.cell_centroid[3 * c + 0];
    const double z = mesh.cell_centroid[3 * c + 2];
    const double s = 0.2 * std::sin(3.0 * x + 5.0 * z);
    if (!is_sst) {
      turb.scalar(0)[c] = sa_ratio * nu_inf * (1.0 + s);
    } else {
      turb.scalar(0)[c] = k_inf * (1.0 + s);
      turb.scalar(1)[c] = std::log(w_inf * (1.0 + 0.1 * s));
    }
  }

  std::unique_ptr<TurbulenceModel> tmodel;
  std::unique_ptr<SaModel> sa_src;
  std::unique_ptr<SstModel> sst_src;
  if (!is_sst) {
    tmodel = std::make_unique<SaModel>(turb, wf, false, true);
    sa_src = std::make_unique<SaModel>(turb, wf, false, true);
  } else {
    tmodel = std::make_unique<SstModel>(turb, wf, omega_floor, true);
    sst_src = std::make_unique<SstModel>(turb, wf, omega_floor, true);
  }

  EquationSystem eq(
      std::make_unique<InviscidTerm>(
          std::make_unique<MusclReconstructor>(std::make_unique<VenkatakrishnanLimiter>(1.0),
                                               1.0 / 3.0, false, true),
          std::make_unique<SlauFlux>()),
      std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                    std::make_unique<SutherlandViscosity>(1.716e-5, 273.15, 110.4),
                                    std::move(tmodel)),
      nullptr, std::move(cpu_bcs), std::make_unique<SteadyLocalTimeTerm>(10.0));
  ResidualWorkspace ws;
  ws.resize(nc, mesh.faces.size());
  eq.evaluate_residual_only(mesh, gas, states, ws);

  ScalarTransport transport(mesh, gas, wf, std::make_unique<FirstOrderScalarReconstructor>());
  std::vector<Primitive> prim(nc);
  for (std::size_t c = 0; c < nc; ++c) prim[c] = gas.to_primitive(states[c]);
  std::vector<double> cpu_rt0, cpu_rt1;
  if (!is_sst) {
    transport.set_source(sa_src.get());
    transport.set_bc(&cpu_tbc0);
    cpu_rt0 = transport.residual_cells(turb, prim, eq.viscous()->mu_mol(), 0);
  } else {
    transport.set_multi_source(sst_src.get());
    transport.set_bc(0, &cpu_tbc0);
    transport.set_bc(1, &cpu_tbc1);
    cpu_rt0 = transport.residual_cells(turb, prim, eq.viscous()->mu_mol(), 0);
    cpu_rt1 = transport.residual_cells(turb, prim, eq.viscous()->mu_mol(), 1);
  }

  // GPU evaluation
  cuda::DeviceMesh dm = cuda::DeviceMesh::upload(mesh, gpu_bcs, true, &wf, gpu_tbc0, gpu_tbc1);
  cuda::ResidualConfig rcfg;
  rcfg.gamma = gas.gamma();
  rcfg.R = gas.R();
  rcfg.Pr = gas.Pr();
  rcfg.flux = cuda::FluxKind::Slau;
  rcfg.limiter = cuda::LimiterKind::Venkatakrishnan;
  rcfg.vk_k = 1.0;
  rcfg.enable_viscous = true;
  rcfg.visc_kind = cuda::ViscosityKind::Sutherland;
  cuda::CudaResidualEvaluator eval(dm, rcfg);

  cuda::TurbTransportConfig tcfg;
  tcfg.model = is_sst ? cuda::TurbModelKind::Sst : cuda::TurbModelKind::Sa;
  tcfg.sa_use_ft2 = false;
  tcfg.sa_neg = true;
  tcfg.sst_use_log_omega = true;
  tcfg.gamma = gas.gamma();
  tcfg.R = gas.R();
  cuda::CudaTurbTransport gturb(dm, tcfg);

  cuda::LineSgsConfig lcfg;
  lcfg.nsweeps = 1;
  cuda::CudaLineSgsPreconditioner precond(dm, gas.gamma(), gas.R(), lcfg);
  cuda::CoupledNkConfig nk_cfg;
  nk_cfg.max_steps = 25;
  nk_cfg.residual_tol = 1e-6;
  nk_cfg.cfl0 = 10.0;
  nk_cfg.cfl_max = 1e6;
  nk_cfg.gmres_restart = 40;
  nk_cfg.gmres_max_iter = 40;
  nk_cfg.gmres_tol = 1e-2;
  nk_cfg.precond_mode = cuda::CoupledPrecondKind::Decoupled;
  nk_cfg.allow_negative_turb0 = !is_sst;
  cuda::CudaCoupledNewtonKrylovSolver solver(eval, precond, &gturb, nk_cfg);

  std::vector<Flux5> gpu_rmean;
  std::vector<double> gpu_rt_all;
  solver.evaluate_coupled(states, &turb, gpu_rmean, &gpu_rt_all);

  const double err_m = rel_l2_flux5(ws.residual, gpu_rmean);
  const double err_t0 = rel_l2_scalar(cpu_rt0.data(), gpu_rt_all.data(), nc);
  double err_t1 = 0.0;
  if (is_sst) {
    err_t1 = rel_l2_scalar(cpu_rt1.data(), gpu_rt_all.data() + nc, nc);
  }
  std::cout << "[" << tag << "] mean_rel_L2=" << err_m
            << " turb0_rel_L2=" << err_t0
            << (is_sst ? (" turb1_rel_L2=" + std::to_string(err_t1)) : "") << "\n";
  const double mean_tol =
      (std::string(tag).find("tet") != std::string::npos) ? 1e-9 : 1e-12;
  GATE_CHECK(err_m < mean_tol);
  GATE_CHECK(err_t0 < 1e-12);
  if (is_sst) GATE_CHECK(err_t1 < 1e-12);

  if (run_gpu_solve && !is_sst) {
    StateField u0 = make_uniform_field(
        mesh.n_cells, gas.to_conservative(Primitive{rho_inf, u_inf, 0.0, 0.0, p_inf, T_inf, a_inf}));
    // Brief NV=5 laminar warmup to establish wall velocity gradient before SA-neg ignition
    cuda::CoupledNkConfig warm_cfg = nk_cfg;
    warm_cfg.max_steps = 8;
    warm_cfg.cfl0 = 10.0;
    cuda::CudaCoupledNewtonKrylovSolver warm_solver(eval, precond, nullptr, warm_cfg);
    const cuda::CoupledNkReport wrep = warm_solver.solve(u0, nullptr);
    GATE_CHECK(!wrep.aborted);

    TurbField t0;
    t0.resize(nc, 1);
    std::fill(t0.scalar(0).begin(), t0.scalar(0).end(), sa_ratio * nu_inf);
    nk_cfg.cfl0 = 50.0;
    nk_cfg.max_steps = 15;
    cuda::CudaCoupledNewtonKrylovSolver sa_solver(eval, precond, &gturb, nk_cfg);
    const cuda::CoupledNkReport rep = sa_solver.solve(u0, &t0);
    const double ratio = rep.final_residual / std::max(rep.initial_residual, 1e-30);
    std::cout << "[" << tag << " GPU Solve] steps=" << rep.steps
              << " res=" << rep.initial_residual << "->" << rep.final_residual
              << " ratio=" << ratio << " ms=" << rep.total_ms << "\n";
    GATE_CHECK(!rep.aborted);
    GATE_CHECK(std::isfinite(rep.final_residual));
    GATE_CHECK(ratio < 1e-2);
  }
}

}  // namespace

int main() {
  test_box3d_inflow_total_parity();

  const std::string bump_dir = find_bump3d_dir();
  if (!bump_dir.empty()) {
    test_bump3d_parity_and_solve(bump_dir + "/grid5x45x21_vol.cgns", "bump3d_hex_sa_neg", false, true);
    test_bump3d_parity_and_solve(bump_dir + "/grid5x45x21_vol.cgns", "bump3d_hex_sst_lnw", true, false);
    const std::string tet_path = bump_dir + "/tetgrid5x45x21_vol.cgns";
    if (std::filesystem::exists(tet_path)) {
      test_bump3d_parity_and_solve(tet_path, "bump3d_tet_sa_neg", false, false);
    }
  } else {
    std::cout << "cuda_3d_gate: bump3d dataset not found, ran 3D Box test only\n";
  }

  std::cout << "cuda_3d_gate: ALL CHECKS PASSED\n";
  return 0;
}
