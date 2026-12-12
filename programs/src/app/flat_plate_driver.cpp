// ============================================================================
// ① 役割 (Role):
//    2D/3D 平板境界層ベンチマーク（Blasius / TMR Zero-Pressure-Gradient Flat Plate）の実行ドライバ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::app::run_flat_plate_cli()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, docs/roadmap.md §S5-S6
// ============================================================================
#include "rans/app/flat_plate_driver.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "rans/app/flat_plate_io.hpp"
#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/flux/ausm_flux.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/flux/rusanov_flux.hpp"
#include "rans/flux/shus_flux.hpp"
#include "rans/flux/slau_flux.hpp"
#include "rans/flux/slau2_flux.hpp"
#include "rans/flux/l2roe_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/io/field_dump.hpp"
#include "rans/mesh/flat_plate_generator.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/recon_factory.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/coupled_solver.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/integrator_factory.hpp"
#include "rans/turb/sa_model.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/sst_model.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans::app {
namespace {

struct FlatPlateOpts {
  std::string visc_mode = "constant";
  std::string flux_mode = "roe";
  std::string recon_mode;
  std::string turb_mode = "laminar";
  std::string mean_solver = kDefaultMeanSolver;
  long long nk_warm = 200;
  double turb_inlet_ratio = 3.0;
  std::string out_path;
  std::string field_out;
  std::string wall_law_out;
  double cfl = 8.0;
  long long steps = 200;
  int max_outer = 20;
  int transport_steps_per_outer = 20;
  bool residual_probe = false;
  std::string sa_balance_out;
  int sa_balance_steps = 0;
  int nx = 32;
  int ny = 24;
  bool help = false;
};

int parse_opts(int argc, char** argv, FlatPlateOpts& o) {
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    auto next = [&](const char* flag, std::string& dst) -> bool {
      if (i + 1 >= argc) {
        std::cerr << "missing argument for " << flag << "\n";
        return false;
      }
      dst = argv[++i];
      return true;
    };
    std::string val;
    if (arg == "--viscosity") { if (!next("--viscosity", o.visc_mode)) return 2; }
    else if (arg == "--flux") { if (!next("--flux", o.flux_mode)) return 2; }
    else if (arg == "--recon") {
      if (!next("--recon", o.recon_mode)) return 2;
      if (o.recon_mode.empty()) {
        std::cerr << "invalid --recon: (empty)\n";
        return 2;
      }
    }
    else if (arg == "--mean-solver") { if (!next("--mean-solver", o.mean_solver)) return 2; }
    else if (arg == "--nk-warm") { if (!next("--nk-warm", val)) return 2; o.nk_warm = std::stoll(val); }
    else if (arg == "--turb-inlet-ratio") { if (!next("--turb-inlet-ratio", val)) return 2; o.turb_inlet_ratio = std::stod(val); }
    else if (arg == "--cfl") { if (!next("--cfl", val)) return 2; o.cfl = std::stod(val); }
    else if (arg == "--steps") { if (!next("--steps", val)) return 2; o.steps = std::stoll(val); }
    else if (arg == "--nx") { if (!next("--nx", val)) return 2; o.nx = std::stoi(val); }
    else if (arg == "--ny") { if (!next("--ny", val)) return 2; o.ny = std::stoi(val); }
    else if (arg == "--out") { if (!next("--out", o.out_path)) return 2; }
    else if (arg == "--field-out") { if (!next("--field-out", o.field_out)) return 2; }
    else if (arg == "--wall-law-out") { if (!next("--wall-law-out", o.wall_law_out)) return 2; }
    else if (arg == "--outer-iters") { if (!next("--outer-iters", val)) return 2; o.max_outer = std::stoi(val); }
    else if (arg == "--transport-steps") { if (!next("--transport-steps", val)) return 2; o.transport_steps_per_outer = std::stoi(val); }
    else if (arg == "--residual-probe") o.residual_probe = true;
    else if (arg == "--sa-balance-out") { if (!next("--sa-balance-out", o.sa_balance_out)) return 2; }
    else if (arg == "--sa-balance-steps") { if (!next("--sa-balance-steps", val)) return 2; o.sa_balance_steps = std::stoi(val); }
    else if (arg == "--turb") { if (!next("--turb", o.turb_mode)) return 2; }
    else if (arg == "--help") {
      std::cout << "Usage: flat_plate_main [--viscosity constant|sutherland] "
                   "[--flux roe|rusanov|ausm|shus|slau] [--recon upwind4|muscl2|first] "
                   "[--turb laminar|sa|sst] [--mean-solver lusgs|newton] [--nk-warm 200] "
                   "[--turb-inlet-ratio 3.0] [--cfl 8.0] [--steps 200] [--outer-iters 20] "
                   "[--transport-steps 20] [--residual-probe] [--nx 32] [--ny 24] "
                   "[--out path] [--field-out stem] [--wall-law-out path] "
                   "[--sa-balance-out path] [--sa-balance-steps 0]\n";
      o.help = true;
      return 0;
    } else {
      std::cerr << "unknown option: " << arg << "\n";
      return 2;
    }
  }
  return 0;
}

std::unique_ptr<MolecularViscosity> make_mol_visc(const std::string& mode, double mu0) {
  if (mode == "sutherland") return std::make_unique<SutherlandViscosity>(1.716e-5, 273.15, 110.4);
  return std::make_unique<ConstantViscosity>(mu0);
}

std::unique_ptr<Reconstructor> make_recon(const std::string& mode) {
  if (mode == "muscl2") {
    return std::make_unique<MusclReconstructor>(std::make_unique<VenkatakrishnanLimiter>(1.0));
  }
  if (mode == "first") return std::make_unique<FirstOrderReconstructor>();
  return std::make_unique<Upwind4Reconstructor>();
}

std::unique_ptr<InviscidFlux> make_flux(const std::string& mode) {
  if (mode == "rusanov") return std::make_unique<RusanovFlux>();
  if (mode == "ausm") return std::make_unique<AusmFlux>();
  if (mode == "shus") return std::make_unique<ShusFlux>();
  if (mode == "slau") return std::make_unique<SlauFlux>();
  if (mode == "slau2") return std::make_unique<Slau2Flux>();
  if (mode == "l2roe") return std::make_unique<L2RoeFlux>();
  return std::make_unique<RoeFlux>();
}

BoundarySet make_plate_bcs(const FreestreamState& fs, double p_inf) {
  BoundarySet b;
  b.add("inflow", std::make_unique<SubsonicInflowBc>(fs));
  b.add("outflow", std::make_unique<SubsonicOutflowBc>(p_inf));
  b.add("farfield", std::make_unique<FarfieldBc>(fs));
  b.add("symmetry", std::make_unique<SlipWallBc>());
  b.add("plate", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
  return b;
}

}  // namespace

int run_flat_plate_cli(int argc, char** argv) {
  FlatPlateOpts o;
  const int rc = parse_opts(argc, argv, o);
  if (rc != 0) return rc;
  if (o.help) return 0;

  const std::vector<std::string> solver_modes = mean_solver_modes();
  if (std::find(solver_modes.begin(), solver_modes.end(), o.mean_solver) == solver_modes.end()) {
    std::cerr << "invalid --mean-solver: " << o.mean_solver << "\n";
    return 2;
  }
  if (o.visc_mode != "constant" && o.visc_mode != "sutherland") {
    std::cerr << "invalid --viscosity: " << o.visc_mode << "\n";
    return 2;
  }
  if (o.flux_mode != "roe" && o.flux_mode != "rusanov" && o.flux_mode != "ausm" &&
      o.flux_mode != "shus" && o.flux_mode != "slau" &&
      o.flux_mode != "slau2" && o.flux_mode != "l2roe") {
    std::cerr << "invalid --flux: " << o.flux_mode << "\n";
    return 2;
  }

  const IdealGas gas(1.4, 287.05, 0.72);
  const double p_inf = 101325.0, T_inf = 300.0;
  const double rho_inf = p_inf / (gas.R() * T_inf);
  const double U_inf = 39.5326, mu0 = 1.8e-5, nu_inf = mu0 / rho_inf;
  const Mesh mesh = FlatPlateGenerator(
      {.nx = o.nx, .ny = o.ny, .nz = 1, .L = 0.3048, .U = U_inf, .nu = nu_inf}).build();

  if (o.recon_mode.empty()) o.recon_mode = recon_auto_name(mesh);
  if (o.recon_mode != "upwind4" && o.recon_mode != "muscl2" && o.recon_mode != "first") {
    std::cerr << "invalid --recon: " << o.recon_mode << "\n";
    return 2;
  }

  const FreestreamState fs{p_inf, T_inf, U_inf, 0.0, 0.0};
  const FlatPlateFlowRef flow_ref{
      .nx = o.nx, .ny = o.ny, .p_inf = p_inf, .T_inf = T_inf, .rho_inf = rho_inf,
      .U_inf = U_inf, .mu0 = mu0, .nu_inf = nu_inf, .fs = fs};

  double warm_res = std::numeric_limits<double>::quiet_NaN();
  const auto run_warm_up = [&](StateField& st) {
    if (o.mean_solver != "newton" || o.nk_warm <= 0) return;
    EquationSystem weq(
        std::make_unique<InviscidTerm>(make_recon(o.recon_mode), make_flux(o.flux_mode)),
        std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                      make_mol_visc(o.visc_mode, mu0),
                                      std::make_unique<LaminarModel>()),
        nullptr, make_plate_bcs(fs, p_inf), std::make_unique<SteadyLocalTimeTerm>(o.cfl));
    Solver wsolver(mesh, gas, std::move(weq), make_time_integrator("lusgs"));
    warm_res = wsolver.run(st, {.max_steps = o.nk_warm, .residual_tol = 1e-30}).final_residual_l2;
  };
  const auto warm_tag = [&]() {
    if (o.mean_solver != "newton" || o.nk_warm <= 0) return std::string();
    std::ostringstream os;
    os << " nk_warm=" << o.nk_warm << " nk_warm_res=" << warm_res;
    return os.str();
  };
  const auto warm_json = [&]() {
    if (o.mean_solver != "newton" || o.nk_warm <= 0) return std::string();
    std::ostringstream os;
    os << ",\"nk_warm\":" << o.nk_warm << ",\"nk_warm_res\":" << warm_res;
    return os.str();
  };

  StateField states = make_uniform_field(
      mesh.n_cells, gas.to_conservative(Primitive{rho_inf, U_inf, 0.0, 0.0, p_inf, T_inf, 0.0}));

  if (o.turb_mode == "sa") {
    WallDistance wd({.wall_patch_names = {"plate"}, .n_candidate_faces = 4});
    const WallDistanceField& wf = wd.compute(mesh);
    TurbBcSet turb_bcs;
    turb_bcs.add("plate", std::make_unique<TurbWallZeroBc>());
    turb_bcs.add("inflow", std::make_unique<TurbInletRatioBc>(o.turb_inlet_ratio));
    turb_bcs.add("farfield", std::make_unique<TurbPreserveBc>());
    turb_bcs.add("outflow", std::make_unique<TurbPreserveBc>());
    TurbField turb;
    turb.resize(static_cast<std::size_t>(mesh.n_cells), 1);
    std::fill(turb.scalar(0).begin(), turb.scalar(0).end(), o.turb_inlet_ratio * nu_inf);

    EquationSystem eq(
        std::make_unique<InviscidTerm>(make_recon(o.recon_mode), make_flux(o.flux_mode)),
        std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                      make_mol_visc(o.visc_mode, mu0),
                                      std::make_unique<SaModel>(turb, wf)),
        nullptr, make_plate_bcs(fs, p_inf), std::make_unique<SteadyLocalTimeTerm>(o.cfl));
    Solver sa_solver(mesh, gas, std::move(eq), make_time_integrator(o.mean_solver));
    ScalarTransport transport(mesh, gas, wf);
    const SaModel source(turb, wf);
    transport.set_source(&source);
    transport.set_bc(&turb_bcs);
    CoupledSolver coupled(sa_solver, transport);
    run_warm_up(states);

    const auto sa_dump = [&](const FieldDumpRun& run) {
      write_flat_plate_field_dump(o.field_out, flow_ref, mesh, gas, states, sa_solver, &wf, run);
    };
    CoupledReport creport;
    try {
      creport = coupled.run(
          states, turb, {.max_steps = o.steps, .residual_tol = 1e-8},
          OuterControl{.max_outer = o.max_outer, .transport_rel_tol = 1e-3,
                       .transport_steps_per_outer = o.transport_steps_per_outer,
                       .residual_probe = o.residual_probe});
    } catch (const SolverError& e) {
      if (o.field_out.empty()) throw;
      std::cerr << "flat_plate_main: " << e.what() << "\n";
      sa_dump({.steps = -1,
               .initial_residual_l2 = std::numeric_limits<double>::quiet_NaN(),
               .final_residual_l2 = std::numeric_limits<double>::quiet_NaN(),
               .converged = false, .aborted = true, .abort_detail = e.what()});
      return 3;
    }

    const double final_transport = creport.transport_l2.empty()
                                       ? std::numeric_limits<double>::quiet_NaN()
                                       : creport.transport_l2.back();
    const ViscousTerm* viscous = sa_solver.equation().viscous();
    double mu_t_min = std::numeric_limits<double>::quiet_NaN();
    double mu_t_max = std::numeric_limits<double>::quiet_NaN();
    double mu_t_ratio_max = std::numeric_limits<double>::quiet_NaN();
    if (viscous && !viscous->mu_t().empty()) {
      const auto mm = std::minmax_element(viscous->mu_t().begin(), viscous->mu_t().end());
      mu_t_min = *mm.first;
      mu_t_max = *mm.second;
      double rmax = 0.0;
      for (std::size_t c = 0; c < viscous->mu_t().size() && c < viscous->mu_mol().size(); ++c) {
        if (viscous->mu_mol()[c] > 0.0) rmax = std::max(rmax, viscous->mu_t()[c] / viscous->mu_mol()[c]);
      }
      mu_t_ratio_max = rmax;
    }
    std::cout << std::setprecision(8)
              << "flat_plate_main: nx=" << o.nx << " ny=" << o.ny
              << " turb=sa mean_solver=" << o.mean_solver << warm_tag()
              << " outer_iterations=" << creport.outer_iterations
              << " transport_l2=" << final_transport
              << " converged=" << (creport.converged ? "true" : "false")
              << " mean_steps=" << creport.mean_flow.steps
              << " mean_final_res=" << creport.mean_flow.final_residual_l2
              << " clip_last=" << transport.clip_cells_last_step()
              << " clip_total=" << transport.clip_cells_total()
              << " clip_steps=" << transport.clip_steps()
              << " mu_t_min=" << mu_t_min << " mu_t_max=" << mu_t_max
              << " mu_t_ratio_max=" << mu_t_ratio_max << "\n";

    if (!o.out_path.empty()) {
      std::ofstream os(o.out_path);
      os << std::setprecision(17)
         << "{\"nx\":" << o.nx << ",\"ny\":" << o.ny << ",\"viscosity\":\"" << o.visc_mode
         << "\",\"flux\":\"" << o.flux_mode << "\",\"recon\":\"" << o.recon_mode
         << "\",\"mean_solver\":\"" << o.mean_solver << "\"" << warm_json()
         << ",\"cfl\":" << o.cfl << ",\"transport_steps_per_outer\":" << o.transport_steps_per_outer
         << ",\"turb\":\"sa\",\"steps\":" << creport.mean_flow.steps
         << ",\"outer_iterations\":" << creport.outer_iterations
         << ",\"transport_l2\":" << final_transport
         << ",\"converged\":" << (creport.converged ? "true" : "false")
         << ",\"mean_initial_res\":" << creport.mean_flow.initial_residual_l2
         << ",\"mean_final_res\":" << creport.mean_flow.final_residual_l2
         << ",\"mu_t_ratio_max\":" << mu_t_ratio_max << ",\"transport_l2_history\":[";
      for (std::size_t k = 0; k < creport.transport_l2.size(); ++k) {
        if (k != 0) os << ',';
        os << creport.transport_l2[k];
      }
      os << "]";
      if (!creport.residual_probes.empty()) {
        os << ",\"residual_probes\":[";
        for (std::size_t k = 0; k < creport.residual_probes.size(); ++k) {
          const OuterResidualProbe& p = creport.residual_probes[k];
          if (k != 0) os << ',';
          os << "{\"iter\":" << p.iteration << ",\"before_mean\":" << p.before_mean
             << ",\"after_mean\":" << p.after_mean
             << ",\"after_transport\":" << p.after_transport << "}";
        }
        os << "]";
      }
      os << "}\n";
    }
    if (!o.wall_law_out.empty()) {
      write_sa_wall_law_csv(o.wall_law_out, flow_ref, mesh, gas, states, viscous, turb, wf);
    }
    if (!o.sa_balance_out.empty()) {
      write_sa_balance_csv(o.sa_balance_out, o.sa_balance_steps, mesh, gas, states,
                           viscous, turb, wf, transport);
    }
    sa_dump({.steps = creport.mean_flow.steps,
             .initial_residual_l2 = creport.mean_flow.initial_residual_l2,
             .final_residual_l2 = creport.mean_flow.final_residual_l2,
             .converged = creport.converged, .aborted = creport.mean_flow.aborted,
             .abort_detail = creport.mean_flow.abort_detail});
    return creport.mean_flow.aborted ? 1 : 0;
  }

  if (o.turb_mode == "sst") {
    WallDistance wd({.wall_patch_names = {"plate"}, .n_candidate_faces = 4});
    const WallDistanceField& wf = wd.compute(mesh);
    const double omega_inf = 5.0 * U_inf / 0.3048;
    const double k_inf = (o.turb_inlet_ratio * SaModel::f_v1(o.turb_inlet_ratio)) * nu_inf * omega_inf;
    TurbBcSet bc_k, bc_w;
    bc_k.add("plate", std::make_unique<TurbWallZeroBc>());
    bc_k.add("inflow", std::make_unique<TurbInletFixedBc>(k_inf));
    bc_k.add("farfield", std::make_unique<TurbPreserveBc>());
    bc_k.add("outflow", std::make_unique<TurbPreserveBc>());
    bc_w.add("plate", std::make_unique<TurbWallOmegaBc>(SstModel::kBeta1));
    bc_w.add("inflow", std::make_unique<TurbInletFixedBc>(omega_inf));
    bc_w.add("farfield", std::make_unique<TurbPreserveBc>());
    bc_w.add("outflow", std::make_unique<TurbPreserveBc>());
    TurbField turb;
    turb.resize(static_cast<std::size_t>(mesh.n_cells), 2);
    std::fill(turb.scalar(0).begin(), turb.scalar(0).end(), k_inf);
    std::fill(turb.scalar(1).begin(), turb.scalar(1).end(), omega_inf);
    const double omega_floor = std::max(SstModel::kMinOmega, 0.01 * omega_inf);
    EquationSystem eq(
        std::make_unique<InviscidTerm>(make_recon(o.recon_mode), make_flux(o.flux_mode)),
        std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                      make_mol_visc(o.visc_mode, mu0),
                                      std::make_unique<SstModel>(turb, wf, omega_floor)),
        nullptr, make_plate_bcs(fs, p_inf), std::make_unique<SteadyLocalTimeTerm>(o.cfl));
    Solver sst_solver(mesh, gas, std::move(eq), make_time_integrator(o.mean_solver));
    ScalarTransport transport(mesh, gas, wf);
    const SstModel source(turb, wf, omega_floor);
    transport.set_multi_source(&source);
    transport.set_bc(0, &bc_k);
    transport.set_bc(1, &bc_w);
    CoupledSolver coupled(sst_solver, transport);
    run_warm_up(states);

    OuterControl sst_outer;
    sst_outer.max_outer = o.max_outer;
    sst_outer.transport_rel_tol = 1e-3;
    sst_outer.transport_steps_per_outer = o.transport_steps_per_outer;
    sst_outer.residual_probe = o.residual_probe;
    sst_outer.transport_spec.cfl = 50.0;
    sst_outer.transport_spec.line_implicit = true;
    sst_outer.transport_spec.line_implicit_sweeps = 2;
    const CoupledReport creport =
        coupled.run(states, turb, {.max_steps = o.steps, .residual_tol = 1e-8}, sst_outer);
    const double final_transport = creport.transport_l2.empty()
                                       ? std::numeric_limits<double>::quiet_NaN()
                                       : creport.transport_l2.back();
    const ViscousTerm* viscous = sst_solver.equation().viscous();
    double mu_t_ratio_max = 0.0;
    if (viscous && !viscous->mu_t().empty()) {
      for (std::size_t c = 0; c < viscous->mu_t().size(); ++c) {
        if (viscous->mu_mol()[c] > 0.0) {
          mu_t_ratio_max = std::max(mu_t_ratio_max, viscous->mu_t()[c] / viscous->mu_mol()[c]);
        }
      }
    }
    const auto k_mm = std::minmax_element(turb.scalar(0).begin(), turb.scalar(0).end());
    const auto w_mm = std::minmax_element(turb.scalar(1).begin(), turb.scalar(1).end());
    std::cout << std::setprecision(8)
              << "flat_plate_main: nx=" << o.nx << " ny=" << o.ny
              << " turb=sst mean_solver=" << o.mean_solver << warm_tag()
              << " outer_iterations=" << creport.outer_iterations
              << " transport_l2=" << final_transport
              << " converged=" << (creport.converged ? "true" : "false")
              << " mean_steps=" << creport.mean_flow.steps
              << " mean_final_res=" << creport.mean_flow.final_residual_l2
              << " clip_total=" << transport.clip_cells_total()
              << " mu_t_ratio_max=" << mu_t_ratio_max
              << " k=[" << *k_mm.first << "," << *k_mm.second << "]"
              << " w=[" << *w_mm.first << "," << *w_mm.second << "]\n";
    if (!o.out_path.empty()) {
      std::ofstream os(o.out_path);
      os << std::setprecision(17)
         << "{\"nx\":" << o.nx << ",\"ny\":" << o.ny << ",\"viscosity\":\"" << o.visc_mode
         << "\",\"flux\":\"" << o.flux_mode << "\",\"recon\":\"" << o.recon_mode
         << "\",\"mean_solver\":\"" << o.mean_solver << "\"" << warm_json()
         << ",\"cfl\":" << o.cfl << ",\"transport_steps_per_outer\":" << o.transport_steps_per_outer
         << ",\"turb\":\"sst\",\"steps\":" << creport.mean_flow.steps
         << ",\"outer_iterations\":" << creport.outer_iterations
         << ",\"transport_l2\":" << final_transport
         << ",\"converged\":" << (creport.converged ? "true" : "false")
         << ",\"mean_initial_res\":" << creport.mean_flow.initial_residual_l2
         << ",\"mean_final_res\":" << creport.mean_flow.final_residual_l2
         << ",\"mu_t_ratio_max\":" << mu_t_ratio_max
         << ",\"clip_total\":" << transport.clip_cells_total() << ",\"transport_l2_history\":[";
      for (std::size_t k = 0; k < creport.transport_l2.size(); ++k) {
        if (k != 0) os << ',';
        os << creport.transport_l2[k];
      }
      os << "]}\n";
    }
    if (!o.wall_law_out.empty()) {
      write_sst_wall_law_csv(o.wall_law_out, flow_ref, mesh, gas, states, viscous, turb, wf,
                             omega_floor);
    }
    return creport.mean_flow.aborted ? 1 : 0;
  }

  if (o.turb_mode != "laminar") {
    std::cerr << "invalid --turb: " << o.turb_mode << "\n";
    return 2;
  }

  EquationSystem eq(
      std::make_unique<InviscidTerm>(make_recon(o.recon_mode), make_flux(o.flux_mode)),
      std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                    make_mol_visc(o.visc_mode, mu0),
                                    std::make_unique<LaminarModel>()),
      nullptr, make_plate_bcs(fs, p_inf), std::make_unique<SteadyLocalTimeTerm>(o.cfl));
  Solver solver(mesh, gas, std::move(eq), make_time_integrator(o.mean_solver));
  run_warm_up(states);
  const auto dump_field = [&](const FieldDumpRun& run) {
    write_flat_plate_field_dump(o.field_out, flow_ref, mesh, gas, states, solver, nullptr, run);
  };
  StepReport report;
  try {
    report = solver.run(states, {.max_steps = o.steps, .residual_tol = 1e-8});
  } catch (const SolverError& e) {
    if (o.field_out.empty()) throw;
    std::cerr << "flat_plate_main: " << e.what() << "\n";
    dump_field({.steps = -1,
                .initial_residual_l2 = std::numeric_limits<double>::quiet_NaN(),
                .final_residual_l2 = std::numeric_limits<double>::quiet_NaN(),
                .converged = false, .aborted = true, .abort_detail = e.what()});
    return 3;
  }
  std::cout << std::setprecision(8)
            << "flat_plate_main: nx=" << o.nx << " ny=" << o.ny
            << " viscosity=" << o.visc_mode << " flux=" << o.flux_mode
            << " recon=" << o.recon_mode << " mean_solver=" << o.mean_solver
            << warm_tag() << " steps=" << report.steps
            << " local_time=" << (report.local_time ? "true" : "false")
            << " init_res=" << report.initial_residual_l2
            << " final_res=" << report.final_residual_l2
            << " converged=" << (report.converged ? "true" : "false")
            << " aborted=" << (report.aborted ? "true" : "false") << "\n";
  if (!o.out_path.empty()) {
    std::ofstream os(o.out_path);
    os << std::setprecision(17)
       << "{\"nx\":" << o.nx << ",\"ny\":" << o.ny << ",\"viscosity\":\"" << o.visc_mode
       << "\",\"flux\":\"" << o.flux_mode << "\",\"recon\":\"" << o.recon_mode
       << "\",\"mean_solver\":\"" << o.mean_solver << "\"" << warm_json()
       << ",\"steps\":" << report.steps
       << ",\"local_time\":" << (report.local_time ? "true" : "false")
       << ",\"initial_residual_l2\":" << report.initial_residual_l2
       << ",\"final_residual_l2\":" << report.final_residual_l2
       << ",\"converged\":" << (report.converged ? "true" : "false")
       << ",\"aborted\":" << (report.aborted ? "true" : "false") << "}\n";
  }
  dump_field({.steps = report.steps,
              .initial_residual_l2 = report.initial_residual_l2,
              .final_residual_l2 = report.final_residual_l2,
              .converged = report.converged, .aborted = report.aborted,
              .abort_detail = report.abort_detail});
  return report.aborted ? 1 : 0;
}

}  // namespace rans::app
