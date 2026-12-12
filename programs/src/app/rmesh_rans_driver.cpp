// ============================================================================
// ① 役割 (Role):
//    .rmesh 格子に対する CPU 版定常 RANS（SA / SST）解析ドライバ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::app::run_rmesh_rans_cli()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, docs/roadmap.md §S6
// ============================================================================
#include "rans/app/rmesh_rans_driver.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "rans/app/rmesh_rans_io.hpp"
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
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/native_mesh_reader.hpp"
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
#include "rans/time/line_sgs_preconditioner.hpp"
#include "rans/time/newton_krylov_integrator.hpp"
#include "rans/turb/sa_model.hpp"
#include "rans/turb/scalar_reconstructor.hpp"
#include "rans/turb/scalar_slope_limiter.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/sst_model.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans::app {
namespace {

std::string default_bc_kind(const std::string& patch_name) {
  if (patch_name == "viscous_solid" || patch_name == "plate" || patch_name == "wall") {
    return "wall";
  }
  if (patch_name == "subsonic_inflow_pt") return "inflow_total";
  if (patch_name == "inflow") return "inflow";
  if (patch_name == "farfield_riem" || patch_name == "farfield") return "farfield";
  if (patch_name == "back_pressure" || patch_name == "outflow") return "outflow";
  if (patch_name == "symmetry_z_strong" || patch_name == "symmetry" ||
      patch_name == "zmin" || patch_name == "zmax") {
    return "slip";
  }
  return "slip";
}

struct RmeshRansOpts {
  std::string mesh_path;
  std::string turb_mode = "sa";
  std::string mean_solver = "newton";
  std::string flux_mode = "slau";
  std::string recon_mode;
  std::string visc_mode = "sutherland";
  std::string out_json;
  std::string wall_csv;
  std::string init_solution_path;
  std::string save_solution_path;
  double mach = 0.2;
  double reynolds = 3.0e6;
  double l_ref = 1.0;
  double s_ref = 1.0;
  double t_inf = 300.0;
  double cfl = 8.0;
  long long steps = 80;
  long long nk_warm = 200;
  bool nk_warm_explicit = false;
  int nk_gmres_iter = 120;
  int nk_nsweeps = 1;
  double nk_cfl0 = 15.0;
  double nk_cfl_max = 1e12;
  int nk_cd = -1;
  bool nk_trace = false;
  int max_outer = 15;
  int transport_steps = 40;
  double turb_cfl = 5.0;
  double sa_ratio = 3.0;
  bool sa_use_ft2 = true;
  long long report_every = 0;
  bool verbose = false;
  std::map<std::string, std::string> bc_overrides;
};

int parse_opts(int argc, char** argv, RmeshRansOpts& o) {
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    auto next = [&](const char* f, std::string& dst) -> bool {
      if (i + 1 >= argc) {
        std::cerr << "missing arg for " << f << "\n";
        return false;
      }
      dst = argv[++i];
      return true;
    };
    std::string val;
    if (arg == "--mesh") { if (!next("--mesh", o.mesh_path)) return 2; }
    else if (arg == "--turb") { if (!next("--turb", o.turb_mode)) return 2; }
    else if (arg == "--mean-solver") { if (!next("--mean-solver", o.mean_solver)) return 2; }
    else if (arg == "--flux") { if (!next("--flux", o.flux_mode)) return 2; }
    else if (arg == "--recon") { if (!next("--recon", o.recon_mode)) return 2; }
    else if (arg == "--viscosity") { if (!next("--viscosity", o.visc_mode)) return 2; }
    else if (arg == "--mach") { if (!next("--mach", val)) return 2; o.mach = std::stod(val); }
    else if (arg == "--re") { if (!next("--re", val)) return 2; o.reynolds = std::stod(val); }
    else if (arg == "--lref") { if (!next("--lref", val)) return 2; o.l_ref = std::stod(val); }
    else if (arg == "--sref") { if (!next("--sref", val)) return 2; o.s_ref = std::stod(val); }
    else if (arg == "--tinf") { if (!next("--tinf", val)) return 2; o.t_inf = std::stod(val); }
    else if (arg == "--cfl") { if (!next("--cfl", val)) return 2; o.cfl = std::stod(val); }
    else if (arg == "--steps") { if (!next("--steps", val)) return 2; o.steps = std::stoll(val); }
    else if (arg == "--nk-warm") {
      if (!next("--nk-warm", val)) return 2;
      o.nk_warm = std::stoll(val);
      o.nk_warm_explicit = true;
    } else if (arg == "--nk-gmres-iter") { if (!next("--nk-gmres-iter", val)) return 2; o.nk_gmres_iter = std::stoi(val); }
    else if (arg == "--nk-nsweeps") { if (!next("--nk-nsweeps", val)) return 2; o.nk_nsweeps = std::stoi(val); }
    else if (arg == "--nk-cfl0") { if (!next("--nk-cfl0", val)) return 2; o.nk_cfl0 = std::stod(val); }
    else if (arg == "--nk-cfl-max") { if (!next("--nk-cfl-max", val)) return 2; o.nk_cfl_max = std::stod(val); }
    else if (arg == "--nk-cd") o.nk_cd = 1;
    else if (arg == "--nk-trace") o.nk_trace = true;
    else if (arg == "--outer-iters") { if (!next("--outer-iters", val)) return 2; o.max_outer = std::stoi(val); }
    else if (arg == "--transport-steps") { if (!next("--transport-steps", val)) return 2; o.transport_steps = std::stoi(val); }
    else if (arg == "--turb-cfl") { if (!next("--turb-cfl", val)) return 2; o.turb_cfl = std::stod(val); }
    else if (arg == "--sa-ratio") { if (!next("--sa-ratio", val)) return 2; o.sa_ratio = std::stod(val); }
    else if (arg == "--sa-noft2") o.sa_use_ft2 = false;
    else if (arg == "--report-every") { if (!next("--report-every", val)) return 2; o.report_every = std::stoll(val); }
    else if (arg == "--verbose") o.verbose = true;
    else if (arg == "--out") { if (!next("--out", o.out_json)) return 2; }
    else if (arg == "--wall-csv") { if (!next("--wall-csv", o.wall_csv)) return 2; }
    else if (arg == "--init-solution") { if (!next("--init-solution", o.init_solution_path)) return 2; }
    else if (arg == "--save-solution") { if (!next("--save-solution", o.save_solution_path)) return 2; }
    else if (arg == "--bc") {
      if (!next("--bc", val)) return 2;
      const auto pos = val.find(':');
      if (pos == std::string::npos) {
        std::cerr << "invalid --bc (expected patch:kind): " << val << "\n";
        return 2;
      }
      o.bc_overrides[val.substr(0, pos)] = val.substr(pos + 1);
    } else {
      std::cerr << "unknown option: " << arg << "\n";
      return 2;
    }
  }
  return 0;
}

}  // namespace

int run_rmesh_rans_cli(int argc, char** argv) {
  RmeshRansOpts o;
  if (const int rc = parse_opts(argc, argv, o); rc != 0) return rc;
  if (o.mesh_path.empty()) {
    std::cerr << "usage: rmesh_rans_main --mesh file.rmesh [--turb laminar|sa|sst] "
                 "[--mach 0.2] [--re 3e6] [--lref 1.0] [--sref 1.0] "
                 "[--mean-solver newton|lusgs] [--steps 80] [--outer-iters 15] "
                 "[--init-solution coarse.rsol] [--save-solution out.rsol] "
                 "[--wall-csv out.csv] [--out out.json]\n";
    return 2;
  }

  const IdealGas gas(1.4, 287.05, 0.72);
  const Mesh mesh = NativeMeshReader(o.mesh_path).build();
  if (o.recon_mode.empty()) o.recon_mode = recon_auto_name(mesh);

  const double a_inf = std::sqrt(gas.gamma() * gas.R() * o.t_inf);
  const double u_inf = o.mach * a_inf;
  const double mu_suth = 1.716e-5 * std::pow(o.t_inf / 273.15, 1.5) *
                         (273.15 + 110.4) / (o.t_inf + 110.4);
  const double rho_inf = o.reynolds * mu_suth / (u_inf * o.l_ref);
  const double p_inf = rho_inf * gas.R() * o.t_inf;
  const double nu_inf = mu_suth / rho_inf;
  const double q_inf = 0.5 * rho_inf * u_inf * u_inf;
  const FreestreamState fs{p_inf, o.t_inf, u_inf, 0.0, 0.0};

  std::vector<std::string> wall_patches;
  auto resolve_kind = [&](const std::string& name) {
    auto it = o.bc_overrides.find(name);
    return (it != o.bc_overrides.end()) ? it->second : default_bc_kind(name);
  };
  for (const BoundaryPatch& p : mesh.patches) {
    if (resolve_kind(p.name) == "wall") wall_patches.push_back(p.name);
  }
  if (wall_patches.empty()) {
    std::cerr << "rmesh_rans_main: no wall patch found\n";
    return 2;
  }

  WallDistance wd({.wall_patch_names = wall_patches, .n_candidate_faces = 4});
  const WallDistanceField& wf = wd.compute(mesh);

  auto make_mol_visc = [&]() -> std::unique_ptr<MolecularViscosity> {
    if (o.visc_mode == "constant") return std::make_unique<ConstantViscosity>(mu_suth);
    return std::make_unique<SutherlandViscosity>(1.716e-5, 273.15, 110.4);
  };
  auto make_recon = [&]() -> std::unique_ptr<Reconstructor> {
    if (o.recon_mode == "muscl2") {
      return std::make_unique<MusclReconstructor>(std::make_unique<VenkatakrishnanLimiter>(1.0));
    }
    if (o.recon_mode == "muscl2_nolim") {
      return std::make_unique<MusclReconstructor>(std::make_unique<NoLimiter>());
    }
    if (o.recon_mode == "muscl2_va") {
      return std::make_unique<MusclReconstructor>(std::make_unique<VanAlbadaLimiter>());
    }
    if (o.recon_mode == "muscl2_r3") {
      return std::make_unique<MusclReconstructor>(std::make_unique<R3Limiter>(5.0));
    }
    if (o.recon_mode == "first") return std::make_unique<FirstOrderReconstructor>();
    return std::make_unique<Upwind4Reconstructor>();
  };
  auto make_flux = [&]() -> std::unique_ptr<InviscidFlux> {
    if (o.flux_mode == "roe") return std::make_unique<RoeFlux>();
    if (o.flux_mode == "rusanov") return std::make_unique<RusanovFlux>();
    if (o.flux_mode == "ausm") return std::make_unique<AusmFlux>();
    if (o.flux_mode == "shus") return std::make_unique<ShusFlux>();
    if (o.flux_mode == "slau2") return std::make_unique<Slau2Flux>();
    if (o.flux_mode == "l2roe") return std::make_unique<L2RoeFlux>();
    return std::make_unique<SlauFlux>();
  };
  auto make_bcs = [&]() {
    BoundarySet b;
    for (const BoundaryPatch& p : mesh.patches) {
      const std::string k = resolve_kind(p.name);
      if (k == "wall") b.add(p.name, std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
      else if (k == "inflow_total") b.add(p.name, std::make_unique<SubsonicInflowBc>(fs, InflowMode::TotalConditions));
      else if (k == "inflow") b.add(p.name, std::make_unique<SubsonicInflowBc>(fs));
      else if (k == "outflow") b.add(p.name, std::make_unique<SubsonicOutflowBc>(p_inf));
      else if (k == "farfield") b.add(p.name, std::make_unique<FarfieldBc>(fs));
      else b.add(p.name, std::make_unique<SlipWallBc>());
    }
    return b;
  };

  StateField states = make_uniform_field(
      mesh.n_cells, gas.to_conservative(Primitive{rho_inf, u_inf, 0.0, 0.0, p_inf, o.t_inf, a_inf}));

  SavedSolution init_sol;
  std::vector<std::size_t> init_nearest;
  bool has_init_sol = false;
  if (!o.init_solution_path.empty()) {
    if (!load_solution_binary(o.init_solution_path, init_sol)) {
      std::cerr << "rmesh_rans_main: failed to load --init-solution " << o.init_solution_path << "\n";
      return 2;
    }
    has_init_sol = true;
    if (!o.nk_warm_explicit) o.nk_warm = 0;
    const bool exact_match = initialize_states_from_solution(mesh, init_sol, states, init_nearest);
    std::cerr << "rmesh_rans_main: initialized from " << o.init_solution_path
              << " (src_cells=" << init_sol.n_cells << " -> dst_cells=" << mesh.n_cells
              << ", src_turb=" << init_sol.n_turb
              << ", mode=" << (exact_match ? "exact" : "kdtree_nearest") << ")\n";
  }

  if (o.mean_solver == "newton" && o.nk_warm > 0) {
    EquationSystem weq(
        std::make_unique<InviscidTerm>(make_recon(), make_flux()),
        std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                      make_mol_visc(), std::make_unique<LaminarModel>()),
        nullptr, make_bcs(), std::make_unique<SteadyLocalTimeTerm>(o.cfl));
    Solver wsolver(mesh, gas, std::move(weq), make_time_integrator("lusgs"));
    (void)wsolver.run(states, {.max_steps = o.nk_warm, .residual_tol = 1e-30});
  }

  TurbField turb;
  std::unique_ptr<TurbulenceModel> tmodel;
  std::unique_ptr<SaModel> sa_src;
  std::unique_ptr<SstModel> sst_src;
  TurbBcSet bc0, bc1;
  double omega_floor = SstModel::kMinOmega;

  if (o.turb_mode == "sa") {
    turb.resize(static_cast<std::size_t>(mesh.n_cells), 1);
    std::fill(turb.scalar(0).begin(), turb.scalar(0).end(), o.sa_ratio * nu_inf);
    if (has_init_sol && init_sol.n_turb == 1) {
      auto dst0 = turb.scalar(0);
      for (std::size_t c = 0; c < static_cast<std::size_t>(mesh.n_cells); ++c) {
        const std::size_t src = init_nearest.empty() ? c : init_nearest[c];
        dst0[c] = std::max(0.0, init_sol.turb[src]);
      }
    }
    for (const BoundaryPatch& p : mesh.patches) {
      const std::string k = resolve_kind(p.name);
      if (k == "wall") bc0.add(p.name, std::make_unique<TurbWallZeroBc>());
      else if (k == "inflow_total" || k == "inflow" || k == "farfield") {
        bc0.add(p.name, std::make_unique<TurbInletRatioBc>(o.sa_ratio));
      }
    }
    tmodel = std::make_unique<SaModel>(turb, wf, o.sa_use_ft2);
    sa_src = std::make_unique<SaModel>(turb, wf, o.sa_use_ft2);
  } else if (o.turb_mode == "sst") {
    const double k_inf = 9.0e-9 * a_inf * a_inf;
    const double omega_inf = 1.0e-6 * rho_inf * a_inf * a_inf / mu_suth;
    omega_floor = std::max(SstModel::kMinOmega, 0.01 * omega_inf);
    turb.resize(static_cast<std::size_t>(mesh.n_cells), 2);
    std::fill(turb.scalar(0).begin(), turb.scalar(0).end(), k_inf);
    std::fill(turb.scalar(1).begin(), turb.scalar(1).end(), omega_inf);
    if (has_init_sol && init_sol.n_turb == 2) {
      auto dst0 = turb.scalar(0), dst1 = turb.scalar(1);
      for (std::size_t c = 0; c < static_cast<std::size_t>(mesh.n_cells); ++c) {
        const std::size_t src = init_nearest.empty() ? c : init_nearest[c];
        dst0[c] = std::max(SstModel::kMinK, init_sol.turb[2 * src]);
        dst1[c] = std::max(omega_floor, init_sol.turb[2 * src + 1]);
      }
    }
    for (const BoundaryPatch& p : mesh.patches) {
      const std::string k = resolve_kind(p.name);
      if (k == "wall") {
        bc0.add(p.name, std::make_unique<TurbWallZeroBc>());
        bc1.add(p.name, std::make_unique<TurbWallOmegaBc>(SstModel::kBeta1));
      } else if (k == "inflow_total" || k == "inflow" || k == "farfield") {
        bc0.add(p.name, std::make_unique<TurbInletFixedBc>(k_inf));
        bc1.add(p.name, std::make_unique<TurbInletFixedBc>(omega_inf));
      }
    }
    tmodel = std::make_unique<SstModel>(turb, wf, omega_floor);
    sst_src = std::make_unique<SstModel>(turb, wf, omega_floor);
  } else {
    tmodel = std::make_unique<LaminarModel>();
  }

  EquationSystem eq(
      std::make_unique<InviscidTerm>(make_recon(), make_flux()),
      std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                    make_mol_visc(), std::move(tmodel)),
      nullptr, make_bcs(), std::make_unique<SteadyLocalTimeTerm>(o.cfl));
  auto make_mean_integrator = [&]() -> std::unique_ptr<TimeIntegrator> {
    if (o.mean_solver == "newton" &&
        (o.nk_gmres_iter != 120 || o.nk_nsweeps != 1 || o.nk_cfl0 != 15.0 ||
         o.nk_cfl_max != 1e12 || o.nk_cd != -1 || o.nk_trace)) {
      NewtonKrylovConfig nk_cfg;
      nk_cfg.ptc_cfl0 = o.nk_cfl0;
      nk_cfg.cfl_max = o.nk_cfl_max;
      nk_cfg.cd_mode = o.nk_cd;
      nk_cfg.trace = o.nk_trace;
      nk_cfg.gmres.max_iter = o.nk_gmres_iter;
      PrecondOptions popt;
      popt.scheme = StreamScheme::RedBlackGS;
      popt.nsweeps = o.nk_nsweeps;
      return std::make_unique<NewtonKrylovIntegrator>(
          nk_cfg, std::make_unique<LineSgsPreconditioner>(popt));
    }
    return make_time_integrator(o.mean_solver);
  };
  Solver solver(mesh, gas, std::move(eq), make_mean_integrator());

  ScalarTransport transport(
      mesh, gas, wf,
      std::make_unique<MusclScalarReconstructor>(
          std::make_unique<ScalarVenkatakrishnanLimiter>(0.0)));
  if (o.turb_mode == "sa") {
    transport.set_source(sa_src.get());
    transport.set_bc(&bc0);
  } else if (o.turb_mode == "sst") {
    transport.set_multi_source(sst_src.get());
    transport.set_bc(0, &bc0);
    transport.set_bc(1, &bc1);
  }
  CoupledSolver coupled(solver, transport);
  OuterControl outer;
  outer.max_outer = o.max_outer;
  outer.transport_rel_tol = 1e-3;
  outer.transport_steps_per_outer = o.transport_steps;
  outer.transport_spec.cfl = o.turb_cfl;
  outer.transport_spec.line_implicit = true;
  outer.transport_spec.line_implicit_sweeps = 2;
  outer.residual_probe = o.verbose;

  const double mean_res_start = solver.evaluate_residual_l2(states);
  const CoupledReport rep = coupled.run(
      states, turb,
      {.max_steps = o.steps, .residual_tol = 1e-8, .report_every = o.report_every,
       .reset_integrator = false},
      outer);
  const double mean_res_end = solver.evaluate_residual_l2(states);
  if (o.verbose) {
    for (const auto& pr : rep.residual_probes) {
      std::cerr << "  outer=" << pr.iteration << " before_mean=" << pr.before_mean
                << " after_mean=" << pr.after_mean
                << " after_turb=" << pr.after_transport << "\n";
    }
  }
  if (rep.mean_flow.aborted) {
    std::cerr << "rmesh_rans_main: WARNING mean flow aborted at step " << rep.mean_flow.abort_step
              << " cell=" << rep.mean_flow.abort_cell << " detail=" << rep.mean_flow.abort_detail << "\n";
  }

  const ViscousTerm* viscous = solver.equation().viscous();
  double mut_ratio_max = 0.0;
  if (viscous) {
    for (std::size_t c = 0; c < viscous->mu_t().size(); ++c) {
      if (viscous->mu_mol()[c] > 0.0) {
        mut_ratio_max = std::max(mut_ratio_max, viscous->mu_t()[c] / viscous->mu_mol()[c]);
      }
    }
  }
  const ForceSummary fs_out =
      evaluate_wall_forces(mesh, gas, states, viscous, wf, wall_patches, p_inf, q_inf, o.s_ref);

  std::cout << std::setprecision(7)
            << "rmesh_rans_main: mesh=" << o.mesh_path << " cells=" << mesh.n_cells
            << " turb=" << o.turb_mode << " mean_solver=" << o.mean_solver
            << " outer=" << rep.outer_iterations
            << " mean_res=" << mean_res_start << "->" << mean_res_end
            << " CL=" << fs_out.cl << " CD=" << fs_out.cd
            << " CDp=" << fs_out.cd_p << " CDv=" << fs_out.cd_v
            << " y+_avg=" << fs_out.yplus_avg
            << " reattach_x=" << fs_out.reattach_x
            << " mut/mu_max=" << mut_ratio_max
            << " clip=" << transport.clip_cells_total() << "\n";

  if (!o.wall_csv.empty()) {
    std::ofstream os(o.wall_csv);
    os << std::setprecision(17) << "x,y,cp,cf_x,y_plus\n";
    for (const auto& r : fs_out.faces) {
      os << r.x << ',' << r.y << ',' << r.cp << ',' << r.cf_x << ',' << r.y_plus << '\n';
    }
  }
  if (!o.out_json.empty()) {
    std::ofstream os(o.out_json);
    os << std::setprecision(17)
       << "{\"mesh\":\"" << o.mesh_path << "\",\"cells\":" << mesh.n_cells
       << ",\"turb\":\"" << o.turb_mode << "\",\"mean_solver\":\"" << o.mean_solver << "\""
       << ",\"mach\":" << o.mach << ",\"re\":" << o.reynolds << ",\"l_ref\":" << o.l_ref
       << ",\"s_ref\":" << o.s_ref << ",\"outer_iterations\":" << rep.outer_iterations
       << ",\"converged\":" << (rep.converged ? "true" : "false")
       << ",\"mean_initial_res\":" << mean_res_start
       << ",\"mean_final_res\":" << mean_res_end
       << ",\"CL\":" << fs_out.cl << ",\"CD\":" << fs_out.cd
       << ",\"CDp\":" << fs_out.cd_p << ",\"CDv\":" << fs_out.cd_v
       << ",\"yplus_min\":" << fs_out.yplus_min << ",\"yplus_avg\":" << fs_out.yplus_avg
       << ",\"yplus_max\":" << fs_out.yplus_max
       << ",\"reattach_x\":"
       << (std::isfinite(fs_out.reattach_x) ? std::to_string(fs_out.reattach_x) : "null")
       << ",\"mu_t_ratio_max\":" << mut_ratio_max
       << ",\"clip_total\":" << transport.clip_cells_total() << "}\n";
  }
  if (!o.save_solution_path.empty()) {
    if (!save_solution_binary(o.save_solution_path, mesh, states, turb)) {
      std::cerr << "rmesh_rans_main: failed to save --save-solution " << o.save_solution_path << "\n";
      return 1;
    }
  }
  return rep.mean_flow.aborted ? 1 : 0;
}

}  // namespace rans::app
