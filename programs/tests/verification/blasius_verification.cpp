// ============================================================================
// ① 役割 (Role):
//    Blasius 平板境界層ベンチマーク検証（NASA GRC 条件・Newton-Krylov Line-SGS/SER・
//    Grid Sequencing・S5-C-06 / S5-R-07 acceptance JSON 出力）ドライバ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - FlatPlateGenerator, ConstantViscosity / SutherlandViscosity, LaminarModel,
//      InviscidTerm, ViscousTerm, SteadyLocalTimeTerm, LusgsIntegrator,
//      NewtonKrylovIntegrator (Line-SGS / SER), interpolate_structured_states
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3, §8
//    - docs/s5_criteria_proposal.md §5.7.1
// ============================================================================
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "blasius_report.hpp"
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
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/flat_plate_generator.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/grid_sequencing.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/line_sgs_preconditioner.hpp"
#include "rans/time/lusgs_integrator.hpp"
#include "rans/time/newton_krylov_integrator.hpp"

namespace {

using namespace rans;
using namespace rans::verif;

std::unique_ptr<InviscidFlux> make_flux(const std::string& mode, double mach_cut = 0.0,
                                        double ausm_mcoaf = 0.0, double ausm_kp = 0.0) {
  // mach_cut は l2roe 専用パラメータ（roe/ausm では無視。ausm_mcoaf/ausm_kp は ausm 専用の
  // 上書きで 0 は既定値のまま。低マッハ連成項の切り分け診断用）
  if (mode == "roe") return std::make_unique<RoeFlux>();
  if (mode == "l2roe") {
    RoeParams p;
    p.mach_cut = mach_cut;
    return std::make_unique<LowMachRoeFlux>(p);
  }
  if (mode == "rusanov") return std::make_unique<RusanovFlux>();
  if (mode == "ausm") {
    if (ausm_mcoaf > 0.0 || ausm_kp > 0.0) {
      AusmParams ap;
      if (ausm_mcoaf > 0.0) ap.M_coaf = ausm_mcoaf;
      if (ausm_kp > 0.0) ap.Kp = ausm_kp;
      return std::make_unique<AusmFlux>(ap);
    }
    return std::make_unique<AusmFlux>();
  }
  if (mode == "shus") return std::make_unique<ShusFlux>();
  if (mode == "slau") return std::make_unique<SlauFlux>();
  throw SolverError(ErrCode::InvalidParameter, "invalid flux mode: " + mode);
}

FarfieldMode parse_farfield_mode(const std::string& mode) {
  if (mode == "riemann") return FarfieldMode::Riemann;
  if (mode == "outflow_pressure") return FarfieldMode::OutflowPressure;
  throw SolverError(ErrCode::InvalidParameter, "invalid farfield mode: " + mode);
}

InflowMode parse_inflow_mode(const std::string& mode) {
  if (mode == "riemann") return InflowMode::Riemann;
  if (mode == "total") return InflowMode::TotalConditions;
  if (mode == "fixed_vel") return InflowMode::FixedVelocityTemp;
  throw SolverError(ErrCode::InvalidParameter, "invalid inflow mode: " + mode);
}

std::unique_ptr<MolecularViscosity> make_visc(const std::string& mode, double mu0) {
  if (mode == "constant") return std::make_unique<ConstantViscosity>(mu0);
  if (mode == "sutherland") return std::make_unique<SutherlandViscosity>();
  throw SolverError(ErrCode::InvalidParameter, "invalid viscosity mode: " + mode);
}

std::unique_ptr<SlopeLimiter> make_limiter(const std::string& mode) {
  if (mode == "vk") return std::make_unique<VenkatakrishnanLimiter>(1.0);
  if (mode == "va") return std::make_unique<VanAlbadaLimiter>(1.0);
  if (mode == "none") return std::make_unique<NoLimiter>();
  throw SolverError(ErrCode::InvalidParameter, "invalid limiter mode: " + mode);
}

std::unique_ptr<Reconstructor> make_recon(const std::string& mode,
                                          const std::string& limiter_mode,
                                          double kappa) {
  if (mode == "muscl") {
    return std::make_unique<MusclReconstructor>(make_limiter(limiter_mode), kappa);
  }
  if (mode == "upwind4") {
    return std::make_unique<Upwind4Reconstructor>();
  }
  throw SolverError(ErrCode::InvalidParameter, "invalid recon mode: " + mode);
}

double measure_freestream_rel(const BlasiusCond& c, const IdealGas& gas,
                              const std::string& flux_mode,
                              double mach_cut,
                              double ausm_mcoaf,
                              double ausm_kp,
                              const std::string& recon_mode,
                              const std::string& limiter_mode,
                              double recon_kappa,
                              FarfieldMode ff_mode,
                              InflowMode in_mode) {
  BoxSpec b{.nx = 8, .ny = 4, .nz = 1, .lx = 4.0, .ly = 2.0, .lz = 1.0};
  b.patch_names = {"inflow", "outflow", "symmetry", "farfield", "zmin", "zmax"};
  b.periodic_axes = {false, false, true};
  const Mesh m = BoxMeshGenerator(b).build();
  const FreestreamState fs{c.p, c.T, c.U, 0.0, 0.0};
  BoundarySet bcs;
  bcs.add("inflow", std::make_unique<SubsonicInflowBc>(fs, in_mode));
  bcs.add("outflow", std::make_unique<SubsonicOutflowBc>(c.p));
  bcs.add("farfield", std::make_unique<FarfieldBc>(fs, ff_mode));
  bcs.add("symmetry", std::make_unique<SlipWallBc>());
  EquationSystem eq(
      std::make_unique<InviscidTerm>(make_recon(recon_mode, limiter_mode, recon_kappa),
                                     make_flux(flux_mode, mach_cut, ausm_mcoaf, ausm_kp)),
      std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(m),
                                    std::make_unique<ConstantViscosity>(c.mu),
                                    std::make_unique<LaminarModel>()),
      nullptr, std::move(bcs), std::make_unique<SteadyLocalTimeTerm>(8.0));
  StateField st = make_uniform_field(
      m.n_cells, gas.to_conservative(Primitive{c.rho, c.U, 0.0, 0.0, c.p, c.T, 0.0}));
  ResidualWorkspace ws;
  eq.evaluate(m, gas, st, ws);
  double rel = 0.0;
  for (long long ci = 0; ci < m.n_cells; ++ci) {
    const double inv = m.cell_inv_volume[static_cast<std::size_t>(ci)];
    const Flux5& f = ws.residual[static_cast<std::size_t>(ci)];
    rel = std::fmax(rel, std::fabs(f.mass * inv) / (c.rho * c.U));
    rel = std::fmax(rel, std::fabs(f.mx * inv) / (c.rho * c.U * c.U + c.p));
    rel = std::fmax(rel, std::fabs(f.my * inv) / (c.rho * c.U * c.U + c.p));
    rel = std::fmax(rel, std::fabs(f.mz * inv) / (c.rho * c.U * c.U + c.p));
    rel = std::fmax(rel, std::fabs(f.energy * inv) / (c.rho * c.U * gas.R() * c.T));
  }
  return rel;
}

struct GridSeed {
  Mesh mesh;
  int nx = 0;
  int ny = 0;
  StateField states;
};

BlasiusGridResult run_one_grid(int nx, int ny, const BlasiusCond& c, const IdealGas& gas,
                               const std::string& flux_mode, double mach_cut, double ausm_mcoaf,
                               double ausm_kp,
                               const std::string& visc_mode,
                               const std::string& recon_mode, const std::string& limiter_mode,
                               double recon_kappa, FarfieldMode ff_mode, InflowMode in_mode,
                               const std::string& solver_mode, double cfl, double x_cluster,
                               long long max_steps, long long warm_steps,
                               const GridSeed* coarse_seed, GridSeed* out_seed,
                               int gmres_restart = 0, PrecondOptions popt = {}) {
  BlasiusGridResult r;
  r.nx = nx;
  r.ny = ny;
  r.x_cluster = x_cluster;
  const std::vector<double> eta = blasius_eta_nodes(ny);
  const double scale = std::sqrt(2.0 * c.nu * c.L / c.U);
  Mesh mesh = FlatPlateGenerator(
      {.nx = nx, .ny = ny, .nz = 1, .L = c.L, .U = c.U, .nu = c.nu,
       .x_cluster = x_cluster, .eta = eta}).build();
  r.n_cells = mesh.n_cells;
  r.cfl_used = cfl;
  r.wall_eta1 = 0.5 * (eta[0] + eta[1]);
  r.wall_eta_interface = eta[1];
  r.h_far = eta.back() * scale;
  r.h_eff = std::sqrt(1.0 / (static_cast<double>(nx) * static_cast<double>(ny)));
  r.wall_topology_ok = check_blasius_topology(mesh, nx, ny, r.topo, r.topo_note);

  StateField states;
  if (coarse_seed != nullptr && !coarse_seed->states.empty()) {
    states = interpolate_structured_states(coarse_seed->mesh, coarse_seed->nx, coarse_seed->ny,
                                           coarse_seed->states, mesh, nx, ny, gas);
    r.initial_state = "interpolated_from_" + std::to_string(coarse_seed->nx) + "x" +
                      std::to_string(coarse_seed->ny);
  } else {
    states = make_uniform_field(
        mesh.n_cells, gas.to_conservative(Primitive{c.rho, c.U, 0.0, 0.0, c.p, c.T, 0.0}));
    r.initial_state = "uniform_freestream";
  }

  auto make_eq = [&]() -> std::pair<EquationSystem, const ViscousTerm*> {
    const FreestreamState fs{c.p, c.T, c.U, 0.0, 0.0};
    BoundarySet bcs;
    bcs.add("inflow", std::make_unique<SubsonicInflowBc>(fs, in_mode));
    bcs.add("outflow", std::make_unique<SubsonicOutflowBc>(c.p));
    bcs.add("farfield", std::make_unique<FarfieldBc>(fs, ff_mode));
    bcs.add("symmetry", std::make_unique<SlipWallBc>());
    bcs.add("plate", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
    auto visc = std::make_unique<ViscousTerm>(
        std::make_unique<LeastSquaresGradient>(mesh), make_visc(visc_mode, c.mu),
        std::make_unique<LaminarModel>());
    const ViscousTerm* vptr = visc.get();
    EquationSystem eq(
        std::make_unique<InviscidTerm>(make_recon(recon_mode, limiter_mode, recon_kappa),
                                       make_flux(flux_mode, mach_cut, ausm_mcoaf, ausm_kp)),
        std::move(visc), nullptr, std::move(bcs), std::make_unique<SteadyLocalTimeTerm>(cfl));
    return {std::move(eq), vptr};
  };

  const auto t0 = std::chrono::steady_clock::now();
  StepReport rep;
  std::vector<WallMeasure> wall_measures;
  ResidualWorkspace final_ws;

  if (solver_mode == "newton") {
    r.solver = "newton_kgmres_line_sgs";
    if (warm_steps > 0) {
      auto [weq, wv] = make_eq();
      (void)wv;
      Solver wsolver(mesh, gas, std::move(weq), std::make_unique<LusgsIntegrator>(1.0));
      (void)wsolver.run(states, {.max_steps = warm_steps, .residual_tol = 1e-30});
    }
    auto [neq, nv] = make_eq();
    NewtonKrylovConfig nk;
    if (gmres_restart > 0) {
      // restart スキャン用の診断上書き（本番実行は 0 のまま・GmresConfig 既定に従う）。
      nk.gmres.restart = gmres_restart;
      nk.gmres.max_iter = gmres_restart;
    }
    r.gmres_restart = nk.gmres.restart;
    // 前処理設定は実行コマンドで選択可（既定値は現行構成と同一・JSON に実効値を記録）。
    auto nk_int = std::make_unique<NewtonKrylovIntegrator>(
        nk, std::make_unique<LineSgsPreconditioner>(popt));
    NewtonKrylovIntegrator* probe = nk_int.get();  // nsolver が所有・スコープ内有効
    Solver nsolver(mesh, gas, std::move(neq), std::move(nk_int));
    rep = nsolver.run(states, {.max_steps = max_steps, .residual_tol = 1e-8, .report_every = 1});
    final_ws = nsolver.workspace();
    if (rep.converged) {
      record_boundary_account(c, gas, final_ws, r);
      double bc_max = std::fmax(r.bc_mass, std::fmax(r.bc_momentum, r.bc_energy));
      // 境界収支が公差に入るまで polish を再評価つきで最大 3 回×60 steps 適用する。
      // 発動条件（bc_max > 5e-11）も受入基準②（≤5e-11）も不変で、基準達成済み実行には
      // 一切作用しない（単発 60 steps・tol 係数 0.5 から強化したが、発動系自体は同一）。
      // 背景: 2026-11-21 restart スキャンで低 restart は収束突破点の最終残差が高くなり
      // （r120: 1.5e-9〜3.6e-9 vs r360: 1e-10 台）単発 polish では尾が残り ② 超過。
      // 実測表: docs/s5_implementation.md「GMRES restart スキャン」節。
      for (int pass = 0; pass < 3 && bc_max > 5e-11; ++pass) {
        const double pol_tol = std::fmax(1e-6, std::fmin(0.05, (2e-11 / bc_max) * 0.1));
        const StepReport prep = nsolver.run(
            states, {.max_steps = 60, .residual_tol = pol_tol, .reset_integrator = false});
        rep.steps += prep.steps;
        if (prep.final_residual_l2 > 0.0 && prep.final_residual_l2 < rep.final_residual_l2) {
          rep.final_residual_l2 = prep.final_residual_l2;
        }
        final_ws = nsolver.workspace();
        record_boundary_account(c, gas, final_ws, r);
        bc_max = std::fmax(r.bc_mass, std::fmax(r.bc_momentum, r.bc_energy));
      }
    }
    r.matvecs_total = probe->total_gmres_matvecs();  // 本走+polish 累計（begin_run は本走のみ）
    r.matvecs_max_step = probe->matvecs_max_step();
    r.ew_eta_min = probe->ew_eta_min();
    r.ew_eta_median = probe->ew_eta_median();
    r.ew_eta_max = probe->ew_eta_max();
    r.precond_apply_s = probe->precond_apply_s();
    if (const NewtonPreconditioner* pc = probe->preconditioner()) {
      const PrecondOptions po = pc->options();
      r.precond_omega = po.omega;
      r.precond_diag_mult = po.diag_mult;
      r.precond_low_mach = po.low_mach;
      r.precond_nsweeps = po.nsweeps;
      r.precond_scheme = pc->scheme_name();
    }
    wall_measures = nv->wall_measures();
  } else {
    r.solver = "implicit_lu_sgs";
    auto [leq, lv] = make_eq();
    Solver lsolver(mesh, gas, std::move(leq), std::make_unique<LusgsIntegrator>(1.0));
    rep = lsolver.run(states, {.max_steps = max_steps, .residual_tol = 1e-8});
    final_ws = lsolver.workspace();
    wall_measures = lv->wall_measures();
  }
  r.walltime = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  r.steps = rep.steps;
  r.residual0 = rep.initial_residual_l2;
  r.residual_final = rep.final_residual_l2;
  r.residual_ratio = rep.initial_residual_l2 > 0.0 ? rep.final_residual_l2 / rep.initial_residual_l2 : 0.0;
  r.converged = rep.converged;
  r.aborted = rep.aborted;
  r.plateau = !rep.converged && !rep.aborted;
  r.abort_step = rep.abort_step;
  r.abort_detail = rep.abort_detail;
  r.dt_min = rep.dt_min;
  r.dt_max = rep.dt_max;
  r.refreshed = !rep.aborted;

  record_boundary_account(c, gas, final_ws, r);
  sample_blasius_fields(mesh, gas, c, states, wall_measures, r);
  if (out_seed != nullptr) {
    out_seed->nx = nx;
    out_seed->ny = ny;
    out_seed->mesh = std::move(mesh);
    out_seed->states = std::move(states);
  }
  return r;
}

void append_blasius_field_json(std::ostream& s, const Mesh& mesh, const IdealGas& gas,
                               const BlasiusCond& c, const StateField& states,
                               int nx, int ny) {
  const std::size_t n = static_cast<std::size_t>(mesh.n_cells);
  if (n != static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) ||
      states.size() != n || mesh.cell_centroid.size() != 3 * n) {
    throw SolverError(ErrCode::CountMismatch,
                      "cell count mismatch in field JSON export",
                      "append_blasius_field_json");
  }
  const double q_inf = 0.5 * c.rho * c.U * c.U;
  std::vector<double> cell_x(n), cell_y(n), u_over_U(n), v_over_U(n), cp(n), p_over_pinf(n);
  for (std::size_t ci = 0; ci < n; ++ci) {
    const Primitive w = gas.to_primitive(states[ci], static_cast<long long>(ci));
    cell_x[ci] = mesh.cell_centroid[3 * ci + 0];
    cell_y[ci] = mesh.cell_centroid[3 * ci + 1];
    u_over_U[ci] = w.u / c.U;
    v_over_U[ci] = w.v / c.U;
    cp[ci] = (w.p - c.p) / q_inf;
    p_over_pinf[ci] = w.p / c.p;
  }
  auto write_arr = [&](const char* key, const std::vector<double>& vals) {
    s << ",\"" << key << "\":[";
    for (std::size_t i = 0; i < vals.size(); ++i) {
      if (i > 0) s << ",";
      s << vals[i];
    }
    s << "]";
  };
  s << ",\"field_nx\":" << nx << ",\"field_ny\":" << ny;
  write_arr("cell_x", cell_x);
  write_arr("cell_y", cell_y);
  write_arr("field_u_over_U", u_over_U);
  write_arr("field_v_over_U", v_over_U);
  write_arr("field_cp", cp);
  write_arr("field_p_over_pinf", p_over_pinf);
}

}  // namespace

int main(int argc, char** argv) {
  bool quick = false;
  bool acceptance_mode = false;
  bool grid_seq = true;
  bool emit_field = true;
  std::string visc_mode = "constant";
  // 本番既定流束: slau（2026-11-20 人間決定・採用テスト ①〜④ 全格子合格による切替。
  // 従来既定 l2roe は --flux l2roe で選択可・参考基準 results/S5/ausm/blasius_l2roe_ref.json は
  // l2roe 実行のまま不変）。
  std::string flux_mode = "slau";
  std::string recon_mode = "upwind4";
  std::string limiter_mode = "va";
  std::string farfield_mode_str = "outflow_pressure";
  std::string inflow_mode_str = "riemann";
  double recon_kappa = 1.0 / 3.0;
  double mach_cut = 0.0;
  double ausm_mcoaf = 0.0;  // ausm 専用 M_coaf 上書き（0=既定 1e-2。診断用）
  double ausm_kp = 0.0;     // ausm 専用 Kp 上書き（0=既定 1/4。診断用）
  double mach_scale = 1.0;  // 対照マッハ掃引用の U・M 倍率（診断用・cf 参照は失効）
  double x_cluster = 0.0;
  std::string solver_mode = "newton";
  std::string dataset_dir;
  std::string out_path;
  int nx = 64, ny = 48;
  double cfl = 8.0;
  long long steps = 200;
  long long warm = 200;
  int gmres_restart = 0;  // GMRES restart/max_iter 上書き（0=GmresConfig 既定のまま・スキャン用診断オプション）
  PrecondOptions popt;    // 前処理設定の実行時上書き（既定値は現行構成と同一・S5.5 スキャン配線）

  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--quick") { quick = true; nx = 24; ny = 16; steps = 30; solver_mode = "lusgs"; }
    else if (arg == "--acceptance" || arg == "--series") { acceptance_mode = true; }
    else if (arg == "--field") { emit_field = true; }
    else if (arg == "--no-field") { emit_field = false; }
    else if (arg == "--no-grid-seq") { grid_seq = false; }
    else if (arg == "--viscosity" && i + 1 < argc) visc_mode = argv[++i];
    else if (arg == "--flux" && i + 1 < argc) flux_mode = argv[++i];
    else if (arg == "--mcut" && i + 1 < argc) mach_cut = std::stod(argv[++i]);
    else if (arg == "--ausm-mcoaf" && i + 1 < argc) ausm_mcoaf = std::stod(argv[++i]);
    else if (arg == "--ausm-kp" && i + 1 < argc) ausm_kp = std::stod(argv[++i]);
    else if (arg == "--mach-scale" && i + 1 < argc) mach_scale = std::stod(argv[++i]);
    else if (arg == "--x-cluster" && i + 1 < argc) x_cluster = std::stod(argv[++i]);
    else if (arg == "--recon" && i + 1 < argc) recon_mode = argv[++i];
    else if (arg == "--limiter" && i + 1 < argc) limiter_mode = argv[++i];
    else if (arg == "--farfield" && i + 1 < argc) farfield_mode_str = argv[++i];
    else if (arg == "--inflow" && i + 1 < argc) inflow_mode_str = argv[++i];
    else if (arg == "--kappa" && i + 1 < argc) recon_kappa = std::stod(argv[++i]);
    else if (arg == "--solver" && i + 1 < argc) solver_mode = argv[++i];
    else if (arg == "--dataset" && i + 1 < argc) dataset_dir = argv[++i];
    else if (arg == "--nx" && i + 1 < argc) nx = std::stoi(argv[++i]);
    else if (arg == "--ny" && i + 1 < argc) ny = std::stoi(argv[++i]);
    else if (arg == "--cfl" && i + 1 < argc) cfl = std::stod(argv[++i]);
    else if (arg == "--steps" && i + 1 < argc) steps = std::stoll(argv[++i]);
    else if (arg == "--warm" && i + 1 < argc) warm = std::stoll(argv[++i]);
    else if (arg == "--gmres-restart" && i + 1 < argc) gmres_restart = std::stoi(argv[++i]);
    else if (arg == "--omega" && i + 1 < argc) popt.omega = std::stod(argv[++i]);
    else if (arg == "--diag-mult" && i + 1 < argc) popt.diag_mult = std::stod(argv[++i]);
    else if (arg == "--low-mach" && i + 1 < argc) popt.low_mach = std::stoi(argv[++i]) != 0;
    else if (arg == "--nsweeps" && i + 1 < argc) popt.nsweeps = std::stoi(argv[++i]);
    else if (arg == "--scheme" && i + 1 < argc) {
      const std::string s = argv[++i];
      popt.scheme = (s == "rb" || s == "redblack") ? StreamScheme::RedBlackGS
                                                   : StreamScheme::SymmetricLineGS;
    }
    else if (arg == "--out" && i + 1 < argc) out_path = argv[++i];
    else {
      std::cerr << "unknown/incomplete option: " << arg << "\n";
      return 2;
    }
  }

  const FarfieldMode ff_mode = parse_farfield_mode(farfield_mode_str);
  const InflowMode in_mode = parse_inflow_mode(inflow_mode_str);

  BlasiusCond c;
  const IdealGas gas(c.gamma, c.R, c.Pr);
  c.rho = c.p / (c.R * c.T);
  c.mu = c.rho * c.nu;
  c.kappa = c.mu * gas.cp() / c.Pr;
  if (mach_scale != 1.0) {  // 診断用: 一様条件の M のみ変更（Re_L・格子高さも従属に変化）
    c.U *= mach_scale;
    c.M *= mach_scale;
  }
  c.ReL = c.U * c.L / c.nu;

  if (acceptance_mode) {
    const int series[3][2] = {{64, 48}, {128, 64}, {256, 96}};
    std::vector<BlasiusGridResult> grids;
    GridSeed seed;
    bool has_seed = false;
    for (int gi = 0; gi < 3; ++gi) {
      GridSeed next_seed;
      const long long w = (gi == 0 || !has_seed) ? warm : 0;
      BlasiusGridResult gr = run_one_grid(
          series[gi][0], series[gi][1], c, gas, flux_mode, mach_cut, ausm_mcoaf, ausm_kp,
          visc_mode, recon_mode,
          limiter_mode, recon_kappa, ff_mode, in_mode, solver_mode, cfl, x_cluster, steps, w,
          (grid_seq && has_seed) ? &seed : nullptr,
          grid_seq ? &next_seed : nullptr, gmres_restart, popt);
      std::cerr << "Blasius " << gr.nx << "x" << gr.ny << " solver=" << gr.solver
                << " steps=" << gr.steps << " ratio=" << gr.residual_ratio
                << " bc_max=" << std::fmax(gr.bc_mass, std::fmax(gr.bc_momentum, gr.bc_energy))
                << " wall=" << gr.walltime << "s";
      if (gr.aborted) {
        std::cerr << " ABORTED(step=" << gr.abort_step << "): " << gr.abort_detail;
      }
      std::cerr << "\n";
      if (grid_seq && !gr.aborted && !next_seed.states.empty()) {
        seed = std::move(next_seed);
        has_seed = true;
      } else {
        has_seed = false;
      }
      grids.push_back(std::move(gr));
    }
    const double fs_rel =
        measure_freestream_rel(c, gas, flux_mode, mach_cut, ausm_mcoaf, ausm_kp, recon_mode,
                               limiter_mode, recon_kappa, ff_mode, in_mode);
    std::string scheme_cap = "Rusanov";
    if (flux_mode == "roe") scheme_cap = "Roe";
    else if (flux_mode == "l2roe") scheme_cap = "L2Roe";
    else if (flux_mode == "ausm") scheme_cap = "AUSM+-up";
    else if (flux_mode == "shus") scheme_cap = "SHUS";
    else if (flux_mode == "slau") scheme_cap = "SLAU";
    const std::string recon_cap = (recon_mode == "muscl") ? "MUSCL" : "Upwind4";
    const std::string json = build_blasius_acceptance_json(
        c, gas, scheme_cap, dataset_dir, cfl, steps, quick, grid_seq, fs_rel, grids,
        recon_cap, recon_kappa);
    if (!out_path.empty()) {
      std::ofstream os(out_path);
      os << json << "\n";
    }
    std::cout << json << "\n";
    return 0;
  }

  std::vector<BlasiusGridResult> single;
  GridSeed single_seed;
  single.push_back(run_one_grid(
      nx, ny, c, gas, flux_mode, mach_cut, ausm_mcoaf, ausm_kp, visc_mode, recon_mode, limiter_mode,
      recon_kappa, ff_mode, in_mode, solver_mode, cfl, x_cluster, steps, warm, nullptr,
      emit_field ? &single_seed : nullptr, gmres_restart, popt));
  const BlasiusRefMeta meta = evaluate_blasius_references(c, dataset_dir, single);
  const BlasiusGridResult& r = single[0];
  std::ostringstream js;
  js << std::setprecision(17)
     << "{\"stage\":\"Blasius\",\"quick\":" << (quick ? "true" : "false")
     << ",\"nx\":" << r.nx << ",\"ny\":" << r.ny
     << ",\"L\":" << c.L << ",\"M\":" << c.M << ",\"Re_L\":" << c.ReL
     << ",\"solver\":\"" << r.solver << "\",\"flux\":\"" << flux_mode
     << "\",\"farfield\":\"" << farfield_mode_str << "\",\"inflow\":\"" << inflow_mode_str
     << "\",\"recon\":\"" << recon_mode << "\"";
  if (recon_mode == "muscl") {
    js << ",\"limiter\":\"" << limiter_mode << "\",\"kappa\":" << recon_kappa;
  }
  js << ",\"viscosity\":\"" << visc_mode << "\",\"steps\":" << r.steps
     << ",\"walltime\":" << r.walltime
     << ",\"initial_residual_l2\":" << r.residual0
     << ",\"final_residual_l2\":" << r.residual_final
     << ",\"residual_ratio\":" << r.residual_ratio
     << ",\"converged\":" << (r.converged ? "true" : "false")
     << ",\"aborted\":" << (r.aborted ? "true" : "false")
     << ",\"reference_available\":" << (meta.ref_ok ? "true" : "false")
     << ",\"e_max_u\":" << r.e_max_u << ",\"e_l2_u\":" << r.e_l2_u
     << ",\"e_max_cf\":" << r.e_max_cf << ",\"e_l2_cf\":" << r.e_l2_cf;
  append_blasius_profile_json(js, r);
  if (emit_field) {
    append_blasius_field_json(js, single_seed.mesh, gas, c, single_seed.states,
                              single_seed.nx, single_seed.ny);
  }
  js << "}";
  if (!out_path.empty()) {
    std::ofstream os(out_path);
    os << js.str() << "\n";
  }
  std::cout << js.str() << "\n";
  return r.aborted ? 1 : 0;
}
