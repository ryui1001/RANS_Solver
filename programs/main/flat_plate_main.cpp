// ============================================================================
// ① 役割 (Role):
//    層流平板境界層解析の標準工場（ドライバ）実行プログラム。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - FlatPlateGenerator, IdealGas, ConstantViscosity / SutherlandViscosity,
//      LaminarModel, InviscidTerm, ViscousTerm, BoundarySet, SteadyLocalTimeTerm,
//      LusgsIntegrator, Solver を部品として組み立てて実行
//    - --field-out 指定時は通常終了・異常終了の解場を write_field_dump で保存
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §1, §4.3, §8
//    - docs/refactoring_implementation_plan.md Task 4
// ============================================================================
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <string>

#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/flux/rusanov_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/io/field_dump.hpp"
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
#include "rans/time/lusgs_integrator.hpp"

int main(int argc, char** argv) {
  using namespace rans;

  std::string visc_mode = "constant";
  std::string flux_mode = "roe";
  std::string recon_mode = "upwind4";
  std::string out_path;
  std::string field_out;
  double cfl = 8.0;
  long long steps = 200;
  int nx = 32;
  int ny = 24;

  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    auto next = [&](const char* flag) -> std::string {
      if (i + 1 >= argc) {
        std::cerr << "missing argument for " << flag << "\n";
        std::exit(2);
      }
      return argv[++i];
    };
    if (arg == "--viscosity") visc_mode = next("--viscosity");
    else if (arg == "--flux") flux_mode = next("--flux");
    else if (arg == "--recon") recon_mode = next("--recon");
    else if (arg == "--cfl") cfl = std::stod(next("--cfl"));
    else if (arg == "--steps") steps = std::stoll(next("--steps"));
    else if (arg == "--nx") nx = std::stoi(next("--nx"));
    else if (arg == "--ny") ny = std::stoi(next("--ny"));
    else if (arg == "--out") out_path = next("--out");
    else if (arg == "--field-out") field_out = next("--field-out");
    else if (arg == "--help") {
      std::cout << "Usage: flat_plate_main [--viscosity constant|sutherland] "
                   "[--flux roe|rusanov] [--recon upwind4|muscl2|first] "
                    "[--cfl 8.0] [--steps 200] [--nx 32] [--ny 24] [--out path] "
                    "[--field-out stem]\n";
      return 0;
    } else {
      std::cerr << "unknown option: " << arg << "\n";
      return 2;
    }
  }

  const IdealGas gas(1.4, 287.05, 0.72);
  const double p_inf = 101325.0;
  const double T_inf = 300.0;
  const double rho_inf = p_inf / (gas.R() * T_inf);
  const double U_inf = 39.5326;
  const double mu0 = 1.8e-5;
  const double nu_inf = mu0 / rho_inf;

  // 1. Mesh builder
  const Mesh mesh = FlatPlateGenerator(
      {.nx = nx, .ny = ny, .nz = 1, .L = 0.3048, .U = U_inf, .nu = nu_inf}).build();

  // 2. Molecular viscosity & turbulence model
  std::unique_ptr<MolecularViscosity> mol_visc;
  if (visc_mode == "constant") {
    mol_visc = std::make_unique<ConstantViscosity>(mu0);
  } else if (visc_mode == "sutherland") {
    mol_visc = std::make_unique<SutherlandViscosity>(1.716e-5, 273.15, 110.4);
  } else {
    std::cerr << "invalid --viscosity: " << visc_mode << "\n";
    return 2;
  }

  // 3. Reconstructor & Riemann flux
  std::unique_ptr<Reconstructor> recon;
  if (recon_mode == "upwind4") {
    recon = std::make_unique<Upwind4Reconstructor>();
  } else if (recon_mode == "muscl2") {
    recon = std::make_unique<MusclReconstructor>(
        std::make_unique<VenkatakrishnanLimiter>(1.0));
  } else if (recon_mode == "first") {
    recon = std::make_unique<FirstOrderReconstructor>();
  } else {
    std::cerr << "invalid --recon: " << recon_mode << "\n";
    return 2;
  }

  std::unique_ptr<InviscidFlux> flux;
  if (flux_mode == "roe") {
    flux = std::make_unique<RoeFlux>();
  } else if (flux_mode == "rusanov") {
    flux = std::make_unique<RusanovFlux>();
  } else {
    std::cerr << "invalid --flux: " << flux_mode << "\n";
    return 2;
  }

  // 4. Boundary conditions
  const FreestreamState fs{p_inf, T_inf, U_inf, 0.0, 0.0};
  BoundarySet bcs;
  bcs.add("inflow", std::make_unique<SubsonicInflowBc>(fs));
  bcs.add("outflow", std::make_unique<SubsonicOutflowBc>(p_inf));
  bcs.add("farfield", std::make_unique<FarfieldBc>(fs));
  bcs.add("symmetry", std::make_unique<SlipWallBc>());
  bcs.add("plate", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));

  // 5. Equation system & LU-SGS integrator
  EquationSystem eq(
      std::make_unique<InviscidTerm>(std::move(recon), std::move(flux)),
      std::make_unique<ViscousTerm>(
          std::make_unique<LeastSquaresGradient>(mesh),
          std::move(mol_visc),
          std::make_unique<LaminarModel>()),
      nullptr,
      std::move(bcs),
      std::make_unique<SteadyLocalTimeTerm>(cfl));

  Solver solver(mesh, gas, std::move(eq), std::make_unique<LusgsIntegrator>(1.0));

  StateField states = make_uniform_field(
      mesh.n_cells,
      gas.to_conservative(Primitive{rho_inf, U_inf, 0.0, 0.0, p_inf, T_inf, 0.0}));
  const auto dump_field = [&](const FieldDumpRun& run) {
    if (field_out.empty()) return;
    const ViscousTerm* viscous = solver.equation().viscous();
    if (!viscous) {
      std::cerr << "flat_plate_main: 粘性項がないため解場を出力できません\n";
      return;
    }
    try {
      WallDistance wd({.wall_patch_names = {"plate"}, .n_candidate_faces = 4});
      const WallDistanceField& wf = wd.compute(mesh);
      const FieldDumpSpec spec{
          .case_name = "flat_plate",
          .mesh_name = "flat_plate_" + std::to_string(nx) + "x" + std::to_string(ny),
          .wall_patch_names = {"plate"},
          .fs = {.p_inf = p_inf, .T_inf = T_inf, .rho_inf = rho_inf,
                 .q_inf = 0.5 * rho_inf * U_inf * U_inf,
                 .gamma = gas.gamma(), .R = gas.R(), .mu_inf = mu0, .nu_inf = nu_inf,
                 .U_inf = {fs.u, fs.v, fs.w}},
          .run = run};
      write_field_dump(field_out, spec,
                       {.mesh = &mesh, .gas = &gas, .states = &states, .wall = &wf,
                        .mu_mol = viscous->mu_mol(), .mu_t = viscous->mu_t(),
                        .residual = solver.workspace().residual,
                        .wall_measures = viscous->wall_measures()});
    } catch (const SolverError& e) {
      // 出力失敗で計算側の終了コードや元の例外情報を覆い隠さない。
      std::cerr << "flat_plate_main: 解場出力に失敗しました: " << e.what() << "\n";
    }
  };

  StepReport report;
  try {
    report = solver.run(states, {.max_steps = steps, .residual_tol = 1e-8});
  } catch (const SolverError& e) {
    if (field_out.empty()) throw;
    std::cerr << "flat_plate_main: " << e.what() << "\n";
    // run() の内部報告は返らないため、反復数は -1、未取得の残差はメタで null。
    dump_field({.steps = -1,
                .initial_residual_l2 = std::numeric_limits<double>::quiet_NaN(),
                .final_residual_l2 = std::numeric_limits<double>::quiet_NaN(),
                .converged = false, .aborted = true, .abort_detail = e.what()});
    return 3;
  }

  std::cout << std::setprecision(8)
            << "flat_plate_main: nx=" << nx << " ny=" << ny
            << " viscosity=" << visc_mode << " flux=" << flux_mode
            << " recon=" << recon_mode << " steps=" << report.steps
            << " local_time=" << (report.local_time ? "true" : "false")
            << " init_res=" << report.initial_residual_l2
            << " final_res=" << report.final_residual_l2
            << " converged=" << (report.converged ? "true" : "false")
            << " aborted=" << (report.aborted ? "true" : "false") << "\n";

  if (!out_path.empty()) {
    std::ofstream os(out_path);
    os << std::setprecision(17)
       << "{\"nx\":" << nx << ",\"ny\":" << ny
       << ",\"viscosity\":\"" << visc_mode << "\""
       << ",\"flux\":\"" << flux_mode << "\""
       << ",\"recon\":\"" << recon_mode << "\""
       << ",\"steps\":" << report.steps
       << ",\"local_time\":" << (report.local_time ? "true" : "false")
       << ",\"initial_residual_l2\":" << report.initial_residual_l2
       << ",\"final_residual_l2\":" << report.final_residual_l2
       << ",\"converged\":" << (report.converged ? "true" : "false")
       << ",\"aborted\":" << (report.aborted ? "true" : "false")
       << "}\n";
  }

  dump_field({.steps = report.steps,
              .initial_residual_l2 = report.initial_residual_l2,
              .final_residual_l2 = report.final_residual_l2,
              .converged = report.converged, .aborted = report.aborted,
              .abort_detail = report.abort_detail});
  return report.aborted ? 1 : 0;
}
