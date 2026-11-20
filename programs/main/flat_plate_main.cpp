// ============================================================================
// ① 役割 (Role):
//    層流平板境界層解析の標準工場（ドライバ）実行プログラム。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - FlatPlateGenerator, IdealGas, ConstantViscosity / SutherlandViscosity,
//      LaminarModel, InviscidTerm, ViscousTerm, BoundarySet, SteadyLocalTimeTerm,
//      LusgsIntegrator, Solver を部品として組み立てて実行
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §1, §4.3, §8
//    - docs/refactoring_implementation_plan.md Task 4
// ============================================================================
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>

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
#include "rans/mesh/flat_plate_generator.hpp"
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
    else if (arg == "--help") {
      std::cout << "Usage: flat_plate_main [--viscosity constant|sutherland] "
                   "[--flux roe|rusanov|ausm|shus|slau] [--recon upwind4|muscl2|first] "
                   "[--cfl 8.0] [--steps 200] [--nx 32] [--ny 24] [--out path]\n";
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
  } else if (flux_mode == "ausm") {
    flux = std::make_unique<AusmFlux>();  // Liou 2006 AUSM+-up（既定係数 Kp=1/4, Ku=3/4, M_coaf=1e-2）
  } else if (flux_mode == "shus") {
    flux = std::make_unique<ShusFlux>();  // 嶋・城之内 SHUS（立石論文 Eq.4.12-4.19・パラメータなし）
  } else if (flux_mode == "slau") {
    flux = std::make_unique<SlauFlux>();  // Shima-Kitamura 2009 SLAU（SU2 準拠・パラメータなし）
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
  const StepReport report = solver.run(states, {.max_steps = steps, .residual_tol = 1e-8});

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

  return report.aborted ? 1 : 0;
}
