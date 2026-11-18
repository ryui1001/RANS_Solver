// ============================================================================
// ① 役割 (Role):
//    Blasius 平板境界層ベンチマーク検証（壁面摩擦係数 C_f・速度分布・保存則会計）ドライバ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - FlatPlateGenerator, ConstantViscosity / SutherlandViscosity, LaminarModel,
//      InviscidTerm, ViscousTerm, SteadyLocalTimeTerm, LusgsIntegrator, Solver
//    - C_f(x) = τ_w(x) / (0.5 ρ_∞ U_∞^2), C_{f,exact}(x) = 0.664 / sqrt(Re_x)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3, §8
//    - docs/refactoring_implementation_plan.md Task 4
// ============================================================================
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/flat_plate_generator.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/lusgs_integrator.hpp"

int main(int argc, char** argv) {
  using namespace rans;

  bool quick = false;
  std::string visc_mode = "constant";
  std::string out_path;
  int nx = 64;
  int ny = 48;
  double cfl = 8.0;
  long long steps = 5000;

  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--quick") {
      quick = true;
      nx = 24;
      ny = 16;
      steps = 30;
    } else if (arg == "--viscosity" && i + 1 < argc) visc_mode = argv[++i];
    else if (arg == "--nx" && i + 1 < argc) nx = std::stoi(argv[++i]);
    else if (arg == "--ny" && i + 1 < argc) ny = std::stoi(argv[++i]);
    else if (arg == "--cfl" && i + 1 < argc) cfl = std::stod(argv[++i]);
    else if (arg == "--steps" && i + 1 < argc) steps = std::stoll(argv[++i]);
    else if (arg == "--out" && i + 1 < argc) out_path = argv[++i];
    else {
      std::cerr << "unknown/incomplete option: " << arg << "\n";
      return 2;
    }
  }

  const IdealGas gas(1.4, 287.05, 0.72);
  const double p_inf = 101325.0, T_inf = 300.0, U_inf = 39.5326, L = 0.3048;
  const double rho_inf = p_inf / (gas.R() * T_inf);
  const double mu0 = 1.8e-5;
  const double nu_inf = mu0 / rho_inf;
  const double q_inf = 0.5 * rho_inf * U_inf * U_inf;

  const Mesh mesh = FlatPlateGenerator(
      {.nx = nx, .ny = ny, .nz = 1, .L = L, .U = U_inf, .nu = nu_inf}).build();

  std::unique_ptr<MolecularViscosity> mol_visc;
  if (visc_mode == "constant") mol_visc = std::make_unique<ConstantViscosity>(mu0);
  else if (visc_mode == "sutherland") mol_visc = std::make_unique<SutherlandViscosity>();
  else {
    std::cerr << "invalid --viscosity: " << visc_mode << "\n";
    return 2;
  }

  const FreestreamState fs{p_inf, T_inf, U_inf, 0.0, 0.0};
  BoundarySet bcs;
  bcs.add("inflow", std::make_unique<SubsonicInflowBc>(fs));
  bcs.add("outflow", std::make_unique<SubsonicOutflowBc>(p_inf));
  bcs.add("farfield", std::make_unique<FarfieldBc>(fs));
  bcs.add("symmetry", std::make_unique<SlipWallBc>());
  bcs.add("plate", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));

  auto visc = std::make_unique<ViscousTerm>(
      std::make_unique<LeastSquaresGradient>(mesh),
      std::move(mol_visc),
      std::make_unique<LaminarModel>());
  const ViscousTerm* visc_ptr = visc.get();

  EquationSystem eq(
      std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                     std::make_unique<RoeFlux>()),
      std::move(visc), nullptr, std::move(bcs),
      std::make_unique<SteadyLocalTimeTerm>(cfl));

  Solver solver(mesh, gas, std::move(eq), std::make_unique<LusgsIntegrator>(1.0));
  StateField states = make_uniform_field(
      mesh.n_cells,
      gas.to_conservative(Primitive{rho_inf, U_inf, 0.0, 0.0, p_inf, T_inf, 0.0}));
  const StepReport report = solver.run(states, {.max_steps = steps, .residual_tol = 1e-8});

  std::vector<double> x_cf, cf_num, cf_blasius;
  for (const WallMeasure& wm : visc_ptr->wall_measures()) {
    const double xf = mesh.faces[static_cast<std::size_t>(wm.face)].centroid[0];
    if (xf <= 1e-12) continue;
    const double re_x = U_inf * xf / nu_inf;
    x_cf.push_back(xf);
    cf_num.push_back(wm.tau_t / q_inf);
    cf_blasius.push_back(0.664 / std::sqrt(re_x));
  }

  std::ostringstream js;
  js << std::setprecision(17)
     << "{\"stage\":\"Blasius\",\"quick\":" << (quick ? "true" : "false")
     << ",\"nx\":" << nx << ",\"ny\":" << ny
     << ",\"viscosity\":\"" << visc_mode << "\""
     << ",\"steps\":" << report.steps
     << ",\"local_time\":" << (report.local_time ? "true" : "false")
     << ",\"initial_residual_l2\":" << report.initial_residual_l2
     << ",\"final_residual_l2\":" << report.final_residual_l2
     << ",\"converged\":" << (report.converged ? "true" : "false")
     << ",\"aborted\":" << (report.aborted ? "true" : "false")
     << ",\"x_cf\":[";
  for (std::size_t i = 0; i < x_cf.size(); ++i) js << (i ? "," : "") << x_cf[i];
  js << "],\"cf_num\":[";
  for (std::size_t i = 0; i < cf_num.size(); ++i) js << (i ? "," : "") << cf_num[i];
  js << "],\"cf_blasius\":[";
  for (std::size_t i = 0; i < cf_blasius.size(); ++i) js << (i ? "," : "") << cf_blasius[i];
  js << "]}";

  if (!out_path.empty()) {
    std::ofstream os(out_path);
    os << js.str() << "\n";
  }
  std::cout << js.str() << "\n";
  return report.aborted ? 1 : 0;
}
