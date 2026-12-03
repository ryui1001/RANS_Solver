// ============================================================================
// ① 役割 (Role):
//    Euler 検証（一様流保持 V1、エントロピー波 V4、音波格子収束 V5）の工場ドライバ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - BoxMeshGenerator, IdealGas, InviscidTerm, BoundarySet, UniformTimeTerm,
//      SspRk2Integrator, Solver を組み立てて空間収束次数 p_obs を計測
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3, §8
//    - docs/refactoring_implementation_plan.md Task 4
// ============================================================================
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/flux/rusanov_flux.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/time/ssprk2_integrator.hpp"

namespace {

using namespace rans;

std::unique_ptr<Reconstructor> make_recon(const std::string& name) {
  if (name == "upwind4") return std::make_unique<Upwind4Reconstructor>();
  if (name == "muscl2") {
    return std::make_unique<MusclReconstructor>(
        std::make_unique<VenkatakrishnanLimiter>(1.0));
  }
  if (name == "first") return std::make_unique<FirstOrderReconstructor>();
  throw SolverError(ErrCode::InvalidParameter, "unknown recon: " + name);
}

std::unique_ptr<InviscidFlux> make_flux(const std::string& name) {
  if (name == "roe") return std::make_unique<RoeFlux>();
  if (name == "rusanov") return std::make_unique<RusanovFlux>();
  throw SolverError(ErrCode::InvalidParameter, "unknown flux: " + name);
}

double run_v5_grid(int nx, const IdealGas& gas, const std::string& flux_name,
                   const std::string& recon_name) {
  BoxSpec spec;
  spec.nx = nx;
  spec.ny = 1;
  spec.nz = 1;
  spec.lx = 1.0;
  spec.ly = 0.1;
  spec.lz = 0.1;
  spec.periodic_axes = {true, true, true};
  const Mesh mesh = BoxMeshGenerator(spec).build();

  const double rho0 = 1.225, p0 = 101325.0;
  const double a0 = std::sqrt(gas.gamma() * p0 / rho0);
  const double eps = 1e-5;
  const double t_final = 0.25 / a0;

  auto exact = [&](double x, double t) {
    const double s = std::sin(2.0 * M_PI * (x - a0 * t));
    return gas.to_conservative(Primitive{
        rho0 * (1.0 + eps * s), a0 * eps * s, 0.0, 0.0,
        p0 * (1.0 + gas.gamma() * eps * s), 0.0, 0.0});
  };

  StateField states(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    states[static_cast<std::size_t>(c)] =
        exact(mesh.cell_centroid[3 * static_cast<std::size_t>(c)], 0.0);
  }

  const double dx = 1.0 / static_cast<double>(nx);
  const double dt_est = 0.2 * dx / a0;
  const long long n_steps = static_cast<long long>(std::llround(t_final / dt_est));
  const double dt = t_final / static_cast<double>(n_steps);

  BoundarySet bcs;
  EquationSystem eq(
      std::make_unique<InviscidTerm>(make_recon(recon_name), make_flux(flux_name)),
      nullptr, nullptr, std::move(bcs), std::make_unique<UniformTimeTerm>(0.2, dt));
  Solver solver(mesh, gas, std::move(eq), std::make_unique<SspRk2Integrator>());
  const StepReport rep = solver.run(states, {.max_steps = n_steps, .residual_tol = 0.0});
  if (rep.aborted) throw SolverError(ErrCode::StepAbort, rep.abort_detail);

  double err2 = 0.0, vtot = 0.0;
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const double diff = states[static_cast<std::size_t>(c)].rho -
                        exact(mesh.cell_centroid[3 * static_cast<std::size_t>(c)], t_final).rho;
    const double v = mesh.cell_volume[static_cast<std::size_t>(c)];
    err2 += v * diff * diff;
    vtot += v;
  }
  return std::sqrt(err2 / vtot);
}

}  // namespace

int main(int argc, char** argv) {
  std::string flux_name = "roe";
  std::string recon_name = "muscl2";
  std::string out_path;
  bool quick = false;

  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--quick") quick = true;
    else if (arg == "--flux" && i + 1 < argc) flux_name = argv[++i];
    else if (arg == "--recon" && i + 1 < argc) recon_name = argv[++i];
    else if (arg == "--out" && i + 1 < argc) out_path = argv[++i];
    else {
      std::cerr << "unknown/incomplete option: " << arg << "\n";
      return 2;
    }
  }

  const IdealGas gas(1.4, 287.05, 0.72);
  const std::vector<int> grids = quick ? std::vector<int>{32, 64}
                                       : std::vector<int>{32, 64, 128};
  std::vector<double> errs;
  for (int n : grids) {
    errs.push_back(run_v5_grid(n, gas, flux_name, recon_name));
  }
  double p_obs = 1e300;
  for (std::size_t i = 0; i + 1 < errs.size(); ++i) {
    p_obs = std::fmin(p_obs, std::log2(errs[i] / errs[i + 1]));
  }

  std::ostringstream js;
  js << std::setprecision(17)
     << "{\"stage\":\"Euler\",\"flux\":\"" << flux_name << "\""
     << ",\"recon\":\"" << recon_name << "\",\"grids\":[";
  for (std::size_t i = 0; i < grids.size(); ++i) js << (i ? "," : "") << grids[i];
  js << "],\"E\":[";
  for (std::size_t i = 0; i < errs.size(); ++i) js << (i ? "," : "") << errs[i];
  js << "],\"p_obs\":" << p_obs << "}";

  if (!out_path.empty()) {
    std::ofstream os(out_path);
    os << js.str() << "\n";
  }
  std::cout << js.str() << "\n";
  return 0;
}
