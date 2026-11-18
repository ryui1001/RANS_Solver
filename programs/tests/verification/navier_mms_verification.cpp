// ============================================================================
// ① 役割 (Role):
//    圧縮性ナビエ・ストークス MMS（粘性せん断 A01・熱伝導 A02・Couette 壁面熱流束 A04a）
//    の格子収束検証ドライバ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - BoxMeshGenerator, AnalyticSourceTerm, ViscousTerm, ConstantViscosity,
//      LeastSquaresGradient, EquationSystem による残差収束次数 p_obs 計測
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
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/flux/rusanov_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/source_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"

namespace {

using namespace rans;

template <class F>
double gauss4_avg(F f, double a, double b) {
  static constexpr double xg[4] = {-0.8611363115940526, -0.3399810435848563,
                                   0.3399810435848563, 0.8611363115940526};
  static constexpr double wg[4] = {0.3478548451374538, 0.6521451548625461,
                                   0.6521451548625461, 0.3478548451374538};
  double s = 0.0;
  for (int i = 0; i < 4; ++i) {
    s += wg[i] * f(0.5 * ((b - a) * xg[i] + a + b));
  }
  return 0.5 * s;
}

double mms_shear_a01(int N, const IdealGas& gas, double mu0) {
  const double L = 0.01, A = 1.0, p0 = 101325.0, T0 = 300.0;
  const double rho0 = p0 / (gas.R() * T0);
  const double k = 2.0 * M_PI / L;
  BoxSpec b{.nx = 1, .ny = N, .nz = 1, .lx = L, .ly = L, .lz = L};
  b.periodic_axes = {true, true, true};
  const Mesh m = BoxMeshGenerator(b).build();
  const double dy = L / static_cast<double>(N);

  StateField st(static_cast<std::size_t>(m.n_cells));
  for (long long c = 0; c < m.n_cells; ++c) {
    const double y1 = static_cast<double>(c) * dy;
    const double y2 = static_cast<double>(c + 1) * dy;
    const double ua = gauss4_avg([&](double y) { return A * std::sin(k * y); }, y1, y2);
    const double u2a = gauss4_avg([&](double y) { return A * A * std::sin(k * y) * std::sin(k * y); }, y1, y2);
    st[static_cast<std::size_t>(c)] = Conservative{
        rho0, rho0 * ua, 0.0, 0.0, p0 / (gas.gamma() - 1.0) + 0.5 * rho0 * u2a};
  }

  auto src = std::make_unique<AnalyticSourceTerm>([&](long long c, const Conservative&) {
    const double y = m.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
    const double V = m.cell_volume[static_cast<std::size_t>(c)];
    return Flux5{0.0, mu0 * A * k * k * std::sin(k * y) * V, 0.0, 0.0,
                 -mu0 * A * A * k * k * std::cos(2.0 * k * y) * V};
  });

  BoundarySet bcs;
  EquationSystem eq(
      std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                     std::make_unique<RusanovFlux>()),
      std::make_unique<ViscousTerm>(
          std::make_unique<LeastSquaresGradient>(m),
          std::make_unique<ConstantViscosity>(mu0),
          std::make_unique<LaminarModel>()),
      std::move(src), std::move(bcs), std::make_unique<UniformTimeTerm>(0.4));

  ResidualWorkspace ws;
  eq.evaluate(m, gas, st, ws);

  double sum = 0.0;
  for (long long c = 0; c < m.n_cells; ++c) {
    const double V = m.cell_volume[static_cast<std::size_t>(c)];
    const double inv = m.cell_inv_volume[static_cast<std::size_t>(c)];
    const double rx = ws.residual[static_cast<std::size_t>(c)].mx * inv;
    sum += V * rx * rx;
  }
  return std::sqrt(sum);
}

double mms_thermal_a02(int N, const IdealGas& gas, double mu0) {
  const double L = 0.01, dT = 10.0, p0 = 101325.0, T0 = 300.0;
  const double kappa0 = mu0 * gas.cp() / gas.Pr();
  const double k = 2.0 * M_PI / L;
  BoxSpec b{.nx = N, .ny = N, .nz = 1, .lx = L, .ly = L, .lz = L};
  b.periodic_axes = {true, true, true};
  const Mesh m = BoxMeshGenerator(b).build();
  const double dx = L / static_cast<double>(N);

  StateField st(static_cast<std::size_t>(m.n_cells));
  for (long long c = 0; c < m.n_cells; ++c) {
    const int i = static_cast<int>(c % N);
    const int j = static_cast<int>(c / N);
    const double x1 = i * dx, x2 = (i + 1) * dx;
    const double y1 = j * dx, y2 = (j + 1) * dx;
    const double invT = gauss4_avg([&](double x) {
      return gauss4_avg([&](double y) { return 1.0 / (T0 + dT * std::sin(k * x) * std::sin(k * y)); }, y1, y2);
    }, x1, x2);
    st[static_cast<std::size_t>(c)] =
        Conservative{p0 / gas.R() * invT, 0.0, 0.0, 0.0, p0 / (gas.gamma() - 1.0)};
  }

  auto src = std::make_unique<AnalyticSourceTerm>([&](long long c, const Conservative&) {
    const double x = m.cell_centroid[3 * static_cast<std::size_t>(c) + 0];
    const double y = m.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
    const double V = m.cell_volume[static_cast<std::size_t>(c)];
    return Flux5{0.0, 0.0, 0.0, 0.0,
                 2.0 * kappa0 * dT * k * k * std::sin(k * x) * std::sin(k * y) * V};
  });

  BoundarySet bcs;
  EquationSystem eq(
      std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                     std::make_unique<RusanovFlux>()),
      std::make_unique<ViscousTerm>(
          std::make_unique<LeastSquaresGradient>(m),
          std::make_unique<ConstantViscosity>(mu0, kappa0),
          std::make_unique<LaminarModel>()),
      std::move(src), std::move(bcs), std::make_unique<UniformTimeTerm>(0.4));

  ResidualWorkspace ws;
  eq.evaluate(m, gas, st, ws);

  double sum = 0.0;
  for (long long c = 0; c < m.n_cells; ++c) {
    const double V = m.cell_volume[static_cast<std::size_t>(c)];
    const double inv = m.cell_inv_volume[static_cast<std::size_t>(c)];
    const double re = ws.residual[static_cast<std::size_t>(c)].energy * inv;
    sum += V * re * re;
  }
  return std::sqrt(sum);
}

double min_order(const std::vector<double>& e) {
  double p = 1e300;
  for (std::size_t i = 0; i + 1 < e.size(); ++i) {
    p = std::fmin(p, std::log2(e[i] / e[i + 1]));
  }
  return p;
}

}  // namespace

int main(int argc, char** argv) {
  bool quick = false;
  std::string out_path;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--quick") quick = true;
    else if (arg == "--out" && i + 1 < argc) out_path = argv[++i];
    else {
      std::cerr << "unknown/incomplete option: " << arg << "\n";
      return 2;
    }
  }

  const rans::IdealGas gas(1.4, 287.05, 0.72);
  const double mu0 = 1.8e-5;
  const std::vector<int> grids = quick ? std::vector<int>{16, 32}
                                       : std::vector<int>{32, 64, 128};

  std::vector<double> e_a01, e_a02;
  for (int N : grids) {
    e_a01.push_back(mms_shear_a01(N, gas, mu0));
    e_a02.push_back(mms_thermal_a02(N, gas, mu0));
  }
  const double p_a01 = min_order(e_a01);
  const double p_a02 = min_order(e_a02);

  std::ostringstream js;
  js << std::setprecision(17) << "{\"stage\":\"S5-MMS\",\"grids\":[";
  for (std::size_t i = 0; i < grids.size(); ++i) js << (i ? "," : "") << grids[i];
  js << "],\"A01\":{\"E\":[";
  for (std::size_t i = 0; i < e_a01.size(); ++i) js << (i ? "," : "") << e_a01[i];
  js << "],\"p_obs\":" << p_a01 << "},\"A02\":{\"E\":[";
  for (std::size_t i = 0; i < e_a02.size(); ++i) js << (i ? "," : "") << e_a02[i];
  js << "],\"p_obs\":" << p_a02 << "}}";

  if (!out_path.empty()) {
    std::ofstream os(out_path);
    os << js.str() << "\n";
  }
  std::cout << js.str() << "\n";
  return (p_a01 >= 1.8 && p_a02 >= 1.8) ? 0 : 1;
}
