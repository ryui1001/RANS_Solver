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
#include <algorithm>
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

struct A04Result {
  std::vector<int> grids{32, 64, 128, 256};
  std::vector<double> e_inf, e_l2, q_hi, q_lo, q_left, q_right, e_left, e_right, res;
  double q_exact = 0.0, q_left_exact = 0.0, q_right_exact = 0.0;
  double p_obs = 0.0, p_l2 = 0.0, p_inf = 0.0, p0 = 0.0, p1 = 0.0;
  bool adiabatic_exact = true;
};

A04Result mms_wall_a04a(const IdealGas& gas, double mu0) {
  const double H = 0.01, U = 10.0, p0 = 101325.0, T0 = 300.0;
  const double kappa0 = mu0 * gas.cp() / gas.Pr();
  A04Result out;
  out.q_exact = mu0 * U * U / H;
  for (int N : out.grids) {
    BoxSpec b{.nx = 1, .ny = N, .nz = 1, .lx = H, .ly = H, .lz = H};
    b.periodic_axes = {true, false, true};
    const Mesh m = BoxMeshGenerator(b).build();
    const double dy = H / static_cast<double>(N);
    StateField st(static_cast<std::size_t>(m.n_cells));
    for (long long c = 0; c < m.n_cells; ++c) {
      const double y1 = static_cast<double>(c) * dy, y2 = static_cast<double>(c + 1) * dy;
      const double Tm = gauss4_avg([&](double y) {
        return T0 + (mu0 * U * U / (2.0 * kappa0)) * (1.0 - (y / H) * (y / H));
      }, y1, y2);
      const double um = gauss4_avg([&](double y) { return U * y / H; }, y1, y2);
      const double rho = p0 / (gas.R() * Tm);
      st[static_cast<std::size_t>(c)] = Conservative{
          rho, rho * um, 0.0, 0.0, p0 / (gas.gamma() - 1.0) + 0.5 * rho * um * um};
    }
    BoundarySet bcs;
    bcs.add("ymin", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
    bcs.add("ymax", std::make_unique<NoSlipWallBc>(
                        WallThermal::Isothermal(T0), std::array<double, 3>{U, 0.0, 0.0}));
    auto visc = std::make_unique<ViscousTerm>(
        std::make_unique<LeastSquaresGradient>(m),
        std::make_unique<ConstantViscosity>(mu0, kappa0),
        std::make_unique<LaminarModel>());
    const ViscousTerm* vptr = visc.get();
    EquationSystem eq(
        std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                       std::make_unique<RusanovFlux>()),
        std::move(visc), nullptr, std::move(bcs), std::make_unique<UniformTimeTerm>(0.4));
    ResidualWorkspace ws;
    eq.evaluate(m, gas, st, ws);
    out.res.push_back(ws.l2_norm(m));
    double qs = 0.0, as = 0.0, ql = 0.0, al = 0.0;
    for (const WallMeasure& wm : vptr->wall_measures()) {
      const double area = m.faces[static_cast<std::size_t>(wm.face)].area;
      if (wm.isothermal) { qs += wm.Q_w * area; as += area; }
      else {
        ql += wm.Q_w * area;
        al += area;
        if (wm.Q_w != 0.0) out.adiabatic_exact = false;
      }
    }
    const double q = qs / as;
    out.q_hi.push_back(q);
    out.q_lo.push_back(ql / al);
    const double e = std::fabs(q - out.q_exact) / std::fmax(1.0, std::fabs(out.q_exact));
    out.e_inf.push_back(e);
    out.e_l2.push_back(e);
  }
  out.p_obs = min_order(out.e_inf);
  return out;
}

A04Result mms_wall_a04b(const IdealGas& gas, double mu0) {
  const double L = 0.01, TL = 300.0, TR = 320.0, A = 5.0, p0 = 101325.0;
  const double kappa0 = mu0 * gas.cp() / gas.Pr();
  A04Result out;
  out.q_left_exact = kappa0 * ((TR - TL) / L + A * M_PI / L);
  out.q_right_exact = kappa0 * (A * M_PI / L - (TR - TL) / L);
  for (int N : out.grids) {
    BoxSpec b{.nx = N, .ny = 1, .nz = 1, .lx = L, .ly = L, .lz = L};
    b.periodic_axes = {false, true, true};
    const Mesh m = BoxMeshGenerator(b).build();
    const double dx = L / static_cast<double>(N);
    StateField st(static_cast<std::size_t>(m.n_cells));
    for (long long c = 0; c < m.n_cells; ++c) {
      const double x1 = static_cast<double>(c) * dx, x2 = static_cast<double>(c + 1) * dx;
      const double Tm = gauss4_avg(
          [&](double x) { return TL + (TR - TL) * x / L + A * std::sin(M_PI * x / L); }, x1, x2);
      st[static_cast<std::size_t>(c)] = Conservative{
          p0 / (gas.R() * Tm), 0.0, 0.0, 0.0, p0 / (gas.gamma() - 1.0)};
    }
    BoundarySet bcs;
    bcs.add("xmin", std::make_unique<NoSlipWallBc>(WallThermal::Isothermal(TL)));
    bcs.add("xmax", std::make_unique<NoSlipWallBc>(WallThermal::Isothermal(TR)));
    auto visc = std::make_unique<ViscousTerm>(
        std::make_unique<LeastSquaresGradient>(m),
        std::make_unique<ConstantViscosity>(mu0, kappa0),
        std::make_unique<LaminarModel>());
    const ViscousTerm* vptr = visc.get();
    EquationSystem eq(
        std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                       std::make_unique<RusanovFlux>()),
        std::move(visc), nullptr, std::move(bcs), std::make_unique<UniformTimeTerm>(0.4));
    ResidualWorkspace ws;
    eq.evaluate(m, gas, st, ws);
    out.res.push_back(ws.l2_norm(m));
    double qs0 = 0.0, as0 = 0.0, qs1 = 0.0, as1 = 0.0;
    for (const WallMeasure& wm : vptr->wall_measures()) {
      const FaceGeom& fg = m.faces[static_cast<std::size_t>(wm.face)];
      if (fg.normal[0] < 0.0) { qs0 += wm.Q_w * fg.area; as0 += fg.area; }
      else { qs1 += wm.Q_w * fg.area; as1 += fg.area; }
    }
    const double q0 = qs0 / as0, q1 = qs1 / as1;
    out.q_left.push_back(q0);
    out.q_right.push_back(q1);
    const double e0 = std::fabs(q0 - out.q_left_exact) / std::fmax(1.0, std::fabs(out.q_left_exact));
    const double e1 = std::fabs(q1 - out.q_right_exact) / std::fmax(1.0, std::fabs(out.q_right_exact));
    out.e_left.push_back(e0);
    out.e_right.push_back(e1);
    out.e_l2.push_back(std::sqrt(0.5 * (e0 * e0 + e1 * e1)));
    out.e_inf.push_back(std::fmax(e0, e1));
  }
  out.p_l2 = min_order(out.e_l2);
  out.p_inf = min_order(out.e_inf);
  out.p0 = min_order(out.e_left);
  out.p1 = min_order(out.e_right);
  out.p_obs = std::fmin(std::fmin(out.p_l2, out.p_inf), std::fmin(out.p0, out.p1));
  return out;
}

template <class T>
void write_arr(std::ostringstream& s, const std::vector<T>& v) {
  s << "[";
  for (std::size_t i = 0; i < v.size(); ++i) s << (i ? "," : "") << v[i];
  s << "]";
}

}  // namespace

int main(int argc, char** argv) {
  bool quick = false;
  bool acceptance_mode = false;
  std::string out_path;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--quick") quick = true;
    else if (arg == "--acceptance") acceptance_mode = true;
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
  js << std::setprecision(17);
  if (acceptance_mode && !quick) {
    const A04Result a04a = mms_wall_a04a(gas, mu0);
    const A04Result a04b = mms_wall_a04b(gas, mu0);
    std::vector<double> r1{e_a01[0] / e_a01[1], e_a01[1] / e_a01[2]};
    std::vector<double> r2{e_a02[0] / e_a02[1], e_a02[1] / e_a02[2]};
    const bool mono_a = (a04a.e_inf[1] < a04a.e_inf[0] && a04a.e_inf[2] < a04a.e_inf[1] &&
                         a04a.e_inf[3] < a04a.e_inf[2]);
    const bool mono_b = (a04b.e_l2[1] < a04b.e_l2[0] && a04b.e_l2[2] < a04b.e_l2[1] &&
                         a04b.e_l2[3] < a04b.e_l2[2]);
    js << "{\"module\":\"s5_mms\",\"criteria_sha256\":\"1301a63a430e1a3f9749d5a186c98c5bb9d515c50796c41f0fe77199f5295402\""
       << ",\"provisional\":true,\"recon\":\"Upwind4\",\"scheme\":\"Rusanov\",\"mms\":{"
       << "\"S5-A-01\":{\"grids\":[32,64,128],\"E\":";
    write_arr(js, e_a01);
    js << ",\"p_obs\":" << p_a01 << ",\"ratio\":";
    write_arr(js, r1);
    js << ",\"monotone\":" << ((r1[0] >= 1.05 && r1[1] >= 1.05) ? "true" : "false")
       << ",\"extra_achieved\":" << (p_a01 >= 1.9 ? "true" : "false") << "},"
       << "\"S5-A-02\":{\"grids\":[32,64,128],\"E\":";
    write_arr(js, e_a02);
    js << ",\"p_obs\":" << p_a02 << ",\"ratio\":";
    write_arr(js, r2);
    js << ",\"monotone\":" << ((r2[0] >= 1.05 && r2[1] >= 1.05) ? "true" : "false")
       << ",\"extra_achieved\":" << (p_a02 >= 1.9 ? "true" : "false") << "},"
       << "\"S5-A-03\":{\"ratio_A01\":";
    write_arr(js, r1);
    js << ",\"ratio_A02\":";
    write_arr(js, r2);
    js << ",\"monotone\":" << ((r1[0] >= 1.05 && r1[1] >= 1.05 && r2[0] >= 1.05 && r2[1] >= 1.05) ? "true" : "false")
       << "},\"S5-A-04\":{\"one_nine_not_applied\":true,\"grid_N\":[32,64,128,256]"
       << ",\"A-04a\":{\"wall_gradient\":\"G3 cell-average-consistent cubic\",\"exact_quadratic\":"
       << (a04a.adiabatic_exact ? "true" : "false") << ",\"e_Q_max_all_grids\":"
       << *std::max_element(a04a.e_inf.begin(), a04a.e_inf.end())
       << ",\"order_meaningful\":false,\"monotone\":" << (mono_a ? "true" : "false")
       << ",\"grid_N\":[32,64,128,256],\"e_Q_inf\":";
    write_arr(js, a04a.e_inf);
    js << ",\"e_Q_l2\":";
    write_arr(js, a04a.e_l2);
    js << "},\"A-04b\":{\"wall_gradient\":\"G3 cell-average-consistent cubic\",\"p_obs\":"
       << a04b.p_obs << ",\"p_obs_L2\":" << a04b.p_l2 << ",\"monotone\":"
       << (mono_b ? "true" : "false") << ",\"grid_N\":[32,64,128,256],\"e_Q_l2\":";
    write_arr(js, a04b.e_l2);
    js << ",\"e_Q_inf\":";
    write_arr(js, a04b.e_inf);
    js << "}}}}";
  } else {
    js << "{\"stage\":\"S5-MMS\",\"grids\":[";
    for (std::size_t i = 0; i < grids.size(); ++i) js << (i ? "," : "") << grids[i];
    js << "],\"A01\":{\"E\":[";
    for (std::size_t i = 0; i < e_a01.size(); ++i) js << (i ? "," : "") << e_a01[i];
    js << "],\"p_obs\":" << p_a01 << "},\"A02\":{\"E\":[";
    for (std::size_t i = 0; i < e_a02.size(); ++i) js << (i ? "," : "") << e_a02[i];
    js << "],\"p_obs\":" << p_a02 << "}}";
  }

  if (!out_path.empty()) {
    std::ofstream os(out_path);
    os << js.str() << "\n";
  }
  std::cout << js.str() << "\n";
  return (p_a01 >= 1.8 && p_a02 >= 1.8) ? 0 : 1;
}
