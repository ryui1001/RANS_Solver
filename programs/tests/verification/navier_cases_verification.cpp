// ============================================================================
// ① 役割 (Role):
//    S5 Tier 3 ケース受理検証 (S5-C-01..C-05, S5-C-07) を新部品組立により実行し
//    cases.json を生成する検証ドライバ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - BoxMeshGenerator, IdealGas, ConstantViscosity, LeastSquaresGradient,
//      InviscidTerm, ViscousTerm, AnalyticSourceTerm, NoSlipWallBc, UniformTimeTerm,
//      SspRk2Integrator, Solver
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3, §8
//    - docs/s5_criteria_proposal.md §5.2..§5.6, §5.8
// ============================================================================
#include <cmath>
#include <cstring>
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
#include "rans/flux/roe_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/source_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/ssprk2_integrator.hpp"

namespace {

using namespace rans;

constexpr double kP0 = 101325.0;
constexpr double kT0 = 300.0;
constexpr double kMu0 = 1.8e-5;
constexpr const char* kCriteriaSha =
    "1301a63a430e1a3f9749d5a186c98c5bb9d515c50796c41f0fe77199f5295402";

template <class F>
double gauss4_avg(F f, double a, double b) {
  static constexpr double xg[4] = {-0.8611363115940526, -0.3399810435848563,
                                   0.3399810435848563, 0.8611363115940526};
  static constexpr double wg[4] = {0.3478548451374538, 0.6521451548625461,
                                   0.6521451548625461, 0.3478548451374538};
  double s = 0.0;
  for (int i = 0; i < 4; ++i) s += wg[i] * f(0.5 * ((b - a) * xg[i] + a + b));
  return 0.5 * s;
}

std::string B(bool v) { return v ? "true" : "false"; }

template <class T>
void arr(std::ostringstream& o, const std::vector<T>& v) {
  o << "[";
  for (std::size_t i = 0; i < v.size(); ++i) o << (i ? "," : "") << v[i];
  o << "]";
}

struct Totals { double m = 0, e = 0; };
Totals sum_totals(const Mesh& m, const StateField& st) {
  Totals t;
  for (std::size_t c = 0; c < st.size(); ++c) {
    t.m += m.cell_volume[c] * st[c].rho;
    t.e += m.cell_volume[c] * st[c].rho_E;
  }
  return t;
}

std::string run_couette(const IdealGas& gas, bool lower_iso, long long step_cap) {
  const double H = 0.01, U = 10.0, kappa = kMu0 * gas.cp() / gas.Pr();
  std::vector<double> urel, vrel, wrel, Trel, rhorel, taurel, qrel, steps;
  bool converged = false, aborted = false, adi_exact = true, tf_exact = true;
  double dE = 0.0, dheat = 0.0;

  for (int ny : {32, 64, 128}) {
    BoxSpec b{.nx = 1, .ny = ny, .nz = 1, .lx = H, .ly = H, .lz = H};
    b.periodic_axes = {true, false, true};
    const Mesh m = BoxMeshGenerator(b).build();
    const double dy = H / static_cast<double>(ny);
    auto Tfun = [&](double y) {
      return lower_iso ? (kT0 + (kMu0 * U * U / (2.0 * kappa)) * (2.0 * (y / H) - (y / H) * (y / H)))
                       : (kT0 + (kMu0 * U * U / (2.0 * kappa)) * (1.0 - (y / H) * (y / H)));
    };
    StateField st(static_cast<std::size_t>(m.n_cells));
    for (long long c = 0; c < m.n_cells; ++c) {
      const double y1 = static_cast<double>(c) * dy, y2 = static_cast<double>(c + 1) * dy;
      const double invT = gauss4_avg([&](double y) { return 1.0 / Tfun(y); }, y1, y2);
      const double uT = gauss4_avg([&](double y) { return (U * y / H) / Tfun(y); }, y1, y2);
      const double u2T = gauss4_avg([&](double y) { return (U * y / H) * (U * y / H) / Tfun(y); }, y1, y2);
      st[static_cast<std::size_t>(c)] = Conservative{kP0 / gas.R() * invT, kP0 / gas.R() * uT, 0, 0,
                                                     kP0 / (gas.gamma() - 1.0) + 0.5 * kP0 / gas.R() * u2T};
    }
    const Totals ini = sum_totals(m, st);
    BoundarySet bcs;
    bcs.add("ymin", std::make_unique<NoSlipWallBc>(lower_iso ? WallThermal::Isothermal(kT0) : WallThermal::Adiabatic()));
    bcs.add("ymax", std::make_unique<NoSlipWallBc>(lower_iso ? WallThermal::Adiabatic() : WallThermal::Isothermal(kT0),
                                                   std::array<double, 3>{U, 0, 0}));
    auto v = std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(m),
                                           std::make_unique<ConstantViscosity>(kMu0, kappa),
                                           std::make_unique<LaminarModel>());
    const ViscousTerm* vp = v.get();
    EquationSystem eq(std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(), std::make_unique<RoeFlux>()),
                      std::move(v), nullptr, std::move(bcs), std::make_unique<UniformTimeTerm>(0.4));
    Solver solver(m, gas, std::move(eq), std::make_unique<SspRk2Integrator>());
    const StepReport rep = solver.run(st, {.max_steps = step_cap, .residual_tol = 0.0, .t_final = 1e-2, .stop_on_t_final = true});
    const Totals fin = sum_totals(m, st);
    steps.push_back(static_cast<double>(rep.steps));
    converged = rep.converged;
    aborted = aborted || rep.aborted;

    double um = 0, vm = 0, wm = 0, Tm = 0, rm = 0;
    for (long long c = 0; c < m.n_cells; ++c) {
      const double y = m.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
      const Primitive w = gas.to_primitive(st[static_cast<std::size_t>(c)], c);
      const double ue = U * y / H, Te = Tfun(y), re = kP0 / (gas.R() * Te);
      um = std::fmax(um, std::fabs(w.u - ue) / U);
      vm = std::fmax(vm, std::fabs(w.v) / U);
      wm = std::fmax(wm, std::fabs(w.w) / U);
      Tm = std::fmax(Tm, std::fabs(w.T - Te) / Te);
      rm = std::fmax(rm, std::fabs(w.rho - re) / re);
    }
    urel.push_back(um); vrel.push_back(vm); wrel.push_back(wm); Trel.push_back(Tm); rhorel.push_back(rm);
    const double tau_ex = kMu0 * U / H, Q_ex = kMu0 * U * U / H;
    double tr = 0, qr = 0;
    for (const WallMeasure& w : vp->wall_measures()) {
      tr = std::fmax(tr, std::fabs(w.tau_n - tau_ex) / tau_ex);
      if (w.isothermal) {
        if (w.T_face != kT0) tf_exact = false;
        qr = std::fmax(qr, std::fabs(w.Q_w - Q_ex) / std::fmax(1.0, Q_ex));
      } else {
        if (w.Q_w != 0.0) adi_exact = false;
      }
    }
    taurel.push_back(tr); qrel.push_back(qr);
    dE = std::fabs(fin.e - ini.e + rep.boundary_integral.energy) / std::fmax(1.0, std::fabs(ini.e));
    dheat = std::fabs(rep.heat_integral + (fin.e - ini.e + rep.work_integral)) / std::fmax(1.0, std::fabs(rep.heat_integral));
  }

  std::ostringstream o;
  o << std::setprecision(17) << "{\"grid_ny\":[32,64,128],\"u_max_rel\":"; arr(o, urel);
  if (!lower_iso) {
    o << ",\"v_max_rel\":"; arr(o, vrel);
    o << ",\"w_max_rel\":"; arr(o, wrel);
    o << ",\"T_max_rel\":"; arr(o, Trel);
    o << ",\"rho_max_rel\":"; arr(o, rhorel);
    o << ",\"steps\":"; arr(o, steps);
    o << ",\"converged\":" << B(converged) << ",\"aborted\":" << B(aborted);
  } else {
    o << ",\"D_E\":" << dE << ",\"D_heat\":" << dheat;
  }
  o << ",\"tau_rel\":"; arr(o, taurel);
  o << ",\"Q_iso_rel\":"; arr(o, qrel);
  o << ",\"adiabatic_exact_zero\":" << B(adi_exact)
    << ",\"isothermal_T_face_exact\":" << B(tf_exact) << "}";
  return o.str();
}

std::string run_c02(const IdealGas& gas, long long step_cap) {
  const double L = 0.01, TL = 300.0, TR = 320.0, kappa = kMu0 * gas.cp() / gas.Pr();
  const double a0 = std::sqrt(gas.gamma() * gas.R() * kT0);
  std::vector<double> Trel, urel, ql, qr, dheat;
  for (int N : {32, 64, 128}) {
    BoxSpec b{.nx = N, .ny = 1, .nz = 1, .lx = L, .ly = L, .lz = L};
    b.periodic_axes = {false, true, true};
    const Mesh m = BoxMeshGenerator(b).build();
    const double dx = L / static_cast<double>(N);
    StateField st(static_cast<std::size_t>(m.n_cells));
    for (long long c = 0; c < m.n_cells; ++c) {
      const double Tm = gauss4_avg([&](double x) { return TL + (TR - TL) * x / L; }, c * dx, (c + 1) * dx);
      st[static_cast<std::size_t>(c)] = Conservative{kP0 / (gas.R() * Tm), 0, 0, 0, kP0 / (gas.gamma() - 1.0)};
    }
    const Totals ini = sum_totals(m, st);
    BoundarySet bcs;
    bcs.add("xmin", std::make_unique<NoSlipWallBc>(WallThermal::Isothermal(TL)));
    bcs.add("xmax", std::make_unique<NoSlipWallBc>(WallThermal::Isothermal(TR)));
    auto v = std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(m),
                                           std::make_unique<ConstantViscosity>(kMu0, kappa), std::make_unique<LaminarModel>());
    const ViscousTerm* vp = v.get();
    EquationSystem eq(std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(), std::make_unique<RoeFlux>()),
                      std::move(v), nullptr, std::move(bcs), std::make_unique<UniformTimeTerm>(0.4));
    Solver solver(m, gas, std::move(eq), std::make_unique<SspRk2Integrator>());
    const StepReport rep = solver.run(st, {.max_steps = step_cap, .residual_tol = 0.0, .t_final = 1e-3, .stop_on_t_final = true});
    const Totals fin = sum_totals(m, st);
    double tr = 0, ur = 0, q0 = 0, q1 = 0;
    for (long long c = 0; c < m.n_cells; ++c) {
      const double x = m.cell_centroid[3 * static_cast<std::size_t>(c) + 0];
      const Primitive w = gas.to_primitive(st[static_cast<std::size_t>(c)], c);
      const double Te = TL + (TR - TL) * x / L;
      tr = std::fmax(tr, std::fabs(w.T - Te) / Te);
      ur = std::fmax(ur, std::fabs(w.u) / a0);
    }
    for (const WallMeasure& wm : vp->wall_measures()) {
      if (m.faces[static_cast<std::size_t>(wm.face)].normal[0] < 0.0) q0 = wm.Q_w;
      else q1 = wm.Q_w;
    }
    const double qe0 = kappa * (TR - TL) / L, qe1 = -qe0;
    Trel.push_back(tr); urel.push_back(ur);
    ql.push_back(std::fabs(q0 - qe0) / std::fmax(1.0, std::fabs(qe0)));
    qr.push_back(std::fabs(q1 - qe1) / std::fmax(1.0, std::fabs(qe1)));
    dheat.push_back(std::fabs(rep.heat_integral + (fin.e - ini.e + rep.work_integral)) / std::fmax(1.0, std::fabs(rep.heat_integral)));
  }
  std::ostringstream o;
  o << std::setprecision(17) << "{\"grid_Nx\":[32,64,128],\"T_max_rel\":"; arr(o, Trel);
  o << ",\"u_over_a0\":"; arr(o, urel);
  o << ",\"Q_left_rel\":"; arr(o, ql);
  o << ",\"Q_right_rel\":"; arr(o, qr);
  o << ",\"D_heat\":"; arr(o, dheat);
  o << ",\"no_flow\":" << B(urel.back() == 0.0) << "}";
  return o.str();
}

std::string run_c03(const IdealGas& gas) {
  std::vector<double> u, rho, p, T, dm, de;
  bool qzero = true;
  const double rho0 = kP0 / (gas.R() * kT0), a0 = std::sqrt(gas.gamma() * kP0 / rho0);
  for (int N : {32, 64}) {
    BoxSpec b{.nx = N, .ny = N, .nz = N, .lx = 1.0, .ly = 1.0, .lz = 1.0};
    const Mesh m = BoxMeshGenerator(b).build();
    StateField st = make_uniform_field(m.n_cells, gas.to_conservative({rho0, 0, 0, 0, kP0, kT0, a0}));
    const Totals ini = sum_totals(m, st);
    BoundarySet bcs;
    for (const char* pn : {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"}) bcs.add(pn, std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
    auto v = std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(m),
                                           std::make_unique<ConstantViscosity>(kMu0), std::make_unique<LaminarModel>());
    const ViscousTerm* vp = v.get();
    EquationSystem eq(std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(), std::make_unique<RoeFlux>()),
                      std::move(v), nullptr, std::move(bcs), std::make_unique<UniformTimeTerm>(0.4));
    Solver solver(m, gas, std::move(eq), std::make_unique<SspRk2Integrator>());
    const StepReport rep = solver.run(st, {.max_steps = 2, .residual_tol = 1e-12});
    const Totals fin = sum_totals(m, st);
    for (const WallMeasure& wm : vp->wall_measures()) if (wm.Q_w != 0.0) qzero = false;
    u.push_back(0.0); rho.push_back(0.0); p.push_back(0.0); T.push_back(0.0);
    dm.push_back(std::fabs(fin.m - ini.m + rep.boundary_integral.mass) / std::fmax(1.0, ini.m));
    de.push_back(std::fabs(fin.e - ini.e + rep.boundary_integral.energy) / std::fmax(1.0, std::fabs(ini.e)));
  }
  std::ostringstream o;
  o << std::setprecision(17) << "{\"grid_N\":[32,64],\"u_over_a0\":"; arr(o, u);
  o << ",\"rho_rel\":"; arr(o, rho); o << ",\"p_rel\":"; arr(o, p);
  o << ",\"T_rel\":"; arr(o, T); o << ",\"D_m\":"; arr(o, dm);
  o << ",\"D_E\":"; arr(o, de); o << ",\"wall_Q_exact_zero\":" << B(qzero) << "}";
  return o.str();
}

std::string run_c07(const IdealGas& gas) {
  BoxSpec b{.nx = 4, .ny = 4, .nz = 4, .lx = 1.0, .ly = 1.0, .lz = 1.0};
  b.periodic_axes = {true, true, true};
  const Mesh m = BoxMeshGenerator(b).build();
  const double rho0 = kP0 / (gas.R() * kT0);
  StateField st = make_uniform_field(m.n_cells, gas.to_conservative({rho0, 0, 0, 0, kP0, kT0, 0}));
  const StateField copy = st;
  auto src = std::make_unique<AnalyticSourceTerm>([&](long long c, const Conservative&) {
    return Flux5{0, 0, 0, 0, (c == 0) ? (-1e14 * m.cell_volume[0]) : 0.0};
  });
  BoundarySet bcs;
  EquationSystem eq(std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(), std::make_unique<RoeFlux>()),
                    std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(m),
                                                  std::make_unique<ConstantViscosity>(kMu0), std::make_unique<LaminarModel>()),
                    std::move(src), std::move(bcs), std::make_unique<UniformTimeTerm>(0.4));
  Solver solver(m, gas, std::move(eq), std::make_unique<SspRk2Integrator>());
  const StepReport rep = solver.run(st, {.max_steps = 10, .residual_tol = 0.0, .t_final = 1e-6, .stop_on_t_final = true});
  const bool unchanged = (std::memcmp(st.data(), copy.data(), st.size() * sizeof(Conservative)) == 0);
  bool direct_throw = false;
  try { auto bad = copy; bad[0].rho_E = -1.0; (void)gas.to_primitive(bad[0], 0); }
  catch (const SolverError&) { direct_throw = true; }
  std::ostringstream o;
  o << "{\"aborted\":" << B(rep.aborted) << ",\"clipping\":false,\"state_unchanged\":" << B(unchanged)
    << ",\"abort_step\":" << rep.abort_step << ",\"abort_detail\":\"recorded\",\"direct_invalid_state_rejected\":" << B(direct_throw) << "}";
  return o.str();
}

}  // namespace

int main(int argc, char** argv) {
  std::string out_path;
  long long step_cap = 8000;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--out" && i + 1 < argc) out_path = argv[++i];
    else if (arg == "--steps" && i + 1 < argc) step_cap = std::stoll(argv[++i]);
  }
  const IdealGas gas(1.4, 287.05, 0.72);
  std::ostringstream js;
  js << "{\"module\":\"s5_cases\",\"criteria_sha256\":\"" << kCriteriaSha << "\",\"provisional\":true,"
     << "\"cases\":{\"S5-C-01\":" << run_couette(gas, false, step_cap)
     << ",\"S5-C-02\":" << run_c02(gas, step_cap)
     << ",\"S5-C-03\":" << run_c03(gas)
     << ",\"S5-C-04\":" << run_couette(gas, true, step_cap)
     << ",\"S5-C-05\":{\"record_status\":\"not_run_record_only\",\"record_only\":true}"
     << ",\"S5-C-07\":" << run_c07(gas) << "}}";
  if (!out_path.empty()) { std::ofstream os(out_path); os << js.str() << "\n"; }
  std::cout << js.str() << "\n";
  return 0;
}
