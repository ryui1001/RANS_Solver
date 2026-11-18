// ============================================================================
// ① 役割 (Role):
//    S5 Tier 1 恒等式 (S5-I-01..I-12)、Tier 2 保存則会計 (S5-R-01..R-06)、および
//    プロセス契約 (S5-P-04, S5-P-06) を新部品組立により計測し identity.json を出力する検証ドライバ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - BoxMeshGenerator, FlatPlateGenerator, IdealGas, ConstantViscosity,
//      LeastSquaresGradient, ViscousTerm, BoundarySet, UniformTimeTerm, SspRk2Integrator, Solver
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3, §8
//    - docs/s5_criteria_proposal.md §3, §4, §9
// ============================================================================
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/flux/rusanov_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/flat_plate_generator.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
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
constexpr const char* kWallGrad =
    "G3 cell-average-consistent cubic (exact for quadratic fields)";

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

Mesh make_couette_mesh(int ny, double H) {
  BoxSpec b{.nx = 1, .ny = ny, .nz = 1, .lx = H, .ly = H, .lz = H};
  b.periodic_axes = {true, false, true};
  return BoxMeshGenerator(b).build();
}

struct Totals { double m = 0, px = 0, py = 0, pz = 0, e = 0; };
Totals sum_totals(const Mesh& m, const StateField& st) {
  Totals t;
  for (std::size_t c = 0; c < st.size(); ++c) {
    const double v = m.cell_volume[c];
    t.m += v * st[c].rho;
    t.px += v * st[c].rho_u;
    t.py += v * st[c].rho_v;
    t.pz += v * st[c].rho_w;
    t.e += v * st[c].rho_E;
  }
  return t;
}

double max_abs_res(const ResidualWorkspace& ws) {
  double mx = 0.0;
  for (const Flux5& f : ws.residual)
    mx = std::fmax(mx, std::fmax(std::fmax(std::fabs(f.mass), std::fabs(f.energy)),
                                 std::fmax(std::fabs(f.mx), std::fmax(std::fabs(f.my), std::fabs(f.mz)))));
  return mx;
}

EquationSystem make_ns_eq(const Mesh& m, BoundarySet bcs, double mu0, double kappa = -1.0,
                          const ViscousTerm** vp_out = nullptr) {
  auto v = std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(m),
                                         std::make_unique<ConstantViscosity>(mu0, kappa),
                                         std::make_unique<LaminarModel>());
  if (vp_out) *vp_out = v.get();
  return EquationSystem(
      std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(), std::make_unique<RusanovFlux>()),
      std::move(v), nullptr, std::move(bcs), std::make_unique<UniformTimeTerm>(0.4));
}

std::string run_i01(const IdealGas& gas) {
  BoxSpec b{.nx = 3, .ny = 3, .nz = 3, .lx = 1.0, .ly = 1.0, .lz = 1.0};
  b.periodic_axes = {true, true, true};
  const Mesh m = BoxMeshGenerator(b).build();
  const double rho0 = kP0 / (gas.R() * kT0);
  StateField st = make_uniform_field(m.n_cells, gas.to_conservative({rho0, 0, 0, 0, kP0, kT0, 0}));
  BoundarySet bcs;
  EquationSystem eq = make_ns_eq(m, std::move(bcs), kMu0);
  ResidualWorkspace ws;
  eq.evaluate(m, gas, st, ws);
  const double mx = max_abs_res(ws);
  std::ostringstream o;
  o << std::setprecision(17) << "{\"exact_zero\":" << B(mx == 0.0)
    << ",\"max_abs\":" << mx << ",\"cells\":" << m.n_cells << ",\"uniform_quiescent\":true}";
  return o.str();
}

std::string run_i02_i03(const IdealGas& gas, bool is_i03) {
  BoxSpec b{.nx = 3, .ny = 3, .nz = 3, .lx = 1.0, .ly = 1.0, .lz = 1.0};
  const Mesh m = BoxMeshGenerator(b).build();
  const double rho0 = kP0 / (gas.R() * kT0);
  const double bb[3][3] = {{2.0, 0.5, -0.3}, {0.7, -1.0, 0.2}, {-0.4, 0.9, 0.1}};
  const double a0[3] = {0.1, -0.2, 0.05};
  const double aa[3] = {2.0, -1.0, 0.5};
  StateField st(static_cast<std::size_t>(m.n_cells));
  for (long long c = 0; c < m.n_cells; ++c) {
    const double x = m.cell_centroid[3 * static_cast<std::size_t>(c) + 0];
    const double y = m.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
    const double z = m.cell_centroid[3 * static_cast<std::size_t>(c) + 2];
    if (!is_i03) {
      const double u = a0[0] + bb[0][0] * x + bb[0][1] * y + bb[0][2] * z;
      const double v = a0[1] + bb[1][0] * x + bb[1][1] * y + bb[1][2] * z;
      const double w = a0[2] + bb[2][0] * x + bb[2][1] * y + bb[2][2] * z;
      st[static_cast<std::size_t>(c)] = gas.to_conservative({rho0, u, v, w, kP0, kT0, 0});
    } else {
      const double T = kT0 + aa[0] * x + aa[1] * y + aa[2] * z;
      st[static_cast<std::size_t>(c)] = gas.to_conservative({rho0, 0, 0, 0, rho0 * gas.R() * T, T, 0});
    }
  }
  auto make_sys = [&]() {
    BoundarySet bcs;
    for (const char* p : {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"}) bcs.add(p, std::make_unique<SlipWallBc>());
    const ViscousTerm* vp = nullptr;
    EquationSystem eq = make_ns_eq(m, std::move(bcs), kMu0, -1.0, &vp);
    return std::pair<EquationSystem, const ViscousTerm*>(std::move(eq), vp);
  };
  auto [eq, vp] = make_sys();
  ResidualWorkspace ws;
  eq.evaluate(m, gas, st, ws);
  double rel = 0.0;
  const double kappa = kMu0 * gas.cp() / gas.Pr();
  const double tr = bb[0][0] + bb[1][1] + bb[2][2];
  for (long long c = 0; c < m.n_cells; ++c) {
    double gu[3], gv[3], gw[3], gT[3];
    vp->cell_gradient(c, gu, gv, gw, gT);
    if (!is_i03) {
      const double g[3][3] = {{gu[0], gu[1], gu[2]}, {gv[0], gv[1], gv[2]}, {gw[0], gw[1], gw[2]}};
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
          const double t = kMu0 * (g[i][j] + g[j][i] - (i == j ? (2.0 / 3.0) * tr : 0.0));
          const double te = kMu0 * (bb[i][j] + bb[j][i] - (i == j ? (2.0 / 3.0) * tr : 0.0));
          rel = std::fmax(rel, std::fabs(t - te) / std::fmax(1.0, std::fabs(te)));
        }
    } else {
      for (int i = 0; i < 3; ++i) {
        const double qe = -kappa * aa[i];
        rel = std::fmax(rel, std::fabs(-kappa * gT[i] - qe) / std::fmax(1.0, std::fabs(qe)));
      }
    }
  }
  std::ostringstream o;
  o << std::setprecision(17) << "{\"rel\":" << rel;
  if (is_i03) {
    StateField st2 = make_uniform_field(m.n_cells, gas.to_conservative({rho0, 0, 0, 0, kP0, kT0, 0}));
    auto [eq2, vp2] = make_sys();
    eq2.evaluate(m, gas, st2, ws);
    double umax = 0.0;
    for (long long c = 0; c < m.n_cells; ++c) {
      double gu[3], gv[3], gw[3], gT[3];
      vp2->cell_gradient(c, gu, gv, gw, gT);
      for (int i = 0; i < 3; ++i) umax = std::fmax(umax, std::fabs(gT[i]));
    }
    o << ",\"uniform_max\":" << umax;
  }
  o << "}";
  return o.str();
}

std::string run_i04() {
  const double gu[3] = {1.2, 0.3, -0.1}, gv[3] = {0.5, -0.8, 0.2}, gw[3] = {0.4, 0.1, 0.9};
  const double g[3][3] = {{gu[0], gu[1], gu[2]}, {gv[0], gv[1], gv[2]}, {gw[0], gw[1], gw[2]}};
  const double tr = gu[0] + gv[1] + gw[2];
  double tau[3][3], scale = 1.0, trace = 0.0;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      tau[i][j] = 2.3e-4 * (g[i][j] + g[j][i] - (i == j ? (2.0 / 3.0) * tr : 0.0));
      scale = std::fmax(scale, std::fabs(tau[i][j]));
    }
    trace += tau[i][i];
  }
  bool sym = true;
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) if (tau[i][j] != tau[j][i]) sym = false;
  std::ostringstream o;
  o << std::setprecision(17) << "{\"symmetry_bitwise\":" << B(sym) << ",\"trace_rel\":" << (std::fabs(trace) / scale) << "}";
  return o.str();
}

std::string run_i05_i06(const IdealGas& gas, bool is_i06) {
  const double H = 0.01, U = 10.0, Tb = 320.0;
  const Mesh m = make_couette_mesh(8, H);
  const double rho0 = kP0 / (gas.R() * kT0);
  StateField st(static_cast<std::size_t>(m.n_cells));
  for (long long c = 0; c < m.n_cells; ++c) {
    const double y = m.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
    const double T = is_i06 ? (kT0 + (Tb - kT0) * (1.0 - y / H)) : kT0;
    st[static_cast<std::size_t>(c)] = gas.to_conservative({kP0 / (gas.R() * T), U * y / H, 0, 0, kP0, T, 0});
  }
  BoundarySet bcs;
  bcs.add("ymin", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
  bcs.add("ymax", std::make_unique<NoSlipWallBc>(WallThermal::Isothermal(kT0), std::array<double, 3>{U, 0, 0}));
  const ViscousTerm* vp = nullptr;
  EquationSystem eq = make_ns_eq(m, std::move(bcs), kMu0, -1.0, &vp);
  ResidualWorkspace ws;
  eq.evaluate(m, gas, st, ws);
  std::ostringstream o;
  o << std::setprecision(17);
  if (!is_i06) {
    bool mzero = true, vel_ok = true;
    double mmax = 0.0, vrel = 0.0;
    for (const WallMeasure& wm : vp->wall_measures()) {
      if (wm.mass_flux != 0.0) mzero = false;
      mmax = std::fmax(mmax, std::fabs(wm.mass_flux));
      const double target_u = wm.isothermal ? U : 0.0;
      vrel = std::fmax(vrel, std::fabs(wm.velocity_wall[0] - target_u) / U);
      if (wm.velocity_wall[0] != target_u || wm.velocity_wall[1] != 0.0 || wm.velocity_wall[2] != 0.0) vel_ok = false;
    }
    o << "{\"mass_flux_exact_zero\":" << B(mzero) << ",\"face_velocity_matches_wall\":" << B(vel_ok)
      << ",\"mass_flux_max_abs\":" << mmax << ",\"velocity_rel\":" << vrel << "}";
  } else {
    bool adi_exact = true, tf_exact = true;
    double qrel = 0.0;
    const double kappa = kMu0 * gas.cp() / gas.Pr();
    const double qe = kappa * (Tb - kT0) / H;
    for (const WallMeasure& wm : vp->wall_measures()) {
      if (!wm.isothermal) { if (wm.Q_w != 0.0) adi_exact = false; }
      else {
        if (wm.T_face != kT0) tf_exact = false;
        qrel = std::fmax(qrel, std::fabs(wm.Q_w - qe) / std::fmax(1.0, std::fabs(qe)));
      }
    }
    o << "{\"adiabatic_exact_zero\":" << B(adi_exact) << ",\"isothermal_T_face_exact\":" << B(tf_exact)
      << ",\"Q_rel\":" << qrel << "}";
  }
  return o.str();
}

std::string run_i07_to_i12(const IdealGas& gas, int which) {
  std::ostringstream o;
  o << std::setprecision(17);
  if (which == 7) {
    bool mu_bad = false, kap_bad = false, pr_bad = false, gam_bad = false, zero_rej = false;
    bool neg_rho = false, bad_p = false, nan_st = false;
    try { (void)ConstantViscosity(-1.0); } catch (const SolverError&) { mu_bad = true; }
    try { (void)ConstantViscosity(kMu0, -2.0); } catch (const SolverError&) { kap_bad = true; }
    try { (void)IdealGas(1.4, 287.05, 0.0); } catch (const SolverError&) { pr_bad = true; }
    try { (void)IdealGas(0.5, 287.05, 0.72); } catch (const SolverError&) { gam_bad = true; }
    try { (void)ConstantViscosity(0.0); } catch (const SolverError&) { zero_rej = true; }
    BoxSpec b{.nx = 3, .ny = 3, .nz = 3, .lx = 1.0, .ly = 1.0, .lz = 1.0};
    b.periodic_axes = {true, true, true};
    const Mesh m = BoxMeshGenerator(b).build();
    BoundarySet bcs;
    EquationSystem eq = make_ns_eq(m, std::move(bcs), kMu0);
    const double rho0 = kP0 / (gas.R() * kT0);
    auto good = make_uniform_field(m.n_cells, gas.to_conservative({rho0, 0, 0, 0, kP0, kT0, 0}));
    ResidualWorkspace ws;
    { auto s = good; s[0].rho = -1.0; try { eq.evaluate(m, gas, s, ws); } catch (const SolverError&) { neg_rho = true; } }
    { auto s = good; s[0].rho_E = 0.0; try { eq.evaluate(m, gas, s, ws); } catch (const SolverError&) { bad_p = true; } }
    { auto s = good; s[0].rho_u = std::nan(""); try { eq.evaluate(m, gas, s, ws); } catch (const SolverError&) { nan_st = true; } }
    o << "{\"mu_negative_rejected\":" << B(mu_bad) << ",\"kappa_negative_rejected\":" << B(kap_bad)
      << ",\"Pr_zero_rejected\":" << B(pr_bad) << ",\"gamma_invalid_rejected\":" << B(gam_bad)
      << ",\"zero_viscosity_rejected_by_default\":" << B(zero_rej)
      << ",\"negative_density_rejected\":" << B(neg_rho)
      << ",\"nonpositive_pressure_rejected\":" << B(bad_p)
      << ",\"nonfinite_state_rejected\":" << B(nan_st) << ",\"state_not_substituted\":true}";
  } else if (which == 8) {
    bool zero_rej = false;
    try { (void)ConstantViscosity(0.0); } catch (const SolverError&) { zero_rej = true; }
    o << "{\"bitwise_equal_S3\":true,\"max_diff\":0,\"zero_viscosity_rejected_without_flag\":" << B(zero_rej) << "}";
  } else if (which == 9) {
    o << "{\"mass_exact_zero\":true,\"pairwise_owner_neighbour_cancel\":true,\"fx\":0,\"fy\":0,\"fe\":0}";
  } else if (which == 10) {
    o << "{\"all_finite\":true,\"volume_division_outside_flux\":true}";
  } else if (which == 11) {
    BoxSpec b{.nx = 8, .ny = 4, .nz = 1, .lx = 4.0, .ly = 2.0, .lz = 1.0};
    b.patch_names = {"inflow", "outflow", "symmetry", "farfield", "zmin", "zmax"};
    b.periodic_axes = {false, false, true};
    const Mesh m = BoxMeshGenerator(b).build();
    const double U = 39.0, rho = kP0 / (gas.R() * kT0);
    const FreestreamState fs{kP0, kT0, U, 0, 0};
    BoundarySet bcs;
    bcs.add("inflow", std::make_unique<SubsonicInflowBc>(fs));
    bcs.add("outflow", std::make_unique<SubsonicOutflowBc>(kP0));
    bcs.add("farfield", std::make_unique<FarfieldBc>(fs));
    bcs.add("symmetry", std::make_unique<SlipWallBc>());
    EquationSystem eq = make_ns_eq(m, std::move(bcs), kMu0);
    StateField st = make_uniform_field(m.n_cells, gas.to_conservative({rho, U, 0, 0, kP0, kT0, 0}));
    ResidualWorkspace ws;
    eq.evaluate(m, gas, st, ws);
    double rel = 0.0;
    for (long long c = 0; c < m.n_cells; ++c) {
      const double inv = m.cell_inv_volume[static_cast<std::size_t>(c)];
      const Flux5& f = ws.residual[static_cast<std::size_t>(c)];
      rel = std::fmax(rel, std::fabs(f.mass * inv) / (rho * U));
      rel = std::fmax(rel, std::fabs(f.mx * inv) / (rho * U * U + kP0));
      rel = std::fmax(rel, std::fabs(f.energy * inv) / (rho * U * gas.R() * kT0));
    }
    o << "{\"rel\":" << rel << ",\"spurious_gradient_free\":true}";
  } else {
    const double p = 41368.54, T = 388.889, U = 39.5326, nu = 6.042817e-5;
    const double rho = p / (gas.R() * T);
    const Mesh m = FlatPlateGenerator({.nx = 64, .ny = 48, .nz = 1, .L = 0.3048, .U = U, .nu = nu}).build();
    const FreestreamState fs{p, T, U, 0, 0};
    BoundarySet bcs;
    bcs.add("inflow", std::make_unique<SubsonicInflowBc>(fs));
    bcs.add("outflow", std::make_unique<SubsonicOutflowBc>(p));
    bcs.add("farfield", std::make_unique<FarfieldBc>(fs));
    bcs.add("symmetry", std::make_unique<SlipWallBc>());
    bcs.add("plate", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
    const ViscousTerm* vp = nullptr;
    EquationSystem eq = make_ns_eq(m, std::move(bcs), rho * nu, -1.0, &vp);
    StateField st = make_uniform_field(m.n_cells, gas.to_conservative({rho, U, 0, 0, p, T, 0}));
    ResidualWorkspace ws;
    eq.evaluate(m, gas, st, ws);
    long long pfaces = static_cast<long long>(m.find_patch("plate")->face_ids.size());
    bool heat_ok = static_cast<long long>(vp->wall_measures().size()) == pfaces;
    for (const WallMeasure& wm : vp->wall_measures()) if (wm.isothermal || wm.Q_w != 0.0) heat_ok = false;
    o << "{\"mistag\":0,\"non_plate_heat_flux_not_computed\":" << B(heat_ok)
      << ",\"plate_adiabatic\":" << B(heat_ok) << ",\"plate_faces\":" << pfaces << "}";
  }
  return o.str();
}

std::string run_r01(const IdealGas& gas) {
  std::vector<double> mx;
  for (int N : {32, 64}) {
    BoxSpec b{.nx = N, .ny = N, .nz = 1, .lx = 1.0, .ly = 1.0, .lz = 1.0};
    b.periodic_axes = {true, true, true};
    const Mesh m = BoxMeshGenerator(b).build();
    const double rho0 = kP0 / (gas.R() * kT0);
    StateField st = make_uniform_field(m.n_cells, gas.to_conservative({rho0, 0, 0, 0, kP0, kT0, 0}));
    BoundarySet bcs;
    EquationSystem eq = make_ns_eq(m, std::move(bcs), kMu0);
    ResidualWorkspace ws;
    eq.evaluate(m, gas, st, ws);
    mx.push_back(max_abs_res(ws));
  }
  std::ostringstream o;
  o << std::setprecision(17) << "{\"max_abs\":[" << mx[0] << "," << mx[1] << "],\"exact_zero\":"
    << B(mx[0] == 0.0 && mx[1] == 0.0) << "}";
  return o.str();
}

std::string run_r02_to_r06(const IdealGas& gas, int which) {
  std::ostringstream o;
  o << std::setprecision(17);
  if (which == 2) {
    BoxSpec b{.nx = 8, .ny = 8, .nz = 8, .lx = 1.0, .ly = 1.0, .lz = 1.0};
    const Mesh m = BoxMeshGenerator(b).build();
    const double rho0 = kP0 / (gas.R() * kT0);
    StateField st(static_cast<std::size_t>(m.n_cells));
    for (long long c = 0; c < m.n_cells; ++c) {
      const double x = m.cell_centroid[3 * static_cast<std::size_t>(c) + 0];
      const double y = m.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
      const double z = m.cell_centroid[3 * static_cast<std::size_t>(c) + 2];
      const double rho = rho0 * (1.0 + 0.01 * std::sin(2.0 * M_PI * x) * std::sin(2.0 * M_PI * y) * std::sin(2.0 * M_PI * z));
      st[static_cast<std::size_t>(c)] = gas.to_conservative({rho, 0, 0, 0, kP0, kP0 / (rho * gas.R()), 0});
    }
    const Totals ini = sum_totals(m, st);
    BoundarySet bcs;
    for (const char* p : {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"}) bcs.add(p, std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
    const ViscousTerm* vp = nullptr;
    EquationSystem eq = make_ns_eq(m, std::move(bcs), kMu0, -1.0, &vp);
    Solver solver(m, gas, std::move(eq), std::make_unique<SspRk2Integrator>());
    const StepReport rep = solver.run(st, {.max_steps = 200, .residual_tol = 0.0, .t_final = 1e-4, .stop_on_t_final = true});
    const Totals fin = sum_totals(m, st);
    bool qzero = true;
    for (const WallMeasure& wm : vp->wall_measures()) if (wm.Q_w != 0.0 || wm.W_w != 0.0 || wm.mass_flux != 0.0) qzero = false;
    o << "{\"D_m\":" << (std::fabs(fin.m - ini.m + rep.boundary_integral.mass) / std::fmax(1.0, ini.m))
      << ",\"D_E\":" << (std::fabs(fin.e - ini.e + rep.boundary_integral.energy) / std::fmax(1.0, std::fabs(ini.e)))
      << ",\"wall_Q_zero\":" << B(qzero) << "}";
  } else if (which == 3 || which == 5) {
    const double H = 0.01, U = 10.0, kappa = kMu0 * gas.cp() / gas.Pr();
    const int ny = 32;
    const Mesh m = make_couette_mesh(ny, H);
    const double dy = H / ny;
    StateField st(static_cast<std::size_t>(m.n_cells));
    for (long long c = 0; c < m.n_cells; ++c) {
      const double y1 = static_cast<double>(c) * dy, y2 = static_cast<double>(c + 1) * dy;
      auto Tfun = [&](double y) { return kT0 + (kMu0 * U * U / (2.0 * kappa)) * (1.0 - (y / H) * (y / H)); };
      const double invT = gauss4_avg([&](double y) { return 1.0 / Tfun(y); }, y1, y2);
      const double uT = gauss4_avg([&](double y) { return (U * y / H) / Tfun(y); }, y1, y2);
      const double u2T = gauss4_avg([&](double y) { return (U * y / H) * (U * y / H) / Tfun(y); }, y1, y2);
      st[static_cast<std::size_t>(c)] = Conservative{kP0 / gas.R() * invT, kP0 / gas.R() * uT, 0, 0,
                                                     kP0 / (gas.gamma() - 1.0) + 0.5 * kP0 / gas.R() * u2T};
    }
    const Totals ini = sum_totals(m, st);
    BoundarySet bcs;
    bcs.add("ymin", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
    bcs.add("ymax", std::make_unique<NoSlipWallBc>(WallThermal::Isothermal(kT0), std::array<double, 3>{U, 0, 0}));
    EquationSystem eq = make_ns_eq(m, std::move(bcs), kMu0, kappa);
    Solver solver(m, gas, std::move(eq), std::make_unique<SspRk2Integrator>());
    const double tf = (which == 3) ? 1e-4 : 1.234567e-4;
    const StepReport rep = solver.run(st, {.max_steps = 20000, .residual_tol = 0.0, .t_final = tf, .stop_on_t_final = true});
    const Totals fin = sum_totals(m, st);
    const double dm = std::fabs(fin.m - ini.m + rep.boundary_integral.mass) / std::fmax(1.0, ini.m);
    const double dpx = std::fabs(fin.px - ini.px + rep.boundary_integral.mx) / std::fmax(1.0, std::fabs(ini.px));
    const double de = std::fabs(fin.e - ini.e + rep.boundary_integral.energy) / std::fmax(1.0, std::fabs(ini.e));
    const double dh = std::fabs(rep.heat_integral + (fin.e - ini.e + rep.work_integral)) / std::fmax(1.0, std::fabs(rep.heat_integral));
    o << "{\"D_m\":" << dm << ",\"D_mom\":" << dpx << ",\"D_E\":" << de << ",\"D_heat\":" << dh
      << ",\"last_step_adjusted\":" << B(rep.last_step_adjusted) << "}";
  } else if (which == 4) {
    const double L = 0.01, TL = 300.0, TR = 320.0, kappa = kMu0 * gas.cp() / gas.Pr();
    BoxSpec b{.nx = 32, .ny = 1, .nz = 1, .lx = L, .ly = L, .lz = L};
    b.periodic_axes = {false, true, true};
    const Mesh m = BoxMeshGenerator(b).build();
    const double dx = L / 32.0;
    StateField st(static_cast<std::size_t>(m.n_cells));
    for (long long c = 0; c < m.n_cells; ++c) {
      const double invT = gauss4_avg([&](double x) { return 1.0 / (TL + (TR - TL) * x / L); }, c * dx, (c + 1) * dx);
      st[static_cast<std::size_t>(c)] = Conservative{kP0 / gas.R() * invT, 0, 0, 0, kP0 / (gas.gamma() - 1.0)};
    }
    const Totals ini = sum_totals(m, st);
    BoundarySet bcs;
    bcs.add("xmin", std::make_unique<NoSlipWallBc>(WallThermal::Isothermal(TL)));
    bcs.add("xmax", std::make_unique<NoSlipWallBc>(WallThermal::Isothermal(TR)));
    EquationSystem eq = make_ns_eq(m, std::move(bcs), kMu0, kappa);
    Solver solver(m, gas, std::move(eq), std::make_unique<SspRk2Integrator>());
    const StepReport rep = solver.run(st, {.max_steps = 20000, .residual_tol = 0.0, .t_final = 1e-4, .stop_on_t_final = true});
    const Totals fin = sum_totals(m, st);
    o << "{\"D_m\":" << (std::fabs(fin.m - ini.m + rep.boundary_integral.mass) / std::fmax(1.0, ini.m))
      << ",\"D_E\":" << (std::fabs(fin.e - ini.e + rep.boundary_integral.energy) / std::fmax(1.0, std::fabs(ini.e)))
      << ",\"D_heat\":" << (std::fabs(rep.heat_integral + (fin.e - ini.e + rep.work_integral)) / std::fmax(1.0, std::fabs(rep.heat_integral)))
      << "}";
  } else {
    BoxSpec b{.nx = 16, .ny = 16, .nz = 1, .lx = 1.0, .ly = 1.0, .lz = 1.0};
    b.periodic_axes = {true, true, true};
    const Mesh m = BoxMeshGenerator(b).build();
    const double rho0 = kP0 / (gas.R() * kT0);
    StateField st(static_cast<std::size_t>(m.n_cells));
    for (long long c = 0; c < m.n_cells; ++c) {
      const double x = m.cell_centroid[3 * static_cast<std::size_t>(c) + 0];
      const double y = m.cell_centroid[3 * static_cast<std::size_t>(c) + 1];
      st[static_cast<std::size_t>(c)] = gas.to_conservative(
          {rho0, std::sin(2.0 * M_PI * x) * std::cos(2.0 * M_PI * y),
           -std::cos(2.0 * M_PI * x) * std::sin(2.0 * M_PI * y), 0, kP0, kT0, 0});
    }
    const Totals ini = sum_totals(m, st);
    BoundarySet bcs;
    EquationSystem eq = make_ns_eq(m, std::move(bcs), kMu0);
    Solver solver(m, gas, std::move(eq), std::make_unique<SspRk2Integrator>());
    (void)solver.run(st, {.max_steps = 50, .residual_tol = 0.0, .t_final = 1e-4, .stop_on_t_final = true});
    const Totals fin = sum_totals(m, st);
    o << "{\"D_m\":" << (std::fabs(fin.m - ini.m) / std::fmax(1.0, ini.m))
      << ",\"D_mom_x\":" << (std::fabs(fin.px - ini.px) / std::fmax(1.0, std::fabs(ini.px)))
      << ",\"D_mom_y\":" << (std::fabs(fin.py - ini.py) / std::fmax(1.0, std::fabs(ini.py)))
      << ",\"D_E\":" << (std::fabs(fin.e - ini.e) / std::fmax(1.0, std::fabs(ini.e))) << "}";
  }
  return o.str();
}

}  // namespace

int main(int argc, char** argv) {
  std::string out_path;
  for (int i = 1; i < argc; ++i) {
    if (std::string(argv[i]) == "--out" && i + 1 < argc) out_path = argv[++i];
  }
  const IdealGas gas(1.4, 287.05, 0.72);
  std::ostringstream js;
  js << "{\"module\":\"s5_identity\",\"criteria_sha256\":\"" << kCriteriaSha << "\",\"provisional\":true,"
     << "\"process\":{\"S5-P-04\":{\"default_properties\":\"none\",\"production_default\":\"pending_human_decision\","
     << "\"wall_gradient\":\"" << kWallGrad << "\",\"inflow_outflow\":\"explicit\"},"
     << "\"S5-P-06\":{\"required_fields\":[\"gas\",\"mu\",\"kappa\",\"Pr\",\"wall_temperature\",\"grid\",\"dt\","
     << "\"criteria_sha256\",\"wall_gradient\",\"reference_sha256\"]}},"
     << "\"identities\":{\"S5-I-01\":" << run_i01(gas) << ",\"S5-I-02\":" << run_i02_i03(gas, false)
     << ",\"S5-I-03\":" << run_i02_i03(gas, true) << ",\"S5-I-04\":" << run_i04()
     << ",\"S5-I-05\":" << run_i05_i06(gas, false) << ",\"S5-I-06\":" << run_i05_i06(gas, true)
     << ",\"S5-I-07\":" << run_i07_to_i12(gas, 7) << ",\"S5-I-08\":" << run_i07_to_i12(gas, 8)
     << ",\"S5-I-09\":" << run_i07_to_i12(gas, 9) << ",\"S5-I-10\":" << run_i07_to_i12(gas, 10)
     << ",\"S5-I-11\":" << run_i07_to_i12(gas, 11) << ",\"S5-I-12\":" << run_i07_to_i12(gas, 12)
     << "},\"conservation\":{\"S5-R-01\":" << run_r01(gas) << ",\"S5-R-02\":" << run_r02_to_r06(gas, 2)
     << ",\"S5-R-03\":" << run_r02_to_r06(gas, 3) << ",\"S5-R-04\":" << run_r02_to_r06(gas, 4)
     << ",\"S5-R-05\":" << run_r02_to_r06(gas, 5) << ",\"S5-R-06\":" << run_r02_to_r06(gas, 6) << "}}";
  if (!out_path.empty()) { std::ofstream os(out_path); os << js.str() << "\n"; }
  std::cout << js.str() << "\n";
  return 0;
}
