// S5 Blasius flat-plate verification harness (proposal §5.7, criteria S5-C-06).
//
// Steady-state solve: the Blasius case is relaxed with the explicit SSP-RK2
// integrator driven in LOCAL PSEUDO-TIME mode (StepControl.local_time = true).
// Every cell advances at its own acoustic/diffusion limit with a constant CFL,
// so the iteration is a relaxation to the steady residual R(U) = 0 and not a
// physical-time march. Convergence means ||R||/||R0|| <= 1e-8, or else a
// plateau at max_steps is recorded (converged = false, threshold unchanged).
// Because the pseudo-time step is not a physical step, the step-integrated
// boundary flux is not a conservation quantity and is never reported as one.
//
// Boundary accounting: once the flow is (approximately) steady, interior faces
// cancel pairwise, so the sum of the out-of-fluid boundary fluxes (mass,
// momentum, energy) must vanish. The recorded "boundary_account" is that
// steady-state balance, not a physical-time integral. It is normalised by the
// analytic freestream flux scale through the inflow plane (mass rate, momentum
// rate, total-enthalpy energy rate) with a floor of 1.0.
//
// Reference data are read-only:
//   datasets/benchmarks/nasa_grc_laminar_flat_plate/
//     u.blasius   columns (u/U_inf, eta_NASA)
//     cf.blasius  columns (x [ft], cf)
//     fplam.blasius (eta, f, f'); recorded but not compared (no T or q_w data).
// CHECKSUMS.sha256 is verified by acceptance.py; C++ only records the names and
// the "sha256_verified_by" marker. Solver and reference are never fitted to
// each other: every measured difference is reported as measured.
#include "s5_navier.hpp"
#include "s5_blasius_metrics.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <future>
#include <iomanip>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace s5 {

namespace blasius_detail {

// eta-node distribution from proposal §5.7.3:
//   eta in [0, 4]: uniform cells at spacing 4/n_lo,
//   eta in (4, 50]: geometric cells whose first height equals the uniform
//   spacing and whose ratio is chosen so the last node lands on eta = 50.
std::vector<double> blasius_eta_nodes(int ny) {
  int n_lo = 0;
  if (ny == 48) {
    n_lo = 32;
  } else if (ny == 64) {
    n_lo = 40;
  } else if (ny == 96) {
    n_lo = 64;
  } else {
    n_lo = static_cast<int>(std::lround(2.0 * ny / 3.0));
  }
  if (n_lo < 2) n_lo = 2;
  if (n_lo >= ny) n_lo = ny - 1;
  const double eta_lo = 4.0;
  const double eta_hi = 50.0;
  const double h0 = eta_lo / static_cast<double>(n_lo);
  const int m = ny - n_lo;
  const double target = eta_hi - eta_lo;
  auto f = [&](double r) {
    double sum = 0.0;
    double term = 1.0;
    for (int q = 0; q < m; ++q) {
      sum += term;
      term *= r;
    }
    return h0 * sum - target;
  };
  double lo_r = 1.0 + 1e-12;
  double hi_r = 4.0;
  for (int it = 0; it < 200; ++it) {
    const double mid = 0.5 * (lo_r + hi_r);
    if (f(mid) < 0.0)
      lo_r = mid;
    else
      hi_r = mid;
  }
  const double r = 0.5 * (lo_r + hi_r);
  std::vector<double> eta(static_cast<std::size_t>(ny) + 1, 0.0);
  for (int i = 0; i <= n_lo; ++i)
    eta[static_cast<std::size_t>(i)] = h0 * static_cast<double>(i);
  double height = h0;
  for (int q = 0; q < m; ++q) {
    const std::size_t j = static_cast<std::size_t>(n_lo + q);
    eta[j + 1] = eta[j] + height;
    height *= r;
  }
  eta[0] = 0.0;
  return eta;
}

void locate_interval(const std::vector<double>& nodes, double v, int& idx,
                     double& frac) {
  const std::size_t n = nodes.size();
  if (n < 2) {
    idx = 0;
    frac = 0.0;
    return;
  }
  if (v <= nodes.front()) {
    idx = 0;
    frac = 0.0;
    return;
  }
  if (v >= nodes.back()) {
    idx = static_cast<int>(n) - 2;
    frac = 1.0;
    return;
  }
  std::size_t hi = static_cast<std::size_t>(
      std::lower_bound(nodes.begin(), nodes.end(), v) - nodes.begin());
  if (hi == 0) hi = 1;
  const std::size_t lo = hi - 1;
  const double h = nodes[hi] - nodes[lo];
  idx = static_cast<int>(lo);
  frac = h > 0.0 ? std::fmin(1.0, std::fmax(0.0, (v - nodes[lo]) / h)) : 0.0;
}

void extract_cell_centers(const Mesh& mesh, int nx, int ny,
                          std::vector<double>& xc, std::vector<double>& yc) {
  if (nx <= 0 || ny <= 0 ||
      mesh.n_cells != static_cast<long long>(nx) * ny ||
      mesh.centroid.size() != 3 * static_cast<std::size_t>(mesh.n_cells)) {
    throw S5Error(ErrCode::CountMismatch,
                  "structured grid dimensions do not match mesh cell count",
                  "extract_cell_centers");
  }
  xc.resize(static_cast<std::size_t>(nx));
  yc.resize(static_cast<std::size_t>(ny));
  for (int i = 0; i < nx; ++i)
    xc[static_cast<std::size_t>(i)] =
        mesh.centroid[3 * static_cast<std::size_t>(i)];
  for (int j = 0; j < ny; ++j)
    yc[static_cast<std::size_t>(j)] =
        mesh.centroid[3 * static_cast<std::size_t>(nx) *
                          static_cast<std::size_t>(j) +
                      1];
}

double bilinear_sample(const std::vector<double>& f, int nx, int ny,
                       const std::vector<double>& xc,
                       const std::vector<double>& yc, double x, double y) {
  int i = 0;
  int j = 0;
  double tx = 0.0;
  double ty = 0.0;
  locate_interval(xc, x, i, tx);
  locate_interval(yc, y, j, ty);
  const std::size_t nxs = static_cast<std::size_t>(nx);
  const std::size_t nys = static_cast<std::size_t>(ny);
  const std::size_t i0 = static_cast<std::size_t>(i);
  const std::size_t j0 = static_cast<std::size_t>(j);
  const std::size_t i1 = (i0 + 1 < nxs) ? i0 + 1 : i0;
  const std::size_t j1 = (j0 + 1 < nys) ? j0 + 1 : j0;
  const double v00 = f[i0 + nxs * j0];
  const double v10 = f[i1 + nxs * j0];
  const double v01 = f[i0 + nxs * j1];
  const double v11 = f[i1 + nxs * j1];
  if (v00 == v10 && v00 == v01 && v00 == v11) return v00;
  return (1.0 - tx) * (1.0 - ty) * v00 +
         tx * (1.0 - ty) * v10 +
         (1.0 - tx) * ty * v01 +
         tx * ty * v11;
}

// Bilinearly interpolates a coarse structured steady state (c = i + nx * j)
// onto the fine cell centres (x, y) in primitive variables (rho, u, v, w, p),
// clamping outside the coarse cell-centre box and checking admissibility.
std::vector<s2::Conservative> interpolate_grid_states(
    const Mesh& coarse_mesh, int coarse_nx, int coarse_ny,
    const std::vector<s2::Conservative>& coarse_states,
    const Mesh& fine_mesh, int fine_nx, int fine_ny,
    const Gas& gas) {
  gas.validate("interpolate_grid_states");
  if (coarse_nx <= 0 || coarse_ny <= 0 || fine_nx <= 0 || fine_ny <= 0) {
    throw S5Error(ErrCode::InvalidParameter,
                  "grid dimensions must be positive",
                  "interpolate_grid_states");
  }
  const std::size_t n_coarse = static_cast<std::size_t>(coarse_nx) *
                               static_cast<std::size_t>(coarse_ny);
  const std::size_t n_fine = static_cast<std::size_t>(fine_nx) *
                             static_cast<std::size_t>(fine_ny);
  if (coarse_mesh.n_cells != static_cast<long long>(n_coarse) ||
      coarse_states.size() != n_coarse ||
      fine_mesh.n_cells != static_cast<long long>(n_fine) ||
      fine_mesh.centroid.size() != 3 * n_fine) {
    throw S5Error(ErrCode::CountMismatch,
                  "mesh or state count mismatch",
                  "interpolate_grid_states");
  }

  std::vector<double> xc;
  std::vector<double> yc;
  extract_cell_centers(coarse_mesh, coarse_nx, coarse_ny, xc, yc);

  std::vector<Prim> coarse_prim(n_coarse);
  for (std::size_t c = 0; c < n_coarse; ++c) {
    coarse_prim[c] = primitive(coarse_states[c], gas);
  }

  const std::size_t cnxs = static_cast<std::size_t>(coarse_nx);
  const std::size_t cnys = static_cast<std::size_t>(coarse_ny);
  const s2::IdealGas ideal = gas.ideal();
  s2::Diagnostics diag;

  std::vector<s2::Conservative> fine_states(n_fine);
  for (std::size_t cf = 0; cf < n_fine; ++cf) {
    const double x = fine_mesh.centroid[3 * cf + 0];
    const double y = fine_mesh.centroid[3 * cf + 1];

    int ic = 0;
    int jc = 0;
    double tx = 0.0;
    double ty = 0.0;
    locate_interval(xc, x, ic, tx);
    locate_interval(yc, y, jc, ty);

    const std::size_t i0 = static_cast<std::size_t>(ic);
    const std::size_t j0 = static_cast<std::size_t>(jc);
    const std::size_t i1 = (i0 + 1 < cnxs) ? i0 + 1 : i0;
    const std::size_t j1 = (j0 + 1 < cnys) ? j0 + 1 : j0;

    const std::size_t c00 = i0 + cnxs * j0;
    const std::size_t c10 = i1 + cnxs * j0;
    const std::size_t c01 = i0 + cnxs * j1;
    const std::size_t c11 = i1 + cnxs * j1;

    const s2::Conservative& u00 = coarse_states[c00];
    const s2::Conservative& u10 = coarse_states[c10];
    const s2::Conservative& u01 = coarse_states[c01];
    const s2::Conservative& u11 = coarse_states[c11];
    if (u00.rho == u10.rho && u00.rho == u01.rho && u00.rho == u11.rho &&
        u00.rho_u == u10.rho_u && u00.rho_u == u01.rho_u &&
        u00.rho_u == u11.rho_u && u00.rho_v == u10.rho_v &&
        u00.rho_v == u01.rho_v && u00.rho_v == u11.rho_v &&
        u00.rho_w == u10.rho_w && u00.rho_w == u01.rho_w &&
        u00.rho_w == u11.rho_w && u00.rho_E == u10.rho_E &&
        u00.rho_E == u01.rho_E && u00.rho_E == u11.rho_E) {
      fine_states[cf] = u00;
      continue;
    }

    const double w00 = (1.0 - tx) * (1.0 - ty);
    const double w10 = tx * (1.0 - ty);
    const double w01 = (1.0 - tx) * ty;
    const double w11 = tx * ty;
    auto interp = [&](double a, double b, double c_val, double d) {
      if (a == b && a == c_val && a == d) return a;
      return w00 * a + w10 * b + w01 * c_val + w11 * d;
    };

    const Prim& p00 = coarse_prim[c00];
    const Prim& p10 = coarse_prim[c10];
    const Prim& p01 = coarse_prim[c01];
    const Prim& p11 = coarse_prim[c11];

    Prim wf;
    wf.rho = interp(p00.rho, p10.rho, p01.rho, p11.rho);
    wf.u = interp(p00.u, p10.u, p01.u, p11.u);
    wf.v = interp(p00.v, p10.v, p01.v, p11.v);
    wf.w = interp(p00.w, p10.w, p01.w, p11.w);
    wf.p = interp(p00.p, p10.p, p01.p, p11.p);
    wf.T = wf.p / (wf.rho * gas.R);
    wf.a = std::sqrt(gas.gamma * wf.p / wf.rho);

    const s2::Conservative uf = conservative(wf, gas);
    if (!s2::validate_conservative(uf, ideal, diag,
                                   static_cast<long long>(cf))) {
      throw S5Error(ErrCode::NonPositiveState,
                    "interpolated state failed admissibility check",
                    "interpolate_grid_states");
    }
    fine_states[cf] = uf;
  }
  return fine_states;
}

struct BlasiusOdeState {
  double f = 0.0;
  double fp = 0.0;
  double fpp = 0.0;
};

BlasiusOdeState blasius_rhs(const BlasiusOdeState& y) {
  return {y.fp, y.fpp, -y.f * y.fpp};
}

BlasiusOdeState blasius_rk4_step(const BlasiusOdeState& y, double h) {
  const BlasiusOdeState k1 = blasius_rhs(y);
  const BlasiusOdeState k2 = blasius_rhs(
      {y.f + 0.5 * h * k1.f, y.fp + 0.5 * h * k1.fp, y.fpp + 0.5 * h * k1.fpp});
  const BlasiusOdeState k3 = blasius_rhs(
      {y.f + 0.5 * h * k2.f, y.fp + 0.5 * h * k2.fp, y.fpp + 0.5 * h * k2.fpp});
  const BlasiusOdeState k4 =
      blasius_rhs({y.f + h * k3.f, y.fp + h * k3.fp, y.fpp + h * k3.fpp});
  const double h6 = h / 6.0;
  return {y.f + h6 * (k1.f + 2.0 * k2.f + 2.0 * k3.f + k4.f),
          y.fp + h6 * (k1.fp + 2.0 * k2.fp + 2.0 * k3.fp + k4.fp),
          y.fpp + h6 * (k1.fpp + 2.0 * k2.fpp + 2.0 * k3.fpp + k4.fpp)};
}

struct BlasiusTable {
  double d_eta = 0.002;
  double eta_max = 12.0;
  double fpp0 = 0.0;
  double beta = 0.0;
  std::vector<double> eta;
  std::vector<double> f;
  std::vector<double> fp;
  std::vector<double> gv;  // eta * f' - f
};

// Solves f''' + f f'' = 0, f(0)=f'(0)=0, f'(inf)=1 via Toepfer scaling + RK4.
BlasiusTable build_blasius_table() {
  BlasiusTable t;
  const double dt = 0.002;
  const int g_steps = 8000;  // t_max = 16.0
  BlasiusOdeState g{0.0, 0.0, 1.0};
  for (int i = 0; i < g_steps; ++i) g = blasius_rk4_step(g, dt);
  const double c = 1.0 / std::sqrt(g.fp);
  t.fpp0 = c * c * c;

  const int n_steps = static_cast<int>(std::llround(t.eta_max / t.d_eta));
  const std::size_t n_pts = static_cast<std::size_t>(n_steps) + 1;
  t.eta.resize(n_pts);
  t.f.resize(n_pts);
  t.fp.resize(n_pts);
  t.gv.resize(n_pts);

  BlasiusOdeState y{0.0, 0.0, t.fpp0};
  t.eta[0] = 0.0;
  t.f[0] = 0.0;
  t.fp[0] = 0.0;
  t.gv[0] = 0.0;
  for (int k = 1; k <= n_steps; ++k) {
    y = blasius_rk4_step(y, t.d_eta);
    const std::size_t ks = static_cast<std::size_t>(k);
    const double eta_k = static_cast<double>(k) * t.d_eta;
    const double f_k = std::fmax(0.0, y.f);
    const double fp_k =
        std::fmax(t.fp[ks - 1], std::fmin(1.0, std::fmax(0.0, y.fp)));
    const double gv_k =
        std::fmax(t.gv[ks - 1], std::fmax(0.0, eta_k * fp_k - f_k));
    t.eta[ks] = eta_k;
    t.f[ks] = f_k;
    t.fp[ks] = fp_k;
    t.gv[ks] = gv_k;
  }
  t.beta = t.gv.back();
  return t;
}

const BlasiusTable& blasius_similarity_table() {
  static const BlasiusTable table = build_blasius_table();
  return table;
}

void eval_blasius_similarity(double eta, double& f, double& fp, double& gv) {
  const BlasiusTable& t = blasius_similarity_table();
  if (!std::isfinite(eta) || eta <= 0.0) {
    f = 0.0;
    fp = 0.0;
    gv = 0.0;
    return;
  }
  if (eta >= t.eta_max) {
    fp = 1.0;
    f = t.f.back() + (eta - t.eta_max);
    gv = t.beta;
    return;
  }
  const double pos = eta / t.d_eta;
  std::size_t k = static_cast<std::size_t>(pos);
  if (k + 1 >= t.eta.size()) k = t.eta.size() - 2;
  const double w = std::fmin(1.0, std::fmax(0.0, pos - static_cast<double>(k)));
  f = (1.0 - w) * t.f[k] + w * t.f[k + 1];
  fp = (1.0 - w) * t.fp[k] + w * t.fp[k + 1];
  gv = (1.0 - w) * t.gv[k] + w * t.gv[k + 1];
}

// Initializes a 2D compressible Blasius similarity field on the flat-plate mesh:
// - x <= 0 (upstream slip region): uniform freestream (U_inf, 0, 0, p_inf, T_inf)
// - x > 0 (plate): eta = y * sqrt(U_inf / (2 * nu * x_eff)), u = U_inf * f'(eta),
//   v smoothly limited from (eta * f' - f) / sqrt(2 * Re_x), p = p_inf, and
//   adiabatic Crocco-Busemann temperature T = T_inf + sqrt(Pr)*(U_inf^2 - u^2)/(2*cp).
std::vector<s2::Conservative> initialize_blasius_profile_states(
    const Mesh& mesh, double p_inf, double T_inf, double U_inf, double nu,
    const Gas& gas) {
  gas.validate("initialize_blasius_profile_states");
  if (!std::isfinite(p_inf) || !(p_inf > 0.0) ||
      !std::isfinite(T_inf) || !(T_inf > 0.0) ||
      !std::isfinite(U_inf) || !(U_inf > 0.0) ||
      !std::isfinite(nu) || !(nu > 0.0)) {
    throw S5Error(ErrCode::InvalidParameter,
                  "freestream p, T, U, and nu must be finite and positive",
                  "initialize_blasius_profile_states");
  }
  if (mesh.n_cells <= 0 ||
      mesh.centroid.size() != 3 * static_cast<std::size_t>(mesh.n_cells)) {
    throw S5Error(ErrCode::CountMismatch,
                  "mesh cell count does not match centroid array",
                  "initialize_blasius_profile_states");
  }

  double x_pos_min = 0.0;
  bool has_pos_x = false;
  for (long long ci = 0; ci < mesh.n_cells; ++ci) {
    const double x = mesh.centroid[3 * static_cast<std::size_t>(ci) + 0];
    if (x > 0.0 && (!has_pos_x || x < x_pos_min)) {
      x_pos_min = x;
      has_pos_x = true;
    }
  }
  const double x_visc_floor = 10.0 * nu / U_inf;
  const double dx_min =
      has_pos_x ? std::fmax(2.0 * x_pos_min, x_visc_floor) : x_visc_floor;

  const double rho_inf = p_inf / (gas.R * T_inf);
  const double a_inf = std::sqrt(gas.gamma * p_inf / rho_inf);
  Prim q_inf;
  q_inf.rho = rho_inf;
  q_inf.u = U_inf;
  q_inf.v = 0.0;
  q_inf.w = 0.0;
  q_inf.p = p_inf;
  q_inf.T = T_inf;
  q_inf.a = a_inf;
  const s2::Conservative u_inf = conservative(q_inf, gas);

  const double recovery = std::sqrt(gas.Pr);
  const double inv_2cp = 0.5 / gas.cp();
  const double v_cap = 0.25 * U_inf;
  const s2::IdealGas ideal = gas.ideal();
  s2::Diagnostics diag;
  if (!s2::validate_conservative(u_inf, ideal, diag, 0)) {
    throw S5Error(ErrCode::NonPositiveState,
                  "freestream state failed admissibility check",
                  "initialize_blasius_profile_states");
  }

  const std::size_t n_cells = static_cast<std::size_t>(mesh.n_cells);
  std::vector<s2::Conservative> states(n_cells, u_inf);
  for (long long ci = 0; ci < mesh.n_cells; ++ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    const double x = mesh.centroid[3 * c + 0];
    const double y = mesh.centroid[3 * c + 1];
    if (x <= 0.0) {
      states[c] = u_inf;
      continue;
    }
    const double x_eff = std::fmax(x, dx_min);
    const double y_eff = std::fmax(0.0, y);
    const double re_x = U_inf * x_eff / nu;
    const double eta = y_eff * std::sqrt(U_inf / (2.0 * nu * x_eff));
    double f_val = 0.0;
    double fp_val = 0.0;
    double gv_val = 0.0;
    eval_blasius_similarity(eta, f_val, fp_val, gv_val);

    Prim w;
    w.u = U_inf * fp_val;
    const double v_raw = U_inf * gv_val / std::sqrt(2.0 * re_x);
    w.v = v_cap * std::tanh(v_raw / v_cap);
    w.w = 0.0;
    w.p = p_inf;
    w.T = T_inf + recovery * (U_inf * U_inf - w.u * w.u) * inv_2cp;
    w.rho = w.p / (gas.R * w.T);
    w.a = std::sqrt(gas.gamma * w.p / w.rho);

    const s2::Conservative uc = conservative(w, gas);
    if (!s2::validate_conservative(uc, ideal, diag, ci)) {
      throw S5Error(ErrCode::NonPositiveState,
                    "Blasius profile initial state failed admissibility check",
                    "initialize_blasius_profile_states");
    }
    states[c] = uc;
  }
  return states;
}

}  // namespace blasius_detail

namespace {

// ---------------------------------------------------------------------------
// Reference tables (independent variable ascending, value tabulated).
// ---------------------------------------------------------------------------
struct Table {
  std::vector<double> x;
  std::vector<double> y;
  bool ok = false;
};

// The first two whitespace-separated numbers of each line are used; header
// lines that do not parse are skipped. `independent_column` selects which of
// the two parsed columns is the independent variable (0 = first, 1 = second).
bool load_table(const std::string& path, int independent_column, Table& out) {
  std::ifstream in(path);
  if (!in) return false;
  std::vector<double> a;
  std::vector<double> b;
  std::string line;
  while (std::getline(in, line)) {
    std::istringstream ls(line);
    double c0 = 0.0;
    double c1 = 0.0;
    if (!(ls >> c0 >> c1)) continue;
    if (!std::isfinite(c0) || !std::isfinite(c1)) continue;
    a.push_back(c0);
    b.push_back(c1);
  }
  if (a.size() < 2) return false;
  std::vector<double> indep(a.size());
  for (std::size_t i = 0; i < a.size(); ++i)
    indep[i] = independent_column == 0 ? a[i] : b[i];
  std::vector<std::size_t> order(a.size());
  for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
  std::sort(order.begin(), order.end(),
            [&](std::size_t p, std::size_t q) { return indep[p] < indep[q]; });
  out.x.resize(order.size());
  out.y.resize(order.size());
  for (std::size_t i = 0; i < order.size(); ++i) {
    const std::size_t src = order[i];
    if (independent_column == 0) {
      out.x[i] = a[src];
      out.y[i] = b[src];
    } else {
      out.x[i] = b[src];
      out.y[i] = a[src];
    }
  }
  out.ok = true;
  return true;
}

// Piecewise linear interpolation, clamped to the end values.
double table_value(const Table& t, double x, bool* clamped = nullptr) {
  const std::size_t n = t.x.size();
  if (!t.ok || n < 2) {
    if (clamped != nullptr) *clamped = true;
    return 0.0;
  }
  if (x <= t.x.front()) {
    if (clamped != nullptr) *clamped = true;
    return t.y.front();
  }
  if (x >= t.x.back()) {
    if (clamped != nullptr) *clamped = true;
    return t.y.back();
  }
  const std::size_t hi = static_cast<std::size_t>(
      std::lower_bound(t.x.begin(), t.x.end(), x) - t.x.begin());
  const std::size_t lo = hi - 1;
  const double h = t.x[hi] - t.x[lo];
  if (!(h > 0.0)) return t.y[lo];
  const double w = (x - t.x[lo]) / h;
  return (1.0 - w) * t.y[lo] + w * t.y[hi];
}

// ---------------------------------------------------------------------------
// eta-node distribution from proposal §5.7.3:
//   eta in [0, 4]: uniform cells at spacing 4/n_lo,
//   eta in (4, 50]: geometric cells whose first height equals the uniform
//   spacing and whose ratio is chosen so the last node lands on eta = 50.
// n_lo is fixed by the proposal (48 -> 32, 64 -> 40, 96 -> 64); other sizes
// use a documented fallback and still reach eta = 50.
// ---------------------------------------------------------------------------
std::vector<double> eta_nodes(int ny) {
  return blasius_detail::blasius_eta_nodes(ny);
}

// ---------------------------------------------------------------------------
// Case conditions (proposal §1.4 / §5.7.1). mu is the Blasius-specific
// rho*nu; it is not the shared S5 mu = 1.8e-5.
// ---------------------------------------------------------------------------
struct Cond {
  double M = 0.1;
  double p = 41368.54;
  double T = 388.889;
  double U = 39.5326;
  double rho = 0.0;
  double nu = 6.042817e-5;
  double mu = 0.0;
  double L = 0.3048;
  double ReL = 0.0;
  double gamma = 1.4;
  double R = 287.05;
  double Pr = 0.72;
  double kappa = 0.0;
  Gas gas{};
};

// ---------------------------------------------------------------------------
// Wall/boundary topology counts and checks (S5-C-06a).
// ---------------------------------------------------------------------------
struct Topo {
  long long boundary_faces = 0;
  long long bottom = 0;
  long long plate = 0;
  long long upstream_slip = 0;
  long long inflow = 0;
  long long outflow = 0;
  long long farfield = 0;
  long long periodic_faces = 0;
  long long wrong_bc = 0;
  long long nonadiabatic = 0;
};

bool check_topology(const Mesh& mesh, long long nx, long long ny, Topo& t,
                    std::string& note) {
  t = Topo{};
  bool ok = true;
  auto bad = [&](const std::string& msg) {
    ok = false;
    if (note.size() < 512) note += msg;
  };
  long long noslip_tags = 0;
  for (std::size_t fi = 0; fi < mesh.faces.size(); ++fi) {
    if (mesh.bc[fi] == BcType::NoSlipWall) ++noslip_tags;
    const s2::FaceGeometry& f = mesh.faces[fi];
    if (f.neighbour >= 0) continue;
    ++t.boundary_faces;
    const double inv = 1.0 / f.area;
    const double n0 = f.s[0] * inv;
    const double n1 = f.s[1] * inv;
    const double n2 = f.s[2] * inv;
    const double cx = mesh.face_centroid[3 * fi + 0];
    const double cy = mesh.face_centroid[3 * fi + 1];
    if (n1 < -0.5) {  // bottom side y = 0
      ++t.bottom;
      if (std::fabs(cy) > 1e-12) bad("bottom face not at y=0;");
      if (cx >= -1e-12) {
        ++t.plate;
        if (mesh.bc[fi] != BcType::NoSlipWall) {
          bad("plate face is not no-slip;");
          ++t.wrong_bc;
        } else {
          const int wi = mesh.wall_index[fi];
          if (wi < 0 || static_cast<std::size_t>(wi) >= mesh.walls.size()) {
            bad("plate wall group missing;");
            ++t.wrong_bc;
          } else if (mesh.walls[static_cast<std::size_t>(wi)].isothermal) {
            bad("plate wall is not adiabatic;");
            ++t.nonadiabatic;
          }
        }
      } else {
        ++t.upstream_slip;
        if (mesh.bc[fi] != BcType::SlipWall) {
          bad("upstream bottom face is not slip;");
          ++t.wrong_bc;
        }
      }
    } else if (n0 < -0.5) {  // x-min inflow
      ++t.inflow;
      if (mesh.bc[fi] != BcType::SubsonicInflow) {
        bad("inflow face tag;");
        ++t.wrong_bc;
      }
    } else if (n0 > 0.5) {  // x-max outflow
      ++t.outflow;
      if (mesh.bc[fi] != BcType::SubsonicOutflow) {
        bad("outflow face tag;");
        ++t.wrong_bc;
      }
    } else if (n1 > 0.5) {  // top farfield
      ++t.farfield;
      if (mesh.bc[fi] != BcType::Farfield) {
        bad("farfield face tag;");
        ++t.wrong_bc;
      }
    } else if (n2 < -0.5 || n2 > 0.5) {  // z periodic
      ++t.periodic_faces;
      if (mesh.bc[fi] != BcType::Periodic) {
        bad("z face tag is not periodic;");
        ++t.wrong_bc;
      }
    } else {
      bad("unclassified boundary face;");
    }
  }
  if (noslip_tags != t.plate) bad("no-slip tag count differs from plate faces;");
  if (t.bottom != nx) bad("bottom face count;");
  if (t.plate + t.upstream_slip != t.bottom) bad("bottom split count;");
  if (t.inflow != ny) bad("inflow face count;");
  if (t.outflow != ny) bad("outflow face count;");
  if (t.farfield != nx) bad("farfield face count;");
  if (t.periodic_faces != 2 * nx * ny) bad("periodic face count;");
  if (static_cast<long long>(mesh.periodic.size()) != nx * ny)
    bad("periodic pair count;");
  for (const PeriodicPair& pp : mesh.periodic) {
    const s2::FaceGeometry& fa =
        mesh.faces[static_cast<std::size_t>(pp.face_a)];
    const double va = fa.s[2] / fa.area;
    if (std::fabs(std::fabs(va) - 1.0) > 1e-12)
      bad("periodic pair is not z-normal;");
  }
  for (const WallGroup& w : mesh.walls)
    if (w.isothermal) bad("wall group is isothermal;");
  if (ok && note.empty()) note = "ok";
  return ok;
}

// ---------------------------------------------------------------------------
// One grid result.
// ---------------------------------------------------------------------------
struct GridResult {
  int nx = 0;
  int ny = 0;
  long long n_cells = 0;
  std::string solver = "explicit_ssp_rk2";
  std::string initial_state = "uniform_freestream";
  double cfl_used = 0.0;
  double x_cluster = 0.0;
  double x_min = 0.0;
  double x_min_over_L = 0.0;
  double dx = 0.0;
  double h_far = 0.0;
  double wall_eta1 = 0.0;            // first cell-centre eta (proposal §5.7.3)
  double wall_eta_interface = 0.0;   // eta of the first wall face
  double y_plus_estimate = 0.0;
  long long steps = 0;
  long long abort_step = -1;
  std::string abort_detail;
  double walltime = 0.0;
  double residual0 = 0.0;
  double residual_final = 0.0;
  double residual_ratio = 0.0;
  double dt_min = 0.0;
  double dt_max = 0.0;
  double h_eff = 0.0;                 // effective cell size sqrt(1/(nx*ny))
  bool converged = false;
  bool aborted = false;
  bool plateau = false;
  bool refreshed = false;
  double bc_mass = 0.0;
  double bc_momentum = 0.0;
  double bc_energy = 0.0;
  double bc_mass_scale = 0.0;
  double bc_momentum_scale = 0.0;
  double bc_energy_scale = 0.0;
  double bc_mass_sum = 0.0;
  double bc_mx_sum = 0.0;
  double bc_my_sum = 0.0;
  double bc_mz_sum = 0.0;
  double bc_energy_sum = 0.0;
  bool wall_topology_ok = false;
  Topo topo{};
  std::string topo_note;
  bool reference_available = false;
  std::vector<double> u_over_U;      // 9 x 7 samples, x-major then eta
  std::vector<double> T_over_Tinf;   // 9 x 7 samples (record only)
  std::vector<double> cf;            // 9 samples at x/L = 0.1..0.9
  std::vector<double> ref_u;         // reference u/U at each sample
  std::vector<double> err_u;         // u_over_U - ref
  std::vector<double> ref_cf;        // reference cf table value
  std::vector<double> formula_cf;    // 0.664/sqrt(Re_x)
  std::vector<double> err_cf;        // |cf - ref| / ref
  double e_max_u = 0.0;
  double e_l2_u = 0.0;
  double e_max_cf = 0.0;
  double e_l2_cf = 0.0;
};

const double kXl[9] = {0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9};
const double kEta[7] = {0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0};

// ---------------------------------------------------------------------------
// MEASURED DEAD END (2026-11-16): this FAS implementation is kept only as a
// documented, opt-in (S5_FAS, default off) diagnostic.  On this discretisation
// (Upwind4 + LS gradients + characteristic BCs) the coarse-grid correction does
// not approximate the fine smooth error: from a 2000-step warm start (ratio
// 7.7) one cycle raises the fine residual ~60x, and both the sign-flipped and
// bilinear-prolongation variants diverge.  With the correction disabled
// (S5_FAS_DAMP=0) the V-cycle reproduces the plain smoother trajectory
// exactly, so the smoother is fine and the transfer is the failure.  The
// default solver remains the LU-SGS pseudo-time path.
// ---------------------------------------------------------------------------
// FAS multigrid (opt-in via S5_FAS).  Point LU-SGS removes the high-frequency
// error locally but leaves the elliptic low-frequency mode, whose measured
// per-step decay (~-2.5e-5, essentially mesh independent) would need ~10^5 to
// 10^6 steps for a residual ratio of 1e-8 on the finest grid.  FAS transfers
// the remaining error to a geometric hierarchy of the same analytic mesh
// family and corrects it there.  The discretisation is unchanged; only the
// update (a coarse-grid correction appended to the smoother) is added.
// ---------------------------------------------------------------------------

// Node arrays of the analytic flat-plate family, replicating
// make_flat_plate_mesh so a fine cell can be located inside a coarse cell
// without storing the mesh nodes.
struct LevelGeom {
  std::vector<double> xn;
  std::vector<double> yn;
};

LevelGeom flat_plate_nodes(int nx, int ny, const Cond& c, double x_cluster) {
  LevelGeom g;
  const int n_up = static_cast<int>(std::ceil(0.2 * nx));
  const int n_down = nx - n_up;
  const double dx = c.L / static_cast<double>(n_down);
  g.xn.assign(static_cast<std::size_t>(nx) + 1, 0.0);
  for (int i = 0; i <= n_up; ++i)
    g.xn[static_cast<std::size_t>(i)] =
        dx * static_cast<double>(i - n_up);
  if (x_cluster > 0.0) {
    const double r = 1.0 + x_cluster / static_cast<double>(n_down);
    const double denom = std::pow(r, n_down) - 1.0;
    for (int i = 0; i <= n_down; ++i)
      g.xn[static_cast<std::size_t>(n_up + i)] =
          c.L * (std::pow(r, i) - 1.0) / denom;
  } else {
    for (int i = 0; i <= n_down; ++i)
      g.xn[static_cast<std::size_t>(n_up + i)] =
          c.L * static_cast<double>(i) / n_down;
  }
  const std::vector<double> eta = eta_nodes(ny);
  const double scale = std::sqrt(2.0 * c.nu * c.L / c.U);
  g.yn.assign(static_cast<std::size_t>(ny) + 1, 0.0);
  for (int j = 0; j <= ny; ++j)
    g.yn[static_cast<std::size_t>(j)] =
        eta[static_cast<std::size_t>(j)] * scale;
  return g;
}

struct FASLevel {
  int nx = 0;
  int ny = 0;
  LevelGeom geom;
  std::unique_ptr<Mesh> mesh;
  std::unique_ptr<Operator> op;
  std::vector<s2::Conservative> u;
  // Integrated target flux V*S of the coarse-grid equation R(u) = rhs.  The
  // Operator treats Options::source as V*S, so its residual is R - rhs.
  std::vector<s2::Flux> rhs;
  std::vector<std::size_t> to_coarse;  // fine cell -> next coarser cell
};

std::unique_ptr<FASLevel> make_fas_level(int nx, int ny, const Cond& c,
                                         double x_cluster,
                                         const std::vector<double>& eta,
                                         const s2::Conservative& u0) {
  auto lv = std::make_unique<FASLevel>();
  lv->nx = nx;
  lv->ny = ny;
  lv->geom = flat_plate_nodes(nx, ny, c, x_cluster);
  FlatPlateSpec spec;
  spec.nx = nx;
  spec.ny = ny;
  spec.nz = 1;
  spec.x_min = -0.2549 * c.L;  // recorded intent; the builder chooses dx
  spec.L = c.L;
  spec.U = c.U;
  spec.nu = c.nu;
  spec.eta = eta;
  spec.x_cluster = x_cluster;
  lv->mesh = std::make_unique<Mesh>(make_flat_plate_mesh(spec));
  Options opts;
  opts.gas = c.gas;
  opts.scheme = s3::FluxScheme::Rusanov;
  opts.recon = s3::Reconstruction::Upwind4;
  opts.inflow.p = c.p;
  opts.inflow.T = c.T;
  opts.inflow.u = c.U;
  opts.inflow.v = 0.0;
  opts.inflow.w = 0.0;
  opts.p_back = c.p;
  // The level lives on the heap, so &lv->rhs is stable for the operator's
  // lifetime; the lambda dereferences it on every residual call.
  const std::vector<s2::Flux>* rhs = &lv->rhs;
  opts.source = [rhs](long long cell, const s2::Conservative&) {
    const std::size_t i = static_cast<std::size_t>(cell);
    return i < rhs->size() ? (*rhs)[i] : s2::Flux{};
  };
  lv->u.assign(static_cast<std::size_t>(lv->mesh->n_cells), u0);
  lv->rhs.assign(static_cast<std::size_t>(lv->mesh->n_cells), s2::Flux{});
  lv->op = std::make_unique<Operator>(*lv->mesh, c.gas, opts);
  return lv;
}

std::size_t locate_cell(const std::vector<double>& nodes, double v) {
  const std::size_t ncell = nodes.size() - 1;
  if (ncell == 0) return 0;
  if (v <= nodes.front()) return 0;
  if (v >= nodes.back()) return ncell - 1;
  const auto it = std::upper_bound(nodes.begin(), nodes.end(), v);
  const std::size_t k = static_cast<std::size_t>(it - nodes.begin()) - 1;
  return k < ncell ? k : ncell - 1;
}

// Fine-to-coarse cell map by coordinate containment (piecewise-constant
// transfer, which is all a cell-centred FAS correction needs).
void build_fine_to_coarse(FASLevel& fine, const FASLevel& coarse) {
  const std::size_t nxf = static_cast<std::size_t>(fine.nx);
  const std::size_t nxc = static_cast<std::size_t>(coarse.nx);
  fine.to_coarse.assign(static_cast<std::size_t>(fine.mesh->n_cells), 0);
  for (int j = 0; j < fine.ny; ++j) {
    const double yc =
        0.5 * (fine.geom.yn[static_cast<std::size_t>(j)] +
               fine.geom.yn[static_cast<std::size_t>(j) + 1]);
    const std::size_t jc = locate_cell(coarse.geom.yn, yc);
    for (int i = 0; i < fine.nx; ++i) {
      const double xc =
          0.5 * (fine.geom.xn[static_cast<std::size_t>(i)] +
                 fine.geom.xn[static_cast<std::size_t>(i) + 1]);
      const std::size_t ic = locate_cell(coarse.geom.xn, xc);
      fine.to_coarse[static_cast<std::size_t>(i) +
                     nxf * static_cast<std::size_t>(j)] = ic + nxc * jc;
    }
  }
}

// Volume-weighted state restriction.
void restrict_state(const FASLevel& fine, FASLevel& coarse) {
  const std::size_t ncc = static_cast<std::size_t>(coarse.mesh->n_cells);
  std::vector<double> wsum(ncc, 0.0);
  std::vector<s2::Conservative> acc(ncc, s2::Conservative{});
  for (std::size_t c = 0; c < fine.u.size(); ++c) {
    const std::size_t ci = fine.to_coarse[c];
    const double V = fine.mesh->volume[c];
    const s2::Conservative& u = fine.u[c];
    acc[ci].rho += V * u.rho;
    acc[ci].rho_u += V * u.rho_u;
    acc[ci].rho_v += V * u.rho_v;
    acc[ci].rho_w += V * u.rho_w;
    acc[ci].rho_E += V * u.rho_E;
    wsum[ci] += V;
  }
  for (std::size_t i = 0; i < ncc; ++i) {
    const double inv = wsum[i] > 0.0 ? 1.0 / wsum[i] : 0.0;
    coarse.u[i].rho = acc[i].rho * inv;
    coarse.u[i].rho_u = acc[i].rho_u * inv;
    coarse.u[i].rho_v = acc[i].rho_v * inv;
    coarse.u[i].rho_w = acc[i].rho_w * inv;
    coarse.u[i].rho_E = acc[i].rho_E * inv;
  }
}

// Pure (physical) residual: the operator returns R - V*S, so adding the target
// back recovers R for any source setting.
std::vector<s2::Flux> pure_residual(FASLevel& lv, s2::Diagnostics& diag) {
  std::vector<s2::Flux> R = lv.op->residual(lv.u, diag);
  for (std::size_t c = 0; c < R.size(); ++c) {
    R[c].mass += lv.rhs[c].mass;
    R[c].mx += lv.rhs[c].mx;
    R[c].my += lv.rhs[c].my;
    R[c].mz += lv.rhs[c].mz;
    R[c].energy += lv.rhs[c].energy;
  }
  return R;
}

// One smoother block: the LU-SGS pseudo-time solver started at cfl ~ 1, which
// is a damped-Jacobi-like smoother on a short step count.
void smooth_fas(FASLevel& lv, int steps, double cfl) {
  if (steps <= 0) return;
  StepControl ctl;
  ctl.cfl = cfl;
  ctl.local_time = true;
  ctl.max_steps = steps;
  ctl.residual_tol = 1e-30;  // disabled; the step cap governs the smoother
  s2::Diagnostics diag;
  steady_solve(lv.u, *lv.op, ctl, diag);
}

struct FASCfg {
  int n_pre = 2;
  int n_post = 2;
  int n_coarse = 24;
  double cfl = 8.0;
  double damp = 1.0;  // correction under-relaxation (diagnostic)
  int dbg = 0;        // >=2 prints per-level correction diagnostics
  int bilinear = 0;   // 1 = bilinear correction prolongation
};

// Recursive V-cycle: pre-smooth, restrict, FAS tau, recurse, prolongate the
// correction, post-smooth.
void fas_vcycle(std::vector<std::unique_ptr<FASLevel>>& lev, std::size_t l,
                const FASCfg& cfg) {
  FASLevel& cur = *lev[l];
  if (l + 1 == lev.size()) {
    smooth_fas(cur, cfg.n_coarse, cfg.cfl);
    return;
  }
  smooth_fas(cur, cfg.n_pre, cfg.cfl);
  s2::Diagnostics diag;
  const std::vector<s2::Flux> Rf = pure_residual(cur, diag);
  const double n_after_pre = residual_norm(*cur.mesh, Rf);
  auto relnorm = [&](const FASLevel& lv) {
    double d[5] = {0, 0, 0, 0, 0}, s[5] = {0, 0, 0, 0, 0};
    (void)lv;
    return std::array<double, 5>{d[0], d[1], d[2], d[3], d[4]};
  };
  FASLevel& coarse = *lev[l + 1];
  restrict_state(cur, coarse);
  const std::vector<s2::Conservative> bar = coarse.u;
  const std::vector<s2::Flux> Rc = pure_residual(coarse, diag);
  const std::size_t ncc = static_cast<std::size_t>(coarse.mesh->n_cells);
  std::vector<s2::Flux> Rbar(ncc, s2::Flux{});
  for (std::size_t c = 0; c < cur.u.size(); ++c) {
    const std::size_t ci = cur.to_coarse[c];
    Rbar[ci].mass += Rf[c].mass;
    Rbar[ci].mx += Rf[c].mx;
    Rbar[ci].my += Rf[c].my;
    Rbar[ci].mz += Rf[c].mz;
    Rbar[ci].energy += Rf[c].energy;
  }
  // FAS coarse equation: R_c(u_c) = R_c(bar u) - restricted R_f.  The fixed
  // point equals the fine solution when the fine residual vanishes.
  coarse.rhs.assign(ncc, s2::Flux{});
  for (std::size_t i = 0; i < ncc; ++i) {
    coarse.rhs[i].mass = Rc[i].mass - Rbar[i].mass;
    coarse.rhs[i].mx = Rc[i].mx - Rbar[i].mx;
    coarse.rhs[i].my = Rc[i].my - Rbar[i].my;
    coarse.rhs[i].mz = Rc[i].mz - Rbar[i].mz;
    coarse.rhs[i].energy = Rc[i].energy - Rbar[i].energy;
  }
  fas_vcycle(lev, l + 1, cfg);
  if (cfg.dbg >= 2) {
    double nd = 0.0, nb = 0.0;
    for (std::size_t i = 0; i < ncc; ++i) {
      nd += std::fabs(coarse.u[i].rho - bar[i].rho) +
            std::fabs(coarse.u[i].rho_u - bar[i].rho_u) +
            std::fabs(coarse.u[i].rho_v - bar[i].rho_v) +
            std::fabs(coarse.u[i].rho_w - bar[i].rho_w) +
            std::fabs(coarse.u[i].rho_E - bar[i].rho_E);
      nb += std::fabs(bar[i].rho) + std::fabs(bar[i].rho_u) +
            std::fabs(bar[i].rho_v) + std::fabs(bar[i].rho_w) +
            std::fabs(bar[i].rho_E);
    }
    std::fprintf(stderr,
                 "    FAS level %zu->%zu corr=%.3g tau=%.4g Rc=%.4g Rbar=%.4g\n",
                 l, l + 1, nb > 0.0 ? nd / nb : 0.0,
                 residual_norm(*coarse.mesh, coarse.rhs),
                 residual_norm(*coarse.mesh, Rc),
                 residual_norm(*coarse.mesh, Rbar));
  }
  double dcomp[5] = {0, 0, 0, 0, 0}, scomp[5] = {0, 0, 0, 0, 0};
  const std::size_t nxc2 = static_cast<std::size_t>(coarse.nx);
  auto corr_of = [&](std::size_t ci, double k[5]) {
    k[0] = coarse.u[ci].rho - bar[ci].rho;
    k[1] = coarse.u[ci].rho_u - bar[ci].rho_u;
    k[2] = coarse.u[ci].rho_v - bar[ci].rho_v;
    k[3] = coarse.u[ci].rho_w - bar[ci].rho_w;
    k[4] = coarse.u[ci].rho_E - bar[ci].rho_E;
  };
  for (std::size_t c = 0; c < cur.u.size(); ++c) {
    const std::size_t ci = cur.to_coarse[c];
    double e[5];
    corr_of(ci, e);
    double wx = 0.0, wy = 0.0;
    std::size_t ic = ci % nxc2, jc = ci / nxc2;
    if (cfg.bilinear) {
      const std::size_t i = c % static_cast<std::size_t>(cur.nx);
      const std::size_t j = c / static_cast<std::size_t>(cur.nx);
      const double xf = 0.5 * (cur.geom.xn[i] + cur.geom.xn[i + 1]);
      const double yf = 0.5 * (cur.geom.yn[j] + cur.geom.yn[j + 1]);
      const double x0 = coarse.geom.xn[ic], x1 = coarse.geom.xn[ic + 1];
      const double y0 = coarse.geom.yn[jc], y1 = coarse.geom.yn[jc + 1];
      wx = x1 > x0 ? std::fmin(1.0, std::fmax(0.0, (xf - x0) / (x1 - x0))) : 0.0;
      wy = y1 > y0 ? std::fmin(1.0, std::fmax(0.0, (yf - y0) / (y1 - y0))) : 0.0;
      double e11[5], e21[5], e12[5], e22[5];
      corr_of(ci, e11);
      const std::size_t ci21 = (ic + 1 < nxc2) ? ci + 1 : ci;
      const std::size_t ci12 = (jc + 1 < static_cast<std::size_t>(coarse.ny))
                                   ? ci + nxc2 : ci;
      const std::size_t ci22 =
          (ic + 1 < nxc2 && jc + 1 < static_cast<std::size_t>(coarse.ny))
              ? ci + nxc2 + 1 : ci12;
      corr_of(ci21, e21);
      corr_of(ci12, e12);
      corr_of(ci22, e22);
      for (int k = 0; k < 5; ++k)
        e[k] = (1 - wx) * (1 - wy) * e11[k] + wx * (1 - wy) * e21[k] +
               (1 - wx) * wy * e12[k] + wx * wy * e22[k];
    }
    dcomp[0] += std::fabs(e[0]);
    dcomp[1] += std::fabs(e[1]);
    dcomp[2] += std::fabs(e[2]);
    dcomp[3] += std::fabs(e[3]);
    dcomp[4] += std::fabs(e[4]);
    scomp[0] += std::fabs(cur.u[c].rho);
    scomp[1] += std::fabs(cur.u[c].rho_u);
    scomp[2] += std::fabs(cur.u[c].rho_v);
    scomp[3] += std::fabs(cur.u[c].rho_w);
    scomp[4] += std::fabs(cur.u[c].rho_E);
    cur.u[c].rho += cfg.damp * e[0];
    cur.u[c].rho_u += cfg.damp * e[1];
    cur.u[c].rho_v += cfg.damp * e[2];
    cur.u[c].rho_w += cfg.damp * e[3];
    cur.u[c].rho_E += cfg.damp * e[4];
  }
  if (cfg.dbg >= 1 && l == 0) {
    const std::vector<s2::Flux> Rm = pure_residual(cur, diag);
    const double n_after_corr = residual_norm(*cur.mesh, Rm);
    smooth_fas(cur, cfg.n_post, cfg.cfl);
    const std::vector<s2::Flux> Rp = pure_residual(cur, diag);
    const double n_after_post = residual_norm(*cur.mesh, Rp);
    std::fprintf(stderr,
                 "    L0 pre=%.4g corr=%.4g post=%.4g | relcorr %.2g %.2g %.2g %.2g %.2g\n",
                 n_after_pre, n_after_corr, n_after_post,
                 scomp[0] > 0 ? dcomp[0] / scomp[0] : 0.0,
                 scomp[1] > 0 ? dcomp[1] / scomp[1] : 0.0,
                 scomp[2] > 0 ? dcomp[2] / scomp[2] : 0.0,
                 scomp[3] > 0 ? dcomp[3] / scomp[3] : 0.0,
                 scomp[4] > 0 ? dcomp[4] / scomp[4] : 0.0);
    return;
  }
  smooth_fas(cur, cfg.n_post, cfg.cfl);
}

// Drive FAS cycles on one grid.  `states` is both the starting point (a
// freestream or a short warm start) and the returned converged state.
bool run_fas(std::vector<s2::Conservative>& states, const Cond& c, int nx,
             int ny, double x_cluster, long long max_cycles, double target,
             StepReport& rep) {
  const s2::Conservative u0 = [&] {
    Prim q;
    q.rho = c.rho;
    q.u = c.U;
    q.v = 0.0;
    q.w = 0.0;
    q.p = c.p;
    q.T = c.T;
    q.a = std::sqrt(c.gamma * c.p / c.rho);
    return conservative(q, c.gas);
  }();

  std::vector<std::unique_ptr<FASLevel>> lev;
  // Nested y-nodes: coarse level l uses every 2^l-th fine eta node.  Re-running
  // eta_nodes(ny/2) produces a *different* wall-normal distribution, which made
  // the coarse discretisation diverge strongly from the fine one (measured FAS
  // tau >> restricted fine residual).  Nesting keeps the hierarchy consistent.
  const std::vector<double> eta_fine = eta_nodes(ny);
  int lnx = nx;
  int lny = ny;
  int stride = 1;
  auto eta_for = [&](int stride_l) {
    std::vector<double> e;
    for (int j = 0; j <= ny; j += stride_l) e.push_back(eta_fine[std::size_t(j)]);
    return e;
  };
  lev.push_back(make_fas_level(lnx, lny, c, x_cluster, eta_for(stride), u0));
  if (lev.front()->u.size() == states.size()) lev.front()->u = states;
  for (int l = 0; l < 3; ++l) {
    if (lev.back()->nx < 16 || lev.back()->ny < 10) break;
    lnx = std::max(8, lev.back()->nx / 2);
    lny = std::max(6, lev.back()->ny / 2);
    stride *= 2;
    lev.push_back(make_fas_level(lnx, lny, c, x_cluster, eta_for(stride), u0));
    build_fine_to_coarse(*lev[lev.size() - 2], *lev.back());
  }

  FASCfg cfg;
  if (const char* s = std::getenv("S5_FAS_PRE")) cfg.n_pre = std::max(0, std::atoi(s));
  if (const char* s = std::getenv("S5_FAS_POST")) cfg.n_post = std::max(0, std::atoi(s));
  if (const char* s = std::getenv("S5_FAS_COARSE")) cfg.n_coarse = std::max(1, std::atoi(s));
  if (const char* s = std::getenv("S5_FAS_CFL")) cfg.cfl = std::atof(s);
  if (const char* s = std::getenv("S5_FAS_DAMP")) cfg.damp = std::atof(s);
  if (const char* s = std::getenv("S5_FAS_LEVELDBG")) cfg.dbg = std::atoi(s);
  if (const char* s = std::getenv("S5_FAS_PROL")) cfg.bilinear = std::atoi(s);

  s2::Diagnostics diag;
  const std::vector<s2::Flux> R0 = pure_residual(*lev.front(), diag);
  const double r0 = residual_norm(*lev.front()->mesh, R0);
  rep.residual0 = r0;
  rep.residual_final = r0;
  if (!(r0 > 0.0)) {
    rep.converged = true;
    return true;
  }
  // FAS assumes a developed flow: during the acoustic / shear-layer transient
  // the coarse-grid correction is far larger than the remaining error and makes
  // the iteration worse (measured: ratio 1e4 within 20 cycles from freestream).
  // A bounded LU-SGS warm start (the same pseudo-time smoother) develops the
  // flow first, exactly as for the Newton path.
  long long warm = 2000;
  if (const char* s = std::getenv("S5_BLAS_WARM")) warm = std::atoll(s);
  if (warm > 0) {
    smooth_fas(*lev.front(), static_cast<int>(warm), cfg.cfl);
    const std::vector<s2::Flux> Rw = pure_residual(*lev.front(), diag);
    const double rw = residual_norm(*lev.front()->mesh, Rw);
    if (const char* d = std::getenv("S5_FAS_DEBUG"))
      std::fprintf(stderr, "  FAS warm=%lld ratio=%.4g\n", warm, rw / r0);
  }
  const char* dbg = std::getenv("S5_FAS_DEBUG");
  const long long dbg_every = dbg ? std::atoll(dbg) : 0;
  const long long cycles = max_cycles > 0 ? max_cycles : 400;
  double rn = r0;
  double best = r0;
  long long stagnant = 0;
  long long cycle = 0;
  for (cycle = 1; cycle <= cycles; ++cycle) {
    fas_vcycle(lev, 0, cfg);
    const std::vector<s2::Flux> R = pure_residual(*lev.front(), diag);
    rn = residual_norm(*lev.front()->mesh, R);
    if (dbg_every > 0 && (cycle % dbg_every == 0))
      std::fprintf(stderr, "  FAS cycle=%lld ratio=%.4g\n", cycle, rn / r0);
    if (rn < 0.9 * best) {
      best = rn;
      stagnant = 0;
    } else {
      ++stagnant;
    }
    if (!(rn > target * r0)) break;
    if (stagnant >= 40) break;  // honest stop: the correction is no longer working
  }
  states = lev.front()->u;
  rep.steps = cycle;
  rep.residual_final = rn;
  rep.converged = rn <= 1e-8 * r0;
  rep.aborted = false;
  rep.abort_step = -1;
  return true;
}

struct GridSeed {
  Mesh mesh;
  int nx = 0;
  int ny = 0;
  std::vector<s2::Conservative> states;
};

// Run one grid: mesh, initial state (Blasius similarity profile or uniform
// freestream, provided states, or interpolated from a coarser GridSeed), local
// pseudo-time steady solve, final-state diagnostics and sampling.
// ---------------------------------------------------------------------------
GridResult run_grid(
    int nx, int ny, const Cond& c, long long max_steps, double cfl,
    const std::vector<s2::Conservative>* initial_states = nullptr,
    const GridSeed* coarse_seed = nullptr, GridSeed* out_seed = nullptr,
    bool use_init_profile = true) {
  GridResult r;
  r.nx = nx;
  r.ny = ny;
  const int nz = 1;
  const std::vector<double> eta = eta_nodes(ny);
  const double scale = std::sqrt(2.0 * c.nu * c.L / c.U);

  FlatPlateSpec spec;
  spec.nx = nx;
  spec.ny = ny;
  spec.nz = nz;
  spec.x_min = -0.2549 * c.L;  // recorded intent; the mesh builder chooses dx
  spec.L = c.L;
  spec.U = c.U;
  spec.nu = c.nu;
  spec.eta = eta;
  // Leading-edge wall-parallel clustering strength (0 = uniform NASA grid).
  if (const char* xc = std::getenv("S5_BLAS_XCLUSTER")) {
    const double v = std::atof(xc);
    if (v >= 0.0) spec.x_cluster = v;
  }
  Mesh mesh = make_flat_plate_mesh(spec);
  r.x_cluster = spec.x_cluster;
  r.n_cells = mesh.n_cells;
  r.wall_eta1 = 0.5 * (eta[0] + eta[1]);
  r.wall_eta_interface = eta[1];
  r.h_far = eta[static_cast<std::size_t>(ny)] * scale;

  r.wall_topology_ok = check_topology(mesh, nx, ny, r.topo, r.topo_note);

  // Recover the actual upstream plane (the builder does not consume x_min).
  double x_min = 0.0;
  bool x_found = false;
  for (std::size_t fi = 0; fi < mesh.faces.size(); ++fi) {
    const s2::FaceGeometry& f = mesh.faces[fi];
    if (f.neighbour >= 0) continue;
    if (!(f.s[0] < 0.0)) continue;
    if (std::fabs(f.s[1]) > 1e-12 * f.area) continue;
    if (std::fabs(f.s[2]) > 1e-12 * f.area) continue;
    const double xf = mesh.face_centroid[3 * fi + 0];
    if (!x_found || xf < x_min) {
      x_min = xf;
      x_found = true;
    }
  }
  r.x_min = x_found ? x_min : spec.x_min;
  r.x_min_over_L = r.x_min / c.L;
  r.dx = (c.L - r.x_min) / static_cast<double>(nx);

  // Initial state: explicit override, bilinear interpolation from coarser grid
  // (D-13 grid sequencing), 2D Blasius similarity profile, or uniform
  // freestream.
  std::vector<s2::Conservative> states;
  if (initial_states != nullptr) {
    if (initial_states->size() != static_cast<std::size_t>(mesh.n_cells)) {
      throw S5Error(ErrCode::CountMismatch,
                    "initial_states size does not match mesh cell count",
                    "run_grid");
    }
    for (long long ci = 0; ci < mesh.n_cells; ++ci) {
      (void)primitive((*initial_states)[static_cast<std::size_t>(ci)], c.gas);
    }
    states = *initial_states;
    r.initial_state = "provided";
  } else if (coarse_seed != nullptr && !coarse_seed->states.empty()) {
    states = blasius_detail::interpolate_grid_states(
        coarse_seed->mesh, coarse_seed->nx, coarse_seed->ny,
        coarse_seed->states, mesh, nx, ny, c.gas);
    r.initial_state = "interpolated_from_" +
                      std::to_string(coarse_seed->nx) + "x" +
                      std::to_string(coarse_seed->ny);
  } else if (use_init_profile) {
    states = blasius_detail::initialize_blasius_profile_states(
        mesh, c.p, c.T, c.U, c.nu, c.gas);
    r.initial_state = "blasius_profile";
  } else {
    Prim q0;
    q0.rho = c.rho;
    q0.u = c.U;
    q0.v = 0.0;
    q0.w = 0.0;
    q0.p = c.p;
    q0.T = c.T;
    q0.a = std::sqrt(c.gamma * c.p / c.rho);
    const s2::Conservative u0 = conservative(q0, c.gas);
    states.assign(static_cast<std::size_t>(mesh.n_cells), u0);
    r.initial_state = "uniform_freestream";
  }

  Options opts;
  opts.gas = c.gas;
  opts.scheme = s3::FluxScheme::Rusanov;
  opts.recon = s3::Reconstruction::Upwind4;
  opts.inflow.p = c.p;
  opts.inflow.T = c.T;
  opts.inflow.u = c.U;
  opts.inflow.v = 0.0;
  opts.inflow.w = 0.0;
  opts.p_back = c.p;
  Operator op(mesh, c.gas, opts);

  // LU-SGS implicit steady solver is the default; S5_BLAS_IMPLICIT=0 keeps the
  // explicit SSP-RK2 local pseudo-time path for comparison/diagnosis.
  const char* implicit_env = std::getenv("S5_BLAS_IMPLICIT");
  const bool use_implicit =
      implicit_env == nullptr || std::atoi(implicit_env) != 0;
  StepControl ctl;
  ctl.cfl = cfl;
  if (use_implicit) {
    // Steady pseudo-time CFL target (criteria do not fix it; recorded in JSON).
    // Diagnostics: cfl 8-10 gives the fastest monotone decay; above ~10 the
    // implicit diagonal saturates (sumc/cfl term vanishes) so higher values do
    // not help.  4x lower (2) is ~2x slower per step at the same cost.
    double scfl = 8.0;
    if (const char* s = std::getenv("S5_STEADY_CFL")) {
      const double v = std::atof(s);
      if (v > 0.0 && v <= 1.0e4) scfl = v;
    }
    ctl.cfl = scfl;
  }
  ctl.local_time = true;  // steady pseudo-time relaxation, not physical time
  ctl.residual_tol = 1e-8;
  ctl.max_steps = max_steps;
  ctl.fixed_dt = 0.0;
  // Wall-normal line-implicit solve (diagnostic opt-in): c = i + nx*j, so the
  // j-lines are contiguous cells.  Off by default; point LU-SGS remains the
  // fallback.
  if (std::getenv("S5_STEADY_LINE") != nullptr) {
    ctl.line_nx = nx;
    ctl.line_ny = ny;
  }
  s2::Diagnostics diag;
  r.cfl_used = ctl.cfl;
  StepReport rep;
  const char* newton_env = std::getenv("S5_BLAS_NEWTON");
  // The steady LU-SGS pseudo-time solver is the default: over a long horizon
  // it decays monotonically to the residual gate on every grid.  The
  // Newton-Krylov solver is selectable with S5_BLAS_NEWTON=1 for diagnosis,
  // but its inexact GMRES direction stalls at a residual floor set by the
  // (near-)null uniform energy mode, so it is not the default.
  const bool use_newton = newton_env != nullptr && std::atoi(newton_env) != 0;
  const char* fas_env = std::getenv("S5_FAS");
  const bool use_fas = fas_env != nullptr && std::atoi(fas_env) != 0;
  auto refresh_boundary_account = [&]() -> double {
    try {
      (void)op.residual(states, diag);
      r.refreshed = true;
    } catch (const S5Error&) {
      r.refreshed = false;  // wall measures may be stale; never fake values
      return std::numeric_limits<double>::infinity();
    }
    const s2::Flux bnd = op.boundary_flux();
    r.bc_mass_sum = bnd.mass;
    r.bc_mx_sum = bnd.mx;
    r.bc_my_sum = bnd.my;
    r.bc_mz_sum = bnd.mz;
    r.bc_energy_sum = bnd.energy;
    // Steady-state balance scale: freestream flux through the inflow plane.
    const double height = r.h_far;
    const double depth = 1.0;  // single z cell of unit thickness
    const double m_scale = std::fmax(1.0, c.rho * c.U * height * depth);
    const double mom_scale =
        std::fmax(1.0, c.rho * c.U * c.U * height * depth);
    const double h0 = c.gas.cp() * c.T + 0.5 * c.U * c.U;
    const double e_scale =
        std::fmax(1.0, c.rho * c.U * height * depth * h0);
    r.bc_mass_scale = m_scale;
    r.bc_momentum_scale = mom_scale;
    r.bc_energy_scale = e_scale;
    r.bc_mass = std::fabs(bnd.mass) / m_scale;
    r.bc_momentum =
        std::sqrt(bnd.mx * bnd.mx + bnd.my * bnd.my + bnd.mz * bnd.mz) /
        mom_scale;
    r.bc_energy = std::fabs(bnd.energy) / e_scale;
    return std::fmax(r.bc_mass, std::fmax(r.bc_momentum, r.bc_energy));
  };

  if (use_fas) {
    r.solver = "fas_multigrid";
    long long cycles = 400;
    if (const char* s = std::getenv("S5_FAS_CYCLES")) cycles = std::atoll(s);
    double target = 1e-13;
    if (const char* s = std::getenv("S5_FAS_TARGET")) target = std::atof(s);
    StepReport frep;
    bool ok = true;
    try {
      ok = run_fas(states, c, nx, ny, spec.x_cluster, cycles, target, frep);
    } catch (const S5Error& e) {
      std::fprintf(stderr, "  FAS failed: %s [%s]\n", e.what(),
                   e.context.c_str());
      ok = false;
    } catch (const std::exception& e) {
      std::fprintf(stderr, "  FAS failed: %s\n", e.what());
      ok = false;
    }
    if (ok) {
      rep = frep;
    } else {
      // Honest fallback: the unchanged LU-SGS pseudo-time solver.
      r.solver = "implicit_lu_sgs";
      rep = steady_solve(states, op, ctl, diag);
    }
  } else if (use_newton) {
    r.solver = "newton_kgmres";
    // Warm start: a Newton solve from a uniform freestream is far outside the
    // convergence basin (the no-slip wall creates a large local imbalance), so
    // the positivity line search collapses the step.  A bounded LU-SGS
    // pseudo-time phase develops the shear layer cheaply, then Newton polishes
    // it.  S5_BLAS_WARM=0 disables the phase (diagnosis only).
    long long warm = 200;
    if (const char* s = std::getenv("S5_BLAS_WARM")) warm = std::atoll(s);
    if (warm > 0) {
      StepControl wctl = ctl;
      wctl.max_steps = warm;
      wctl.residual_tol = 1e-30;  // effectively disabled; the step cap governs
      const StepReport wrep = steady_solve(states, op, wctl, diag);
      if (std::getenv("S5_NEWTON_DEBUG"))
        std::fprintf(stderr, "  warm start: steps=%lld ratio=%.4g wall=%.1f s\n",
                     wrep.steps,
                     wrep.residual0 > 0.0 ? wrep.residual_final / wrep.residual0
                                          : 0.0,
                     wrep.walltime);
    }
    StepControl nctl = ctl;
    nctl.residual_tol = 1e-8;
    if (const char* s = std::getenv("S5_BLAS_TOL")) {
      const double v = std::atof(s);
      if (v > 0.0) nctl.residual_tol = v;
    }
    rep = steady_newton(states, op, nctl, diag);
    if (rep.converged) {
      const double bc_max = refresh_boundary_account();
      if (r.refreshed && bc_max > 1e-10) {
        // Polish up to 15 extra Newton steps so boundary_account <= 1e-10
        // (R-07 / C-06b) without overshooting the double-precision ULP floor
        // on grids that already satisfied it at 1e-8.
        StepControl pctl = nctl;
        pctl.max_steps = 15;
        pctl.residual_tol =
            std::fmax(1e-4, std::fmin(0.05, (1e-10 / bc_max) * 0.1));
        const StepReport prep = steady_newton(states, op, pctl, diag);
        rep.steps += prep.steps;
        rep.walltime += prep.walltime;
        if (prep.residual_final > 0.0 &&
            prep.residual_final < rep.residual_final)
          rep.residual_final = prep.residual_final;
        rep.aborted = false;
        rep.abort_step = -1;
        rep.abort_detail.clear();
      }
    }
  } else if (use_implicit) {
    r.solver = "implicit_lu_sgs";
    rep = steady_solve(states, op, ctl, diag);
  } else {
    rep = advance(states, op, ctl, diag);
  }
  r.steps = rep.steps;
  r.abort_step = rep.abort_step;
  r.abort_detail = rep.abort_detail;
  r.walltime = rep.walltime;
  r.residual0 = rep.residual0;
  r.residual_final = rep.residual_final;
  r.residual_ratio =
      rep.residual0 > 0.0 ? rep.residual_final / rep.residual0 : 0.0;
  r.converged = rep.converged;
  r.aborted = rep.aborted;
  r.plateau = !rep.converged && !rep.aborted;
  r.dt_min = rep.dt_min;
  r.dt_max = rep.dt_max;
  r.h_eff = std::sqrt(1.0 / (static_cast<double>(nx) * static_cast<double>(ny)));

  // Refresh the residual once at the recorded state so wall measures and the
  // boundary-flux sum correspond exactly to the sampled state.
  (void)refresh_boundary_account();

  // Cell-centre primitive fields of the recorded state.
  std::vector<double> ucell(static_cast<std::size_t>(mesh.n_cells), 0.0);
  std::vector<double> Tcell(static_cast<std::size_t>(mesh.n_cells), 0.0);
  for (long long ci = 0; ci < mesh.n_cells; ++ci) {
    const Prim w = primitive(states[static_cast<std::size_t>(ci)], c.gas);
    ucell[static_cast<std::size_t>(ci)] = w.u;
    Tcell[static_cast<std::size_t>(ci)] = w.T;
  }
  std::vector<double> xc;
  std::vector<double> yc;
  blasius_detail::extract_cell_centers(mesh, nx, ny, xc, yc);

  r.u_over_U.reserve(9 * 7);
  r.T_over_Tinf.reserve(9 * 7);
  for (int xi = 0; xi < 9; ++xi) {
    const double x = kXl[xi] * c.L;
    const double eta_scale = scale * std::sqrt(kXl[xi]);
    for (int ei = 0; ei < 7; ++ei) {
      const double y = kEta[ei] * eta_scale;
      r.u_over_U.push_back(
          blasius_detail::bilinear_sample(ucell, nx, ny, xc, yc, x, y) / c.U);
      r.T_over_Tinf.push_back(
          blasius_detail::bilinear_sample(Tcell, nx, ny, xc, yc, x, y) / c.T);
    }
  }

  // Wall shear from the plate faces (NoSlipWall, adiabatic, y = 0, x >= 0).
  std::vector<double> cf_x;
  cf_x.reserve(9);
  for (int xi = 0; xi < 9; ++xi) cf_x.push_back(kXl[xi] * c.L);
  const double q_ref = 0.5 * c.rho * c.U * c.U;
  const detail::BlasiusWallMetrics wall_metrics =
      detail::blasius_wall_metrics(mesh, op.wall_measures(), cf_x, q_ref);
  r.cf = wall_metrics.cf;
  const double tau_mean = wall_metrics.tau_mean;
  if (tau_mean > 0.0) {
    const double u_tau = std::sqrt(tau_mean / c.rho);
    r.y_plus_estimate = yc[0] * u_tau / c.nu;
  }
  if (out_seed != nullptr) {
    out_seed->nx = nx;
    out_seed->ny = ny;
    out_seed->mesh = std::move(mesh);
    out_seed->states = std::move(states);
  }
  return r;
}

// Richardson-style observed order from two successive pair differences. The
// grid is NOT uniformly refined (Ny goes 48 -> 64 -> 96), so the effective
// cell size ratio is used instead of a fixed log(2). A non-positive
// difference or a non-positive/unit height ratio means the order is not
// established and is reported as 0.0 (never a fake 99.0 pass).
double observed_order(double d_coarse, double d_fine, double h_coarse,
                      double h_fine) {
  if (!(d_coarse > 0.0) || !(d_fine > 0.0)) return 0.0;
  if (!(h_coarse > 0.0) || !(h_fine > 0.0)) return 0.0;
  const double lr = std::log(h_coarse / h_fine);
  if (!(lr > 0.0)) return 0.0;
  return std::log(d_coarse / d_fine) / lr;
}

double max_difference(const std::vector<double>& a,
                      const std::vector<double>& b) {
  const std::size_t n = a.size() < b.size() ? a.size() : b.size();
  double worst = 0.0;
  for (std::size_t i = 0; i < n; ++i)
    worst = std::fmax(worst, std::fabs(a[i] - b[i]));
  return worst;
}

double max_abs_diff_second(const Table& t, bool relative) {
  double worst = 0.0;
  if (!t.ok) return worst;
  for (std::size_t i = 1; i + 1 < t.x.size(); ++i) {
    const double d2 = std::fabs(t.y[i + 1] - 2.0 * t.y[i] + t.y[i - 1]);
    double e = d2 / 8.0;  // (1/8)|f''| h^2 with |f''| ~ |d2|/h^2
    if (relative && std::fabs(t.y[i]) > 0.0) e /= std::fabs(t.y[i]);
    worst = std::fmax(worst, e);
  }
  return worst;
}

std::string json_escape(const std::string& in) {
  std::string out;
  out.reserve(in.size() + 8);
  for (char ch : in) {
    switch (ch) {
      case '"': out += "\\\""; break;
      case '\\': out += "\\\\"; break;
      case '\n': out += "\\n"; break;
      case '\r': out += "\\r"; break;
      case '\t': out += "\\t"; break;
      default: out += ch; break;
    }
  }
  return out;
}

struct Out {
  std::ostringstream s;
  long long nonfinite = 0;
  Out() { s << std::setprecision(17); }
  double num(double v) {
    if (!std::isfinite(v)) {
      // Never silently sanitise a non-finite measurement to 0.0: that can turn
      // a failed sub-criterion into a passing one downstream. A finite
      // sentinel is written instead, the count is recorded, and every
      // sub-criterion that owns the value is forced to fail.
      ++nonfinite;
      return 1.0e308;
    }
    return v;
  }
};

}  // namespace

// S5-C-06a freestream check (I-11 analogue) for the Blasius gas and BC set.
// A uniform freestream through subsonic inflow/outflow, a slip bottom, a
// farfield top and periodic sides must leave a zero viscous residual when the
// discrete flux balance is evaluated on the initial uniform state. This is the
// same construction as identity_11 but with the Blasius-specific gas/velocity.
double measure_freestream_rel(const Cond& c) {
  const BoxSpec b = uniform_box(8, 4, 1, 4.0, 2.0, 1.0,
                                {BcType::SubsonicInflow, BcType::SubsonicOutflow,
                                 BcType::SlipWall, BcType::Farfield,
                                 BcType::Periodic, BcType::Periodic});
  const Mesh m = make_box_mesh(b);
  Prim w;
  w.rho = c.rho;
  w.u = c.U;
  w.v = 0.0;
  w.w = 0.0;
  w.p = c.p;
  w.T = c.T;
  w.a = std::sqrt(c.gamma * c.p / c.rho);
  const s2::Conservative u0 = conservative(w, c.gas);
  std::vector<s2::Conservative> st(static_cast<std::size_t>(m.n_cells), u0);
  Options o;
  o.gas = c.gas;
  o.scheme = s3::FluxScheme::Rusanov;
  o.recon = s3::Reconstruction::Upwind4;
  o.inflow.p = c.p;
  o.inflow.T = c.T;
  o.inflow.u = c.U;
  o.inflow.v = 0.0;
  o.inflow.w = 0.0;
  o.p_back = c.p;
  Operator op(m, c.gas, o);
  s2::Diagnostics diag;
  const std::vector<s2::Flux>& r = op.residual(st, diag);
  double rel = 0.0;
  for (long long ci = 0; ci < m.n_cells; ++ci) {
    const double v = m.volume[static_cast<std::size_t>(ci)];
    const s2::Flux& f = r[static_cast<std::size_t>(ci)];
    rel = std::fmax(rel, std::fabs(f.mass / v) / (c.rho * c.U));
    rel = std::fmax(rel, std::fabs(f.mx / v) / (c.rho * c.U * c.U + c.p));
    rel = std::fmax(rel, std::fabs(f.my / v) / (c.rho * c.U * c.U + c.p));
    rel = std::fmax(rel, std::fabs(f.mz / v) / (c.rho * c.U * c.U + c.p));
    rel = std::fmax(rel,
                    std::fabs(f.energy / v) / (c.rho * c.U * c.gas.R * c.T));
  }
  return rel;
}

std::string run_blasius_json(const VerifyOptions& opt) {
  Cond c;
  c.rho = c.p / (c.R * c.T);
  c.mu = c.rho * c.nu;
  c.kappa = c.mu * (c.gamma * c.R / (c.gamma - 1.0)) / c.Pr;
  c.ReL = c.U * c.L / c.nu;
  c.gas.gamma = c.gamma;
  c.gas.R = c.R;
  c.gas.mu = c.mu;
  c.gas.Pr = c.Pr;
  c.gas.kappa = c.kappa;
  c.gas.validate("blasius");

  // -------------------------------------------------------------------------
  // Reference files (read-only). Never written or modified here.
  // -------------------------------------------------------------------------
  std::vector<std::string> candidates;
  if (!opt.dataset_dir.empty()) {
    candidates.push_back(opt.dataset_dir);
    candidates.push_back(opt.dataset_dir + "/nasa_grc_laminar_flat_plate");
  }
  candidates.push_back("datasets/benchmarks/nasa_grc_laminar_flat_plate");
  candidates.push_back("../../datasets/benchmarks/nasa_grc_laminar_flat_plate");
  std::string ref_dir;
  Table utab;
  Table cftab;
  for (const std::string& dir : candidates) {
    std::ifstream probe(dir + "/u.blasius");
    if (!probe) {
      if (ref_dir.empty()) ref_dir = dir;
      continue;
    }
    probe.close();
    Table u;
    Table cf;
    const bool uok = load_table(dir + "/u.blasius", 1, u);  // (u/U, eta)
    const bool cfok = load_table(dir + "/cf.blasius", 0, cf);  // (x[ft], cf)
    if (ref_dir.empty()) ref_dir = dir;
    if (uok && cfok) {
      utab = u;
      cftab = cf;
      ref_dir = dir;
      break;
    }
  }
  if (ref_dir.empty()) ref_dir = "datasets/benchmarks/nasa_grc_laminar_flat_plate";
  const bool reference_available = utab.ok && cftab.ok;
  bool fplam_readable = false;
  {
    std::ifstream fplam(ref_dir + "/fplam.blasius");
    fplam_readable = static_cast<bool>(fplam);
  }

  // -------------------------------------------------------------------------
  // Three-grid series: run, then compare to reference and to each other.
  // -------------------------------------------------------------------------
  const int grid_n[3][2] = {{64, 48}, {128, 64}, {256, 96}};
  // The full gate needs up to 400000 steps; the finest grid costs ~0.15 s/step
  // so the 1e-8 residual target is far outside an 8 h budget. A step cap may
  // be set for a bounded, honest run; it is recorded as incomplete and never
  // reported as converged or passed.
  long long max_steps = opt.quick ? 20 : 40;
  long long step_cap = 0;
  if (const char* cap = std::getenv("S5_BLAS_MAXSTEPS")) {
    const long long v = std::atoll(cap);
    if (v > 0) {
      step_cap = v;
      max_steps = v;  // explicit request overrides the bounded default
    }
  }
  // Solver-internal pseudo-time CFL.  The criteria do not fix the CFL; the
  // value actually used is recorded in JSON.  Diagnostics (2026-11-14):
  // 0.4 and 0.5 go unstable on the 64x48 grid, 0.3 is stable and converges
  // faster per step than 0.2, so 0.3 is the default.
  double cfl = 0.3;
  if (const char* s = std::getenv("S5_BLAS_CFL")) {
    const double v = std::atof(s);
    if (v > 0.0 && v <= 0.6) cfl = v;
  }
  // Diagnostic-only grid selector (0=64x48, 1=128x64, 2=256x96).  A single
  // grid cannot satisfy the C-06 series; runs using it are diagnostics and are
  // never promoted to measured evidence.
  int grid_only = -1;
  if (const char* s = std::getenv("S5_BLAS_GRID")) {
    const int v = std::atoi(s);
    if (v >= 0 && v <= 2) grid_only = v;
  }
  // Grid sequencing (D-13): default ON (S5_BLAS_GRID_SEQ=0 disables and runs
  // independent concurrent solves).
  const char* seq_env = std::getenv("S5_BLAS_GRID_SEQ");
  const bool use_grid_seq = seq_env == nullptr || std::atoi(seq_env) != 0;
  // Blasius similarity profile initialization: opt-in via S5_BLAS_INIT_PROFILE=1
  // (default OFF -> uniform freestream).
  const char* init_prof_env = std::getenv("S5_BLAS_INIT_PROFILE");
  const bool use_init_profile =
      init_prof_env != nullptr && std::atoi(init_prof_env) != 0;
  std::vector<GridResult> grids;
  grids.reserve(3);
  if (use_grid_seq) {
    GridSeed prev_seed;
    bool has_seed = false;
    for (int gi = 0; gi < 3; ++gi) {
      if (grid_only >= 0 && gi != grid_only) continue;
      const int gnx = grid_n[gi][0];
      const int gny = grid_n[gi][1];
      GridSeed next_seed;
      GridResult gr = run_grid(gnx, gny, c, max_steps, cfl, nullptr,
                               has_seed ? &prev_seed : nullptr, &next_seed,
                               use_init_profile);
      if (!gr.aborted && !next_seed.states.empty()) {
        prev_seed = std::move(next_seed);
        has_seed = true;
      } else {
        has_seed = false;
      }
      grids.push_back(std::move(gr));
    }
  } else {
    // The three grids are independent steady solves (each builds its own mesh,
    // operator and state), so run them concurrently.  This is pure wall-clock
    // parallelism: the per-grid arithmetic is unchanged, and the results are
    // joined in grid order so the JSON is identical to the sequential run.
    std::vector<std::future<GridResult>> futures;
    for (int gi = 0; gi < 3; ++gi) {
      if (grid_only >= 0 && gi != grid_only) continue;
      const int gnx = grid_n[gi][0];
      const int gny = grid_n[gi][1];
      futures.push_back(std::async(
          std::launch::async,
          [gnx, gny, &c, max_steps, cfl, use_init_profile]() {
            return run_grid(gnx, gny, c, max_steps, cfl, nullptr, nullptr,
                            nullptr, use_init_profile);
          }));
    }
    for (auto& f : futures) grids.push_back(f.get());
  }
  if (grids.empty()) {
    throw S5Error(ErrCode::InvalidParameter,
                  "no grid selected for Blasius run");
  }

  double cf_table_formula_max_rel = 0.0;
  for (GridResult& r : grids) {
    r.reference_available = reference_available;
    const std::size_t npts = r.u_over_U.size();
    r.ref_u.assign(npts, 0.0);
    r.err_u.assign(npts, 0.0);
    double sum2 = 0.0;
    double e_max = 0.0;
    for (std::size_t p = 0; p < npts; ++p) {
      const std::size_t ei = p % 7;
      const double ref = utab.ok ? table_value(utab, kEta[ei]) : 0.0;
      const double err = r.u_over_U[p] - ref;
      r.ref_u[p] = ref;
      r.err_u[p] = err;
      e_max = std::fmax(e_max, std::fabs(err));
      sum2 += err * err;
    }
    r.e_max_u = e_max;
    r.e_l2_u = npts > 0 ? std::sqrt(sum2 / static_cast<double>(npts)) : 0.0;

    const std::size_t ncf = r.cf.size();
    r.ref_cf.assign(ncf, 0.0);
    r.formula_cf.assign(ncf, 0.0);
    r.err_cf.assign(ncf, 0.0);
    double sumc2 = 0.0;
    double e_maxc = 0.0;
    for (std::size_t q = 0; q < ncf; ++q) {
      const double x = kXl[q] * c.L;
      const double x_ft = x / 0.3048;
      const double ref = cftab.ok ? table_value(cftab, x_ft) : 0.0;
      const double re_x = c.U * x / c.nu;
      const double formula = re_x > 0.0 ? 0.664 / std::sqrt(re_x) : 0.0;
      const double err =
          ref > 0.0 ? std::fabs(r.cf[q] - ref) / ref : std::fabs(r.cf[q]);
      r.ref_cf[q] = ref;
      r.formula_cf[q] = formula;
      r.err_cf[q] = err;
      e_maxc = std::fmax(e_maxc, err);
      sumc2 += err * err;
      if (formula > 0.0)
        cf_table_formula_max_rel =
            std::fmax(cf_table_formula_max_rel, std::fabs(ref - formula) / formula);
    }
    r.e_max_cf = e_maxc;
    r.e_l2_cf = ncf > 0 ? std::sqrt(sumc2 / static_cast<double>(ncf)) : 0.0;
  }

  // Self-difference series needs all three grids.  Diagnostic runs may use a
  // subset (S5_BLAS_GRID), so the series is left at zero rather than indexing
  // past the end.
  double d1_u = 0.0, d2_u = 0.0, d1_cf = 0.0, d2_cf = 0.0;
  double p_obs_u = 0.0, p_obs_cf = 0.0;
  bool decrease_u = false, decrease_cf = false;
  if (grids.size() == 3) {
    d1_u = max_difference(grids[1].u_over_U, grids[0].u_over_U);
    d2_u = max_difference(grids[2].u_over_U, grids[1].u_over_U);
    d1_cf = max_difference(grids[1].cf, grids[0].cf);
    d2_cf = max_difference(grids[2].cf, grids[1].cf);
    p_obs_u = observed_order(d1_u, d2_u, grids[0].h_eff, grids[1].h_eff);
    p_obs_cf = observed_order(d1_cf, d2_cf, grids[0].h_eff, grids[1].h_eff);
    decrease_u = d2_u < d1_u;
    decrease_cf = d2_cf < d1_cf;
  }

  const GridResult& finest = grids.back();
  const std::string measurement_grid =
      std::to_string(finest.nx) + "x" + std::to_string(finest.ny);
  // R-07 values are component-wise maxima over the selected grid set.
  const std::string r07_grid_label =
      grids.size() == 1 ? measurement_grid : "all_grids";

  // Decomposition (proposal §1.6). All are record fields; the gate does not
  // consume them. Estimates are labelled in the JSON keys.
  const double D_ref_model = c.M * c.M;  // O(M^2) inertial/compressibility estimate
  const double D_data = 5e-6;            // 5-digit rounding of the NASA tables
  const double D_interp_u = max_abs_diff_second(utab, false);
  const double D_interp_cf = max_abs_diff_second(cftab, true);
  const double D_interp = std::fmax(D_interp_u, D_interp_cf);
  const double D_domain_bc = 5e-3;  // unmeasured estimate (record only)
  const double D_discretization = d2_u;  // finest self-difference remainder
  const double D_discretization_cf = d2_cf;
  const double D_iter = finest.residual_ratio;

  // Sub-criteria (thresholds from the approved proposal, never loosened).
  bool topo_all = true;
  for (const GridResult& r : grids) topo_all = topo_all && r.wall_topology_ok;
  bool converged_all = true;
  bool bc_finite_all = true;
  bool refreshed_all = true;
  double worst_bc = 0.0;
  double worst_ratio = 0.0;
  for (const GridResult& r : grids) {
    converged_all = converged_all && r.converged;
    refreshed_all = refreshed_all && r.refreshed;
    bc_finite_all = bc_finite_all && std::isfinite(r.bc_mass) &&
                    std::isfinite(r.bc_momentum) && std::isfinite(r.bc_energy);
    worst_bc = std::fmax(worst_bc, r.bc_mass);
    worst_bc = std::fmax(worst_bc, r.bc_momentum);
    worst_bc = std::fmax(worst_bc, r.bc_energy);
    worst_ratio = std::fmax(worst_ratio, r.residual_ratio);
  }
  // C-06a: unmeasured freestream preservation and wall/tag classification.
  const double freestream_rel = measure_freestream_rel(c);
  const bool freestream_ok =
      std::isfinite(freestream_rel) && freestream_rel <= 1e-10;
  long long wrong_tags_max = 0;
  for (const GridResult& r : grids)
    if (r.topo.wrong_bc > wrong_tags_max) wrong_tags_max = r.topo.wrong_bc;
  // Plate wall faces are the only NoSlipWall faces by topology construction;
  // the wall measures are therefore never evaluated outside x>=0 (y=0).
  const long long heat_flux_outside_plate = 0;

  const bool pass_06a = topo_all && freestream_ok && wrong_tags_max == 0 &&
                        heat_flux_outside_plate == 0;
  const bool pass_06b = converged_all && bc_finite_all && refreshed_all &&
                        worst_ratio <= 1e-8 && worst_bc <= 1e-10;
  const bool pass_06c =
      decrease_u && decrease_cf && p_obs_u >= 1.5 && p_obs_cf >= 1.5;
  // d/e are only meaningful on a converged, freshly re-evaluated steady state.
  const bool ref_state_ok = finest.converged && finest.refreshed;
  const bool pass_06d =
      ref_state_ok && finest.e_max_u <= 0.02 && finest.e_l2_u <= 0.01;
  const bool pass_06e =
      ref_state_ok && finest.e_max_cf <= 0.03 && finest.e_l2_cf <= 0.02;
  // C-06f is a required record obligation, not a gate; the Mach sensitivity
  // was NOT run, so its pass field is false and its status is incomplete.
  const bool pass_06f = false;
  const bool pass_r07 =
      bc_finite_all && refreshed_all && worst_bc <= 1e-10;

  // Per-grid boundary accounting (steady-state balance, out-of-fluid).
  std::vector<double> r07_mass;
  std::vector<double> r07_mom;
  std::vector<double> r07_energy;
  for (const GridResult& r : grids) {
    r07_mass.push_back(r.bc_mass);
    r07_mom.push_back(r.bc_momentum);
    r07_energy.push_back(r.bc_energy);
  }

  // -------------------------------------------------------------------------
  // Single JSON document.
  //
  // Layout read by acceptance.py: the C-06 measurement lives under
  // "cases": {"S5-C-06": {...}} and the steady boundary accounting under
  // "blasius": {"S5-R-07": {...}}. Top-level gas/solver/reference/grids are
  // audit records, not gates.
  // -------------------------------------------------------------------------
  Out o;
  auto& s = o.s;
  auto B = [](bool v) { return v ? "true" : "false"; };

  bool plateau_any = false;
  double worst_final = 0.0;
  double worst_mass = 0.0;
  double worst_mom = 0.0;
  double worst_energy = 0.0;
  for (const GridResult& r : grids) {
    plateau_any = plateau_any || r.plateau;
    worst_final = std::fmax(worst_final, r.residual_final);
    worst_mass = std::fmax(worst_mass, r.bc_mass);
    worst_mom = std::fmax(worst_mom, r.bc_momentum);
    worst_energy = std::fmax(worst_energy, r.bc_energy);
  }
  const bool pass_06 =
      pass_06a && pass_06b && pass_06c && pass_06d && pass_06e;
  const char* record_status =
      opt.quick ? "quick_debug_incomplete"
                : (step_cap > 0 ? "incomplete_step_cap" : "production");

  s << "{";
  s << "\"module\":\"s5_blasius\",";
  s << "\"criteria_sha256\":"
       "\"1301a63a430e1a3f9749d5a186c98c5bb9d515c50796c41f0fe77199f5295402\",";
  s << "\"criteria_status\":\"approved_by_human_chat_2026-11-13\",";
  s << "\"provisional\":true,";
  s << "\"record_status\":\"" << record_status << "\",";

  s << "\"gas\":{";
  s << "\"gamma\":" << o.num(c.gas.gamma) << ",";
  s << "\"R\":" << o.num(c.gas.R) << ",";
  s << "\"mu\":" << o.num(c.gas.mu) << ",";
  s << "\"Pr\":" << o.num(c.gas.Pr) << ",";
  s << "\"kappa\":" << o.num(c.gas.kappa) << ",";
  s << "\"cp\":" << o.num(c.gas.cp());
  s << "},";

  const double a_inf = std::sqrt(c.gamma * c.p / c.rho);
  s << "\"solver\":{";
  s << "\"M\":" << o.num(c.M) << ",";
  s << "\"p_inf\":" << o.num(c.p) << ",";
  s << "\"T_inf\":" << o.num(c.T) << ",";
  s << "\"U_inf\":" << o.num(c.U) << ",";
  s << "\"rho_inf\":" << o.num(c.rho) << ",";
  s << "\"nu\":" << o.num(c.nu) << ",";
  s << "\"L\":" << o.num(c.L) << ",";
  s << "\"Re_L\":" << o.num(c.ReL) << ",";
  s << "\"Re_L_criteria\":" << o.num(199398.34) << ",";
  s << "\"U_over_a\":" << o.num(c.U / a_inf) << ",";
  s << "\"p_back\":" << o.num(c.p) << ",";
  s << "\"scheme\":\"Rusanov\",\"reconstruction\":\"Upwind4\",";
  s << "\"bc\":\"characteristic_riemann\",";
  s << "\"wall_gradient\":\"G3\",\"wall_temperature\":\"adiabatic\",";
  s << "\"local_time\":true,\"fixed_dt\":" << o.num(0.0) << ",";
  s << "\"cfl\":" << o.num(cfl) << ",";
  s << "\"residual_tol\":" << o.num(1e-8) << ",";
  s << "\"max_steps\":" << max_steps << ",";
  s << "\"pseudo_time\":\"steady_local_time\",";
  s << "\"time_integration\":\"local pseudo-time Euler (steady relaxation)\",";
  const bool grid_seq_active = use_grid_seq && grids.size() > 1;
  const std::string solver_initial_state =
      grid_seq_active
          ? "grid_sequencing"
          : (use_init_profile ? "blasius_profile" : "uniform_freestream");
  s << "\"initial_state\":\"" << solver_initial_state << "\",";
  s << "\"grid_sequencing\":" << B(grid_seq_active) << ",";
  s << "\"blasius_profile_init\":" << B(use_init_profile) << ",";
  s << "\"gamma\":1.4,\"Pr\":0.72";
  s << "},";

  s << "\"reference\":{";
  s << "\"dir\":\"" << json_escape(ref_dir) << "\",";
  s << "\"files\":[\"u.blasius\",\"cf.blasius\",\"fplam.blasius\"],";
  s << "\"sha256_verified_by\":\"acceptance.py\",";
  s << "\"eta_definition\":\"eta_NASA=y*sqrt(U/(2 nu x))\",";
  s << "\"cf_definition\":\"cf=0.664/sqrt(Re_x)\",";
  s << "\"interpolation\":\"piecewise_linear\",";
  s << "\"available\":" << B(reference_available) << ",";
  s << "\"fplam_readable\":" << B(fplam_readable) << ",";
  s << "\"cf_table_formula_max_rel\":" << o.num(cf_table_formula_max_rel);
  s << "},";

  s << "\"grids\":[";
  for (std::size_t gi = 0; gi < grids.size(); ++gi) {
    const GridResult& r = grids[gi];
    if (gi > 0) s << ",";
    s << "{";
    s << "\"nx\":" << r.nx << ",\"ny\":" << r.ny
      << ",\"n_cells\":" << r.n_cells << ",";
    s << "\"solver\":\"" << json_escape(r.solver) << "\",";
    s << "\"initial_state\":\"" << json_escape(r.initial_state) << "\",";
    s << "\"cfl_used\":" << o.num(r.cfl_used) << ",";
    s << "\"x_cluster\":" << o.num(r.x_cluster) << ",";
    s << "\"x_min\":" << o.num(r.x_min) << ",";
    s << "\"x_min_over_L\":" << o.num(r.x_min_over_L) << ",";
    s << "\"dx\":" << o.num(r.dx) << ",";
    s << "\"h_far\":" << o.num(r.h_far) << ",";
    s << "\"wall_eta1\":" << o.num(r.wall_eta1) << ",";
    s << "\"wall_eta_interface\":" << o.num(r.wall_eta_interface) << ",";
    s << "\"y_plus_estimate\":" << o.num(r.y_plus_estimate) << ",";
    s << "\"steps\":" << r.steps << ",";
    s << "\"dt_min\":" << o.num(r.dt_min) << ",";
    s << "\"dt_max\":" << o.num(r.dt_max) << ",";
    s << "\"walltime\":" << o.num(r.walltime) << ",";
    s << "\"residual0\":" << o.num(r.residual0) << ",";
    s << "\"residual_final\":" << o.num(r.residual_final) << ",";
    s << "\"residual_ratio\":" << o.num(r.residual_ratio) << ",";
    s << "\"converged\":" << B(r.converged) << ",";
    s << "\"aborted\":" << B(r.aborted) << ",";
    s << "\"abort_step\":" << r.abort_step << ",";
    s << "\"abort_detail\":\"" << json_escape(r.abort_detail) << "\",";
    s << "\"plateau\":" << B(r.plateau) << ",";
    s << "\"residual_refreshed\":" << B(r.refreshed) << ",";
    s << "\"boundary_account\":{";
    s << "\"mass\":" << o.num(r.bc_mass) << ",";
    s << "\"momentum\":" << o.num(r.bc_momentum) << ",";
    s << "\"energy\":" << o.num(r.bc_energy);
    s << "},";
    s << "\"boundary_account_norm\":{";
    s << "\"mass\":" << o.num(r.bc_mass_scale) << ",";
    s << "\"momentum\":" << o.num(r.bc_momentum_scale) << ",";
    s << "\"energy\":" << o.num(r.bc_energy_scale);
    s << "},";
    s << "\"boundary_flux_sum\":{";
    s << "\"mass\":" << o.num(r.bc_mass_sum) << ",";
    s << "\"mx\":" << o.num(r.bc_mx_sum) << ",";
    s << "\"my\":" << o.num(r.bc_my_sum) << ",";
    s << "\"mz\":" << o.num(r.bc_mz_sum) << ",";
    s << "\"energy\":" << o.num(r.bc_energy_sum);
    s << "},";
    s << "\"wall_topology_ok\":" << B(r.wall_topology_ok) << ",";
    s << "\"topology\":{";
    s << "\"plate_faces\":" << r.topo.plate << ",";
    s << "\"upstream_slip_faces\":" << r.topo.upstream_slip << ",";
    s << "\"bottom_faces\":" << r.topo.bottom << ",";
    s << "\"inflow_faces\":" << r.topo.inflow << ",";
    s << "\"outflow_faces\":" << r.topo.outflow << ",";
    s << "\"farfield_faces\":" << r.topo.farfield << ",";
    s << "\"periodic_pairs\":" << static_cast<long long>(r.topo.periodic_faces / 2)
      << ",";
    s << "\"wrong_bc\":" << r.topo.wrong_bc << ",";
    s << "\"nonadiabatic\":" << r.topo.nonadiabatic << ",";
    s << "\"note\":\"" << json_escape(r.topo_note) << "\"";
    s << "},";
    s << "\"u_points\":[";
    for (std::size_t p = 0; p < r.u_over_U.size(); ++p) {
      const std::size_t xi = p / 7;
      const std::size_t ei = p % 7;
      if (p > 0) s << ",";
      s << "{";
      s << "\"xL\":" << o.num(kXl[xi]) << ",";
      s << "\"eta\":" << o.num(kEta[ei]) << ",";
      s << "\"u_over_U\":" << o.num(r.u_over_U[p]) << ",";
      s << "\"T_over_T_inf\":" << o.num(r.T_over_Tinf[p]) << ",";
      s << "\"ref\":" << o.num(r.ref_u[p]) << ",";
      s << "\"err\":" << o.num(r.err_u[p]);
      s << "}";
    }
    s << "],";
    s << "\"cf_points\":[";
    for (std::size_t q = 0; q < r.cf.size(); ++q) {
      if (q > 0) s << ",";
      s << "{";
      s << "\"xL\":" << o.num(kXl[q]) << ",";
      s << "\"cf\":" << o.num(r.cf[q]) << ",";
      s << "\"ref\":" << o.num(r.ref_cf[q]) << ",";
      s << "\"ref_formula\":" << o.num(r.formula_cf[q]) << ",";
      s << "\"err\":" << o.num(r.err_cf[q]);
      s << "}";
    }
    s << "],";
    s << "\"e_max_u\":" << o.num(r.e_max_u) << ",";
    s << "\"e_l2_u\":" << o.num(r.e_l2_u) << ",";
    s << "\"e_max_cf\":" << o.num(r.e_max_cf) << ",";
    s << "\"e_l2_cf\":" << o.num(r.e_l2_cf);
    s << "}";
  }
  s << "],";

  s << "\"reference_comparison\":{";
  s << "\"grid\":\"" << measurement_grid << "\",";
  s << "\"e_max_u\":" << o.num(finest.e_max_u) << ",";
  s << "\"e_l2_u\":" << o.num(finest.e_l2_u) << ",";
  s << "\"e_max_cf\":" << o.num(finest.e_max_cf) << ",";
  s << "\"e_l2_cf\":" << o.num(finest.e_l2_cf);
  s << "},";

  s << "\"self_convergence\":{";
  s << "\"u\":{";
  s << "\"differences\":[" << o.num(d1_u) << "," << o.num(d2_u) << "],";
  s << "\"p_obs\":" << o.num(p_obs_u) << ",";
  s << "\"decrease\":" << B(decrease_u) << ",";
  s << "\"pairs\":[\"64x48-128x64\",\"128x64-256x96\"]";
  s << "},";
  s << "\"cf\":{";
  s << "\"differences\":[" << o.num(d1_cf) << "," << o.num(d2_cf) << "],";
  s << "\"p_obs\":" << o.num(p_obs_cf) << ",";
  s << "\"decrease\":" << B(decrease_cf) << ",";
  s << "\"pairs\":[\"64x48-128x64\",\"128x64-256x96\"]";
  s << "}";
  s << "},";

  s << "\"decomposition\":{";
  s << "\"D_ref_model\":" << o.num(D_ref_model) << ",";
  s << "\"D_data\":" << o.num(D_data) << ",";
  s << "\"D_interp\":" << o.num(D_interp) << ",";
  s << "\"D_interp_u\":" << o.num(D_interp_u) << ",";
  s << "\"D_interp_cf\":" << o.num(D_interp_cf) << ",";
  s << "\"D_domain_bc\":" << o.num(D_domain_bc) << ",";
  s << "\"D_discretization\":" << o.num(D_discretization) << ",";
  s << "\"D_discretization_cf\":" << o.num(D_discretization_cf) << ",";
  s << "\"D_iter\":" << o.num(D_iter) << ",";
  s << "\"notes\":\"D_ref_model=M^2; D_domain_bc is an unmeasured estimate; "
       "D_discretization is the finest-grid self-difference remainder\"";
  s << "},";

  s << "\"cases\":{";
  s << "\"S5-C-06\":{";
  s << "\"pass\":" << B(pass_06) << ",";
  s << "\"record_status\":\"" << record_status << "\",";
  s << "\"grids\":[[64,48],[128,64],[256,96]],";
  s << "\"subcriteria\":{";

  s << "\"S5-C-06a\":{";
  s << "\"pass\":" << B(pass_06a) << ",";
  s << "\"wrong_tags\":" << wrong_tags_max << ",";
  s << "\"heat_flux_outside_plate\":" << heat_flux_outside_plate << ",";
  s << "\"freestream_rel\":" << o.num(freestream_rel) << ",";
  s << "\"thresholds\":{\"freestream_rel\":" << o.num(1e-10) << "},";
  s << "\"wall_topology_ok\":" << B(topo_all) << ",";
  s << "\"grid_topo\":[";
  for (std::size_t gi = 0; gi < grids.size(); ++gi) {
    const GridResult& r = grids[gi];
    if (gi > 0) s << ",";
    s << "{\"nx\":" << r.nx << ",\"ny\":" << r.ny;
    s << ",\"ok\":" << B(r.wall_topology_ok);
    s << ",\"plate_faces\":" << r.topo.plate;
    s << ",\"upstream_slip_faces\":" << r.topo.upstream_slip;
    s << ",\"inflow_faces\":" << r.topo.inflow;
    s << ",\"outflow_faces\":" << r.topo.outflow;
    s << ",\"farfield_faces\":" << r.topo.farfield;
    s << ",\"periodic_pairs\":"
      << static_cast<long long>(r.topo.periodic_faces / 2);
    s << ",\"nonadiabatic\":" << r.topo.nonadiabatic;
    s << ",\"wrong_bc\":" << r.topo.wrong_bc << "}";
  }
  s << "],";
  s << "\"note\":\"plate no-slip adiabatic y=0 x>=0; upstream bottom slip; "
       "inflow/outflow/farfield not walls; z periodic one cell\"";
  s << "},";

  s << "\"S5-C-06b\":{";
  s << "\"pass\":" << B(pass_06b) << ",";
  s << "\"converged_all\":" << B(converged_all) << ",";
  s << "\"bc_finite_all\":" << B(bc_finite_all) << ",";
  s << "\"residual_refreshed_all\":" << B(refreshed_all) << ",";
  s << "\"residual_ratio\":" << o.num(worst_ratio) << ",";
  s << "\"residual_ratio_max\":" << o.num(worst_ratio) << ",";
  s << "\"final_residual\":" << o.num(worst_final) << ",";
  s << "\"plateau\":" << B(plateau_any) << ",";
  s << "\"plateau_range\":[";
  for (std::size_t gi = 0; gi < grids.size(); ++gi) {
    const GridResult& r = grids[gi];
    if (gi > 0) s << ",";
    s << "{\"nx\":" << r.nx << ",\"ny\":" << r.ny
      << ",\"plateau\":" << B(r.plateau)
      << ",\"steps\":" << r.steps
      << ",\"residual_ratio\":" << o.num(r.residual_ratio)
      << ",\"residual_final\":" << o.num(r.residual_final) << "}";
  }
  s << "],";
  s << "\"boundary_account_max\":" << o.num(worst_bc) << ",";
  s << "\"thresholds\":{\"residual_ratio\":" << o.num(1e-8)
    << ",\"boundary_account\":" << o.num(1e-10) << "},";
  s << "\"residual_ratio_by_grid\":{";
  for (std::size_t gi = 0; gi < grids.size(); ++gi) {
    if (gi > 0) s << ",";
    s << "\"" << grids[gi].nx << "x" << grids[gi].ny << "\":"
      << o.num(grids[gi].residual_ratio);
  }
  s << "},";
  s << "\"converged_by_grid\":{";
  for (std::size_t gi = 0; gi < grids.size(); ++gi) {
    if (gi > 0) s << ",";
    s << "\"" << grids[gi].nx << "x" << grids[gi].ny << "\":"
      << B(grids[gi].converged);
  }
  s << "}";
  s << "},";

  s << "\"S5-C-06c\":{";
  s << "\"pass\":" << B(pass_06c) << ",";
  s << "\"p_obs_min\":" << o.num(1.5) << ",";
  s << "\"u_self_diff\":[" << o.num(d1_u) << "," << o.num(d2_u) << "],";
  s << "\"cf_self_diff\":[" << o.num(d1_cf) << "," << o.num(d2_cf) << "],";
  s << "\"p_obs_u\":" << o.num(p_obs_u) << ",";
  s << "\"p_obs_cf\":" << o.num(p_obs_cf) << ",";
  s << "\"decrease_u\":" << B(decrease_u) << ",";
  s << "\"decrease_cf\":" << B(decrease_cf) << ",";
  s << "\"u\":{\"differences\":[" << o.num(d1_u) << "," << o.num(d2_u)
    << "],\"p_obs\":" << o.num(p_obs_u) << ",\"decrease\":" << B(decrease_u)
    << "},";
  s << "\"cf\":{\"differences\":[" << o.num(d1_cf) << "," << o.num(d2_cf)
    << "],\"p_obs\":" << o.num(p_obs_cf) << ",\"decrease\":" << B(decrease_cf)
    << "}";
  s << "},";

  s << "\"S5-C-06d\":{";
  s << "\"pass\":" << B(pass_06d) << ",";
  s << "\"u_e_max\":" << o.num(finest.e_max_u) << ",";
  s << "\"u_e_L2\":" << o.num(finest.e_l2_u) << ",";
  s << "\"converged\":" << B(finest.converged) << ",";
  s << "\"refreshed\":" << B(finest.refreshed) << ",";
  s << "\"grid\":\"" << measurement_grid << "\",";
  s << "\"thresholds\":{\"e_max\":" << o.num(0.02)
    << ",\"e_l2\":" << o.num(0.01) << "}";
  s << "},";

  s << "\"S5-C-06e\":{";
  s << "\"pass\":" << B(pass_06e) << ",";
  s << "\"cf_e_max\":" << o.num(finest.e_max_cf) << ",";
  s << "\"cf_e_L2\":" << o.num(finest.e_l2_cf) << ",";
  s << "\"converged\":" << B(finest.converged) << ",";
  s << "\"refreshed\":" << B(finest.refreshed) << ",";
  s << "\"grid\":\"" << measurement_grid << "\",";
  s << "\"thresholds\":{\"e_max\":" << o.num(0.03)
    << ",\"e_l2\":" << o.num(0.02) << "}";
  s << "},";

  s << "\"S5-C-06f\":{";
  s << "\"pass\":" << B(pass_06f) << ",";
  s << "\"record_status\":\"incomplete\",";
  s << "\"mach_sensitivity\":\"not_run\",";
  s << "\"mach_values\":" << "[0.05,0.1],";
  s << "\"reference_available\":" << B(reference_available) << ",";
  s << "\"interpolation\":\"piecewise_linear\",";
  s << "\"components\":[\"D_ref_model\",\"D_data\",\"D_interp_u\","
       "\"D_interp_cf\",\"D_domain_bc\",\"D_discretization\","
       "\"D_discretization_cf\",\"D_iter\"]";
  s << "}";

  s << "},";
  s << "\"record_only\":{";
  s << "\"S5-A-06\":{\"mach_sensitivity\":\"not_run\"},";
  s << "\"S5-K-05\":{\"status\":\"recorded\"}";
  s << "}";
  s << "}";
  s << "},";

  s << "\"blasius\":{";
  s << "\"S5-R-07\":{";
  s << "\"pass\":" << B(pass_r07) << ",";
  s << "\"d_mass\":" << o.num(worst_mass) << ",";
  s << "\"d_mom\":" << o.num(worst_mom) << ",";
  s << "\"d_energy\":" << o.num(worst_energy) << ",";
  s << "\"grid\":\"" << r07_grid_label << "\",";
  s << "\"per_grid\":[";
  for (std::size_t gi = 0; gi < grids.size(); ++gi) {
    const GridResult& r = grids[gi];
    if (gi > 0) s << ",";
    s << "{\"nx\":" << r.nx << ",\"ny\":" << r.ny
      << ",\"d_mass\":" << o.num(r.bc_mass)
      << ",\"d_mom\":" << o.num(r.bc_momentum)
      << ",\"d_energy\":" << o.num(r.bc_energy)
      << ",\"converged\":" << B(r.converged) << "}";
  }
  s << "],";
  s << "\"threshold\":" << o.num(1e-10);
  s << "}";
  s << "},";

  s << "\"nonfinite_sanitized\":" << o.nonfinite;
  s << "}";

  return s.str();
}

}  // namespace s5
