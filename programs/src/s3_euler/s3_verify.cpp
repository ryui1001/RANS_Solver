// S3 analytic verification harness: V1..V7, identities, convergence, cost,
// stress and residual diagnostics. All values are measured; no threshold is
// decided here. Thresholds live in the approved criteria document and are
// applied by programs/tests/s3/acceptance.py.
#include "s3_euler.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "s1_json.hpp"
#include "s3_reconstruct.hpp"

namespace s3 {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kGamma = 1.4;
constexpr double kP0 = 101325.0;
constexpr double kRho0 = 1.225;
constexpr double kRhoLight = 0.153125;
constexpr double kU0 = 30.0;
constexpr double kLx = 1.0;
constexpr double kVortexDomain = 10.0;

struct Cfg {
  std::string id;
  int n = 32;
  double T = 0.0;  // 0 = default
  double cfl = 0.5;
  double eps = 1e-4;
  double beta = 5.0;
  double rho_base = kRho0;
};

struct ExactPoint {
  double rho = 0.0, p = 0.0, mom = 0.0, rhoE = 0.0;
};

struct CaseData {
  MeshBundle bundle;
  std::vector<s2::Conservative> initial;
  std::vector<ExactPoint> exact;
  double rho_min0 = 0.0, rho_max0 = 0.0, p_min0 = 0.0, p_max0 = 0.0;
  double rho_ref = kRho0, p_ref = kP0, a0 = 0.0;
  double dx = 0.0, dy = 0.0, dz = 0.0, Lx = 1.0;
  bool used_s1_fixture = false;
};

struct Metrics {
  bool aborted = false;
  long long abort_step = -1, abort_cell = -1;
  std::string abort_detail;
  long long steps = 0;
  double dt_min = 0.0, dt_max = 0.0, last_dt = 0.0, final_time = 0.0;
  bool last_step_adjusted = false;

  double e_rho_l1 = 0, e_rho_l2 = 0, e_rho_linf = 0;
  double e_p_l1 = 0, e_p_l2 = 0, e_p_linf = 0;
  double e_mom_l1 = 0, e_mom_l2 = 0, e_mom_linf = 0;
  double e_E_l1 = 0, e_E_l2 = 0, e_E_linf = 0;

  double d_mass = 0, d_energy = 0, d_momentum = 0;
  double max_state_change = 0;
  double max_u_over_a0 = 0, max_p_dev = 0;
  double min_rho_ratio = 1, max_rho_ratio = 1;
  double contact_center_drift = 0;
  bool density_new_extremum = false;
  double entropy_drift = 0, entropy_projection = 0;
  double max_p_amp_ratio = 0, max_u_amp_ratio = 0;
  double vortex_center_drift = 0;
  double min_rho_over_ref = 0, min_p_over_ref = 0;
  double min_p_ratio = 1, max_p_ratio = 1;
  double max_rho_dev = 0;  // max |rho - rho_ref| / rho_ref
  double rho_min = 0, rho_max = 0, p_min = 0, p_max = 0;
  double u_min = 0, u_max = 0;
  long long n_flux_faces_per_step = 0;
  long long n_flux_faces_total = 0;
};

double wrap_periodic(double x, double L) {
  double r = x - std::floor(x / L) * L;
  if (r < 0.0) r += L;
  return r;
}

double sound_speed(double p, double rho) { return std::sqrt(kGamma * p / rho); }

double default_T(const Cfg& cfg) {
  if (cfg.id == "V1") return 0.01;
  if (cfg.id == "V2") return 0.005;
  if (cfg.id == "V3") return 0.005;
  if (cfg.id == "V4") return 0.01;
  if (cfg.id == "V5" || cfg.id == "V5_nonlinear") return kLx / sound_speed(kP0, cfg.rho_base);
  if (cfg.id == "V6") return 0.1;
  if (cfg.id == "V7") return 0.001;
  throw S3Error(S3ErrCode::InvalidCase, "unknown case id", cfg.id);
}

s2::Primitive field_at(const Cfg& cfg, double x, double y, double z, double t) {
  s2::Primitive w;
  if (cfg.id == "V1") {
    w.rho = kRho0;
    w.u = kU0;
    w.v = 0.0;
    w.w = 0.0;
    w.p = kP0;
    return w;
  }
  if (cfg.id == "V2" || cfg.id == "V3") {
    const double u0 = cfg.id == "V3" ? kU0 : 0.0;
    const double phase = wrap_periodic(x - u0 * t, kLx);
    w.rho = phase < 0.5 ? kRho0 : kRhoLight;
    w.u = u0;
    w.v = 0.0;
    w.w = 0.0;
    w.p = kP0;
    return w;
  }
  if (cfg.id == "V4") {
    const double phase = wrap_periodic(x - kU0 * t, kLx);
    w.rho = kRho0 * (1.0 + 0.2 * std::sin(2.0 * kPi * phase / kLx));
    w.u = kU0;
    w.v = 0.0;
    w.w = 0.0;
    w.p = kP0;
    return w;
  }
  if (cfg.id == "V5") {
    const double c = sound_speed(kP0, cfg.rho_base);
    const double k = 2.0 * kPi / kLx;
    const double omega = c * k;
    const double arg = k * x - omega * t;
    const double cs = std::cos(arg);
    w.rho = cfg.rho_base + cfg.eps * kP0 / (c * c) * cs;
    w.u = cfg.eps * kP0 / (cfg.rho_base * c) * cs;
    w.v = 0.0;
    w.w = 0.0;
    w.p = kP0 + cfg.eps * kP0 * cs;
    return w;
  }
  if (cfg.id == "V5_nonlinear") {
    return v5_nonlinear_exact(x, t, cfg.eps, cfg.rho_base, kP0, kLx, kGamma)
        .state;
  }
  if (cfg.id == "V6") {
    const double X = wrap_periodic(x - kU0 * t, kVortexDomain);
    const double Y = y;
    const double xc = 5.0, yc = 5.0;
    const double r2 = ((X - xc) * (X - xc) + (Y - yc) * (Y - yc)) / 1.0;
    const double coeff = (kGamma - 1.0) * cfg.beta * cfg.beta /
                         (8.0 * kGamma * kPi * kPi);
    const double theta = 1.0 - coeff * std::exp(1.0 - r2);
    const double a0 = sound_speed(kP0, cfg.rho_base);
    const double fac = cfg.beta * a0 / (2.0 * kPi * std::sqrt(kGamma)) *
                       std::exp(0.5 * (1.0 - r2));
    w.rho = cfg.rho_base * std::pow(theta, 1.0 / (kGamma - 1.0));
    w.p = kP0 * std::pow(theta, kGamma / (kGamma - 1.0));
    w.u = kU0 - fac * (Y - yc);
    w.v = fac * (X - xc);
    w.w = 0.0;
    (void)z;
    return w;
  }
  if (cfg.id == "V7") {
    w.rho = kRho0;
    w.u = 0.0;
    w.v = 0.0;
    w.w = 0.0;
    w.p = kP0;
    return w;
  }
  throw S3Error(S3ErrCode::InvalidCase, "unknown case id", cfg.id);
}

struct GaussPoint {
  double x, y, z;
};

// 2-point Gauss per dimension (2x2x2); the synthetic meshes have nz=1, so the
// z direction is constant and the weights still sum to 1.
void gauss_points(double x0, double dx, double y0, double dy, double z0,
                  double dz, GaussPoint out[8]) {
  const double xi = 1.0 / std::sqrt(3.0);
  const double hx = 0.5 * dx, hy = 0.5 * dy, hz = 0.5 * dz;
  const double cx = x0 + hx, cy = y0 + hy, cz = z0 + hz;
  int n = 0;
  for (int k = 0; k < 2; ++k)
    for (int j = 0; j < 2; ++j)
      for (int i = 0; i < 2; ++i) {
        out[n].x = cx + (i ? hx * xi : -hx * xi);
        out[n].y = cy + (j ? hy * xi : -hy * xi);
        out[n].z = cz + (k ? hz * xi : -hz * xi);
        ++n;
      }
}

s2::Conservative average_conservative(const Cfg& cfg, const s2::IdealGas& gas,
                                      double x0, double dx, double y0, double dy,
                                      double z0, double dz, double t) {
  GaussPoint gp[8];
  gauss_points(x0, dx, y0, dy, z0, dz, gp);
  s2::Conservative sum;
  s2::Diagnostics diag;
  for (int i = 0; i < 8; ++i) {
    const s2::Primitive w = field_at(cfg, gp[i].x, gp[i].y, gp[i].z, t);
    s2::Conservative u;
    s2::primitive_to_conservative(w, gas, u, diag);
    sum.rho += 0.125 * u.rho;
    sum.rho_u += 0.125 * u.rho_u;
    sum.rho_v += 0.125 * u.rho_v;
    sum.rho_w += 0.125 * u.rho_w;
    sum.rho_E += 0.125 * u.rho_E;
  }
  return sum;
}

ExactPoint average_exact(const Cfg& cfg, const s2::IdealGas& gas, double x0,
                         double dx, double y0, double dy, double z0, double dz,
                         double t) {
  GaussPoint gp[8];
  gauss_points(x0, dx, y0, dy, z0, dz, gp);
  ExactPoint e;
  s2::Diagnostics diag;
  for (int i = 0; i < 8; ++i) {
    const s2::Primitive w = field_at(cfg, gp[i].x, gp[i].y, gp[i].z, t);
    s2::Conservative u;
    s2::primitive_to_conservative(w, gas, u, diag);
    e.rho += 0.125 * w.rho;
    e.p += 0.125 * w.p;
    e.rhoE += 0.125 * u.rho_E;
  }
  // Cell-average momentum vector averaged componentwise, then magnitude.
  double mx = 0, my = 0, mz = 0;
  for (int i = 0; i < 8; ++i) {
    const s2::Primitive w = field_at(cfg, gp[i].x, gp[i].y, gp[i].z, t);
    mx += 0.125 * w.rho * w.u;
    my += 0.125 * w.rho * w.v;
    mz += 0.125 * w.rho * w.w;
  }
  e.mom = std::sqrt(mx * mx + my * my + mz * mz);
  return e;
}

s2::Primitive to_primitive(const s2::Conservative& u, const s2::IdealGas& gas) {
  s2::Primitive w;
  s2::Diagnostics diag;
  s2::conservative_to_primitive(u, gas, w, diag);
  return w;
}

CaseData prepare_case(const Cfg& cfg, const std::string& unit_cube) {
  const s2::IdealGas gas{kGamma, 287.05};
  CaseData d;
  Cfg c = cfg;
  if (c.T <= 0.0) c.T = default_T(c);

  int nx = c.n, ny = 1, nz = 1;
  double lx = kLx, ly = 1.0, lz = 1.0;
  bool per_x = true, per_y = true, per_z = true;
  if (c.id == "V1") {
    ny = c.n;
  } else if (c.id == "V6") {
    ny = c.n;
    lx = ly = lz = kVortexDomain;
  } else if (c.id == "V7") {
    nx = ny = nz = 1;
    lx = ly = lz = 1.0;
    per_x = per_y = per_z = false;
  }

  if (c.id == "V7" && !unit_cube.empty()) {
    d.bundle = make_unit_cube_bundle(unit_cube);
    d.used_s1_fixture = true;
  } else {
    CartesianSpec spec;
    spec.nx = nx;
    spec.ny = ny;
    spec.nz = nz;
    spec.lx = lx;
    spec.ly = ly;
    spec.lz = lz;
    spec.periodic_x = per_x;
    spec.periodic_y = per_y;
    spec.periodic_z = per_z;
    d.bundle = make_cartesian_bundle(spec);
  }

  d.dx = lx / nx;
  d.dy = ly / ny;
  d.dz = lz / nz;
  d.Lx = lx;
  d.rho_ref = c.rho_base;
  d.p_ref = kP0;
  d.a0 = sound_speed(kP0, c.rho_base);

  const long long ncell = d.bundle.view.n_cells;
  d.initial.resize(static_cast<std::size_t>(ncell));
  d.exact.resize(static_cast<std::size_t>(ncell));
  const int gnx = c.id == "V7" ? 1 : nx;
  const int gny = c.id == "V7" ? 1 : ny;
  const int gnz = c.id == "V7" ? 1 : nz;
  long long idx = 0;
  for (int k = 0; k < gnz; ++k)
    for (int j = 0; j < gny; ++j)
      for (int i = 0; i < gnx; ++i) {
        const double x0 = i * d.dx, y0 = j * d.dy, z0 = k * d.dz;
        d.initial[static_cast<std::size_t>(idx)] =
            average_conservative(c, gas, x0, d.dx, y0, d.dy, z0, d.dz, 0.0);
        d.exact[static_cast<std::size_t>(idx)] =
            average_exact(c, gas, x0, d.dx, y0, d.dy, z0, d.dz, c.T);
        ++idx;
      }
  if (idx != ncell)
    throw S3Error(S3ErrCode::InvalidMesh,
                  "case cell count does not match synthetic mesh", c.id);

  d.rho_min0 = d.rho_max0 = d.p_min0 = d.p_max0 = 0.0;
  for (long long i = 0; i < ncell; ++i) {
    const s2::Primitive w =
        to_primitive(d.initial[static_cast<std::size_t>(i)], gas);
    if (i == 0 || w.rho < d.rho_min0) d.rho_min0 = w.rho;
    if (i == 0 || w.rho > d.rho_max0) d.rho_max0 = w.rho;
    if (i == 0 || w.p < d.p_min0) d.p_min0 = w.p;
    if (i == 0 || w.p > d.p_max0) d.p_max0 = w.p;
  }
  return d;
}

double circular_distance(double a, double b, double L) {
  double d = std::fabs(a - b);
  d = std::fmod(d, L);
  return std::fmin(d, L - d);
}

void accumulate_error(double q, double qe, double V, double& l1, double& l2,
                      double& linf) {
  const double diff = q - qe;
  l1 += V * std::fabs(diff);
  l2 += V * diff * diff;
  linf = std::fmax(linf, std::fabs(diff));
}

Metrics evaluate_case(const Cfg& cfg_in, FluxScheme scheme,
                      const std::string& unit_cube,
                      Reconstruction recon = Reconstruction::Upwind4,
                      Limiter limiter = Limiter::Unset, double limiter_k = 1.0,
                      bool upwind_bound = true) {
  Cfg cfg = cfg_in;
  if (cfg.T <= 0.0) cfg.T = default_T(cfg);
  const s2::IdealGas gas{kGamma, 287.05};
  const CaseData data = prepare_case(cfg, unit_cube);
  const long long ncell = data.bundle.view.n_cells;
  std::vector<s2::Conservative> states = data.initial;

  FluxParams params;
  params.recon = recon;
  params.limiter = limiter;
  params.limiter_k = limiter_k;
  params.muscl2_upwind_bound = upwind_bound;
  s2::Diagnostics diag;
  Metrics m;

  double dt0 = 0.0;
  try {
    dt0 = stable_dt(data.bundle.view, states, gas, data.bundle.geom,
                     data.bundle.bc, scheme, cfg.cfl, diag);
  } catch (const std::exception& e) {
    m.aborted = true;
    m.abort_detail = std::string("stable_dt: ") + e.what();
    return m;
  }

  StepControl control;
  control.cfl = cfg.cfl;
  control.t_final = cfg.T;
  control.fixed_dt = dt0;
  StepReport rep;
  try {
    rep = advance_ssprk2(states, data.bundle.view, gas, data.bundle.geom,
                         data.bundle.bc, scheme, params, control, diag);
  } catch (const std::exception& e) {
    m.aborted = true;
    m.abort_detail = std::string("advance: ") + e.what();
    return m;
  }
  m.aborted = rep.aborted;
  m.abort_step = rep.abort_step;
  m.abort_cell = rep.abort_cell;
  m.abort_detail = rep.abort_detail;
  m.steps = rep.steps;
  m.dt_min = rep.dt_min;
  m.dt_max = rep.dt_max;
  m.last_dt = rep.last_dt;
  m.last_step_adjusted = rep.last_step_adjusted;
  m.final_time = rep.final_time;

  // per-step flux work (interior + wall faces + periodic pairs)
  long long walls = 0;
  {
    long long ord = 0;
    for (std::size_t fi = 0; fi < data.bundle.view.faces.size(); ++fi) {
      if (data.bundle.view.faces[fi].neighbour >= 0) continue;
      if (ord < static_cast<long long>(data.bundle.bc.boundary_kind.size()) &&
          data.bundle.bc.boundary_kind[static_cast<std::size_t>(ord)] ==
              BcKind::SlipWall)
        ++walls;
      ++ord;
    }
  }
  m.n_flux_faces_per_step =
      data.bundle.view.interior_faces + walls +
      static_cast<long long>(data.bundle.bc.periodic.size());
  m.n_flux_faces_total = m.n_flux_faces_per_step * m.steps;

  double l1 = 0, l2 = 0, linf = 0, vsum = 0;
  double l1p = 0, l2p = 0, linfp = 0;
  double l1m = 0, l2m = 0, linfm = 0;
  double l1e = 0, l2e = 0, linfe = 0;
  double sum_m0 = 0, sum_m1 = 0, sum_e0 = 0, sum_e1 = 0;
  double mom0[3] = {0, 0, 0}, mom1[3] = {0, 0, 0};
  double sum_abs_mom0 = 0;
  m.rho_min = m.rho_max = m.p_min = m.p_max = 0.0;
  m.u_min = m.u_max = 0.0;
  double max_dp = 0, max_du = 0;
  double entropy_max = 0;
  double s_ref = kP0 / std::pow(data.rho_ref, kGamma);
  std::vector<double> rho_final(static_cast<std::size_t>(ncell));
  std::vector<double> s_init(static_cast<std::size_t>(ncell), 0.0);
  std::vector<double> s_final(static_cast<std::size_t>(ncell), 0.0);
  double max_proj = 0;
  const auto& bc = data.bundle.bc;
  double dx = data.dx;
  const double u0 =
      (cfg.id == "V2" || cfg.id == "V5" || cfg.id == "V5_nonlinear" ||
       cfg.id == "V7")
          ? 0.0
          : kU0;
  const double p_ref = kP0;
  for (long long i = 0; i < ncell; ++i) {
    const std::size_t k = static_cast<std::size_t>(i);
    const double V = data.bundle.geom.volume[k];
    vsum += V;
    const s2::Primitive w = to_primitive(states[k], gas);
    const s2::Primitive wi = to_primitive(data.initial[k], gas);
    const double mom = std::sqrt(states[k].rho_u * states[k].rho_u +
                                 states[k].rho_v * states[k].rho_v +
                                 states[k].rho_w * states[k].rho_w);
    const double mom0i = std::sqrt(data.initial[k].rho_u * data.initial[k].rho_u +
                                   data.initial[k].rho_v * data.initial[k].rho_v +
                                   data.initial[k].rho_w * data.initial[k].rho_w);
    accumulate_error(w.rho, data.exact[k].rho, V, l1, l2, linf);
    accumulate_error(w.p, data.exact[k].p, V, l1p, l2p, linfp);
    accumulate_error(mom, data.exact[k].mom, V, l1m, l2m, linfm);
    accumulate_error(states[k].rho_E, data.exact[k].rhoE, V, l1e, l2e, linfe);

    sum_m0 += V * wi.rho;
    sum_m1 += V * w.rho;
    sum_e0 += V * data.initial[k].rho_E;
    sum_e1 += V * states[k].rho_E;
    mom0[0] += V * data.initial[k].rho_u;
    mom0[1] += V * data.initial[k].rho_v;
    mom0[2] += V * data.initial[k].rho_w;
    mom1[0] += V * states[k].rho_u;
    mom1[1] += V * states[k].rho_v;
    mom1[2] += V * states[k].rho_w;
    sum_abs_mom0 += V * mom0i;

    rho_final[k] = w.rho;
    if (i == 0 || w.rho < m.rho_min) m.rho_min = w.rho;
    if (i == 0 || w.rho > m.rho_max) m.rho_max = w.rho;
    if (i == 0 || w.p < m.p_min) m.p_min = w.p;
    if (i == 0 || w.p > m.p_max) m.p_max = w.p;
    if (i == 0 || w.u < m.u_min) m.u_min = w.u;
    if (i == 0 || w.u > m.u_max) m.u_max = w.u;
    max_dp = std::fmax(max_dp, std::fabs(w.p - kP0));
    max_du = std::fmax(max_du, std::fabs(w.u - u0));
    m.max_rho_dev =
        std::fmax(m.max_rho_dev, std::fabs(w.rho - data.rho_ref) / data.rho_ref);
    const double sp = w.p / std::pow(w.rho, kGamma);
    const double sp0 = wi.p / std::pow(wi.rho, kGamma);
    s_init[k] = sp0;
    s_final[k] = sp;
    entropy_max = std::fmax(entropy_max, std::fabs(sp - sp0));
    max_proj = std::fmax(max_proj, std::fabs(sp0 - s_ref));
  }
  m.e_rho_l1 = l1 / vsum;
  m.e_rho_l2 = std::sqrt(l2 / vsum);
  m.e_rho_linf = linf;
  m.e_p_l1 = l1p / vsum;
  m.e_p_l2 = std::sqrt(l2p / vsum);
  m.e_p_linf = linfp;
  m.e_mom_l1 = l1m / vsum;
  m.e_mom_l2 = std::sqrt(l2m / vsum);
  m.e_mom_linf = linfm;
  m.e_E_l1 = l1e / vsum;
  m.e_E_l2 = std::sqrt(l2e / vsum);
  m.e_E_linf = linfe;

  m.d_mass = std::fabs(sum_m1 - sum_m0) / std::fmax(1.0, std::fabs(sum_m0));
  m.d_energy = std::fabs(sum_e1 - sum_e0) / std::fmax(1.0, std::fabs(sum_e0));
  const double dmx = mom1[0] - mom0[0];
  const double dmy = mom1[1] - mom0[1];
  const double dmz = mom1[2] - mom0[2];
  m.d_momentum = std::sqrt(dmx * dmx + dmy * dmy + dmz * dmz) /
                 std::fmax(1.0, sum_abs_mom0);

  if (cfg.id == "V1") {
    double best = 0;
    for (long long i = 0; i < ncell; ++i) {
      const std::size_t k = static_cast<std::size_t>(i);
      const double pairs[5][2] = {
          {states[k].rho, data.initial[k].rho},
          {states[k].rho_u, data.initial[k].rho_u},
          {states[k].rho_v, data.initial[k].rho_v},
          {states[k].rho_w, data.initial[k].rho_w},
          {states[k].rho_E, data.initial[k].rho_E}};
      for (int c = 0; c < 5; ++c)
        best = std::fmax(best, std::fabs(pairs[c][0] - pairs[c][1]) /
                                   std::fmax(1.0, std::fabs(pairs[c][1])));
    }
    m.max_state_change = best;
  }
  m.max_p_dev = max_dp / p_ref;
  m.max_u_over_a0 = max_du / data.a0;
  m.min_rho_ratio = m.rho_min / data.rho_min0;
  m.max_rho_ratio = m.rho_max / data.rho_max0;
  m.min_rho_over_ref = m.rho_min / data.rho_ref;
  m.min_p_over_ref = m.p_min / data.p_ref;
  m.min_p_ratio = m.p_min / data.p_min0;
  m.max_p_ratio = m.p_max / data.p_max0;
  // "No new density extremum" is judged against the density band that the
  // approved criteria already grant each case: an exact two-sided bound
  // (1e-12) for the discontinuous contacts and the quiescent cases, and the
  // approved 1e-2 band for the smooth V4/V5/V6 solutions (PULSE_RHO_TOL /
  // VORTEX_TOL). A 1e-12 two-sided bound is unattainable even by the exact
  // discrete solution of the smooth cases (V6 N=128 exact min ratio
  // 0.99881), so judging it at 1e-12 would contradict the approved bands.
  double rho_band_tol = 1e-12;
  if (cfg.id == "V4" || cfg.id == "V5" || cfg.id == "V5_nonlinear" ||
      cfg.id == "V6")
    rho_band_tol = 1e-2;
  m.density_new_extremum =
      (m.rho_min < data.rho_min0 * (1.0 - rho_band_tol)) ||
      (m.rho_max > data.rho_max0 * (1.0 + rho_band_tol));
  m.entropy_drift = entropy_max / s_ref;
  m.entropy_projection = max_proj / s_ref;

  if (cfg.id == "V2" || cfg.id == "V3") {
    // Contact location by the density 50% crossing nearest the exact position
    // (a periodic domain has a second image of the contact at the wrap).
    const double mid = 0.5 * (kRho0 + kRhoLight);
    const double expected = wrap_periodic(
        0.5 + (cfg.id == "V3" ? kU0 * cfg.T : 0.0), data.Lx);
    double best_dist = 0.0;
    bool found = false;
    for (long long i = 0; i < ncell; ++i) {
      const std::size_t k = static_cast<std::size_t>(i);
      const std::size_t k2 = static_cast<std::size_t>((i + 1) % ncell);
      const double a = rho_final[k];
      const double b = rho_final[k2];
      if (!((a - mid) * (b - mid) <= 0.0) || a == b) continue;
      const double pos = (i + 1 < ncell)
                             ? static_cast<double>(i + 1) * dx
                             : 0.0;  // periodic wrap face at x = 0
      const double dist = circular_distance(pos, expected, data.Lx);
      if (!found || dist < best_dist) {
        best_dist = dist;
        found = true;
      }
    }
    if (!found) {
      // No crossing: report an out-of-bound drift instead of a false pass.
      best_dist = data.Lx;
    }
    m.contact_center_drift = best_dist / dx;
  }
  if (cfg.id == "V4") {
    m.max_p_amp_ratio = max_dp / (0.01 * p_ref);
    m.max_u_amp_ratio = max_du / (0.01 * data.a0);
  }
  if (cfg.id == "V5" || cfg.id == "V5_nonlinear") {
    const double c = sound_speed(kP0, cfg.rho_base);
    const double p_amp = cfg.eps * kP0;
    const double u_amp = cfg.eps * kP0 / (cfg.rho_base * c);
    m.max_p_amp_ratio = max_dp / p_amp;
    m.max_u_amp_ratio = max_du / u_amp;
  }
  if (cfg.id == "V6") {
    // Vortex center: cell with minimum density. The criteria define the center
    // as a density-min cell center, so the reference is the argmin cell of the
    // exact cell-average field at the same time (not the continuous analytic
    // point, which can fall anywhere inside a cell and adds up to half a cell
    // of pure discretisation bias to the drift).
    long long num_cell = -1;
    double num_min = 0.0;
    for (long long i = 0; i < ncell; ++i)
      if (num_cell < 0 ||
          rho_final[static_cast<std::size_t>(i)] < num_min) {
        num_min = rho_final[static_cast<std::size_t>(i)];
        num_cell = i;
      }
    long long exact_cell = -1;
    double exact_min = 0.0;
    for (long long i = 0; i < ncell; ++i)
      if (exact_cell < 0 ||
          data.exact[static_cast<std::size_t>(i)].rho < exact_min) {
        exact_min = data.exact[static_cast<std::size_t>(i)].rho;
        exact_cell = i;
      }
    const int nx = cfg.n;
    const double xn = (static_cast<int>(num_cell % nx) + 0.5) * data.dx;
    const double yn = (static_cast<int>((num_cell / nx) % nx) + 0.5) * data.dy;
    const double xe = (static_cast<int>(exact_cell % nx) + 0.5) * data.dx;
    const double ye = (static_cast<int>((exact_cell / nx) % nx) + 0.5) *
                      data.dy;
    const double ddx = circular_distance(xn, xe, kVortexDomain);
    const double ddy = circular_distance(yn, ye, kVortexDomain);
    m.vortex_center_drift = std::sqrt(ddx * ddx + ddy * ddy) / data.dx;
  }
  (void)bc;
  return m;
}

struct ResidSummary {
  bool ok = true;
  double max_abs_component = 0.0;
  double flux_scale = 0.0;       // sum_f max_k |F_k(f)|
  double max_over_flux = 0.0;    // max_i |R_i| / sum_f |F_f|
  double sum_mass = 0.0, sum_energy = 0.0;
  double wall_momentum_rel = 0.0;
  double total_area = 0.0;
};

ResidSummary residual_summary(const CaseData& data, FluxScheme scheme,
                              Reconstruction recon,
                              Limiter limiter = Limiter::Unset,
                              double limiter_k = 1.0,
                              bool upwind_bound = true) {
  const s2::IdealGas gas{kGamma, 287.05};
  FluxParams params;
  params.recon = recon;
  params.limiter = limiter;
  params.limiter_k = limiter_k;
  params.muscl2_upwind_bound = upwind_bound;
  s2::Diagnostics diag;
  ResidSummary r;
  std::vector<s2::Flux> res =
      assemble_residual(data.bundle.view, data.bundle.geom, data.initial, gas,
                        scheme, params, data.bundle.bc, diag);
  double mm[3] = {0, 0, 0};
  double p0 = kP0;
  for (const s2::Flux& f : res) {
    r.max_abs_component =
        std::fmax(r.max_abs_component,
                  std::fmax(std::fabs(f.mass),
                            std::fmax(std::fabs(f.mx),
                                      std::fmax(std::fabs(f.my),
                                                std::fmax(std::fabs(f.mz),
                                                          std::fabs(f.energy))))));
    r.sum_mass += f.mass;
    r.sum_energy += f.energy;
    mm[0] += f.mx;
    mm[1] += f.my;
    mm[2] += f.mz;
  }
  for (const s2::FaceGeometry& f : data.bundle.view.faces) {
    if (f.neighbour < 0) r.total_area += f.area;
    const s2::Conservative& U =
        data.initial[static_cast<std::size_t>(f.owner)];
    const s2::Flux ff = s2::physical_flux(U, f.s, gas, diag);
    const double a[5] = {std::fabs(ff.mass), std::fabs(ff.mx), std::fabs(ff.my),
                         std::fabs(ff.mz), std::fabs(ff.energy)};
    for (double x : a) r.flux_scale += x;
  }
  const double wm = std::sqrt(mm[0] * mm[0] + mm[1] * mm[1] + mm[2] * mm[2]);
  r.wall_momentum_rel = wm / std::fmax(1e-300, p0 * r.total_area);
  r.max_over_flux =
      r.flux_scale > 0.0 ? r.max_abs_component / r.flux_scale : 0.0;
  return r;
}

double median(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  return v[v.size() / 2];
}

double measure_step_time(const Cfg& cfg_in, FluxScheme scheme,
                         long long* faces_per_step,
                         Reconstruction recon = Reconstruction::Upwind4,
                         Limiter limiter = Limiter::Unset,
                         double limiter_k = 1.0, bool upwind_bound = true) {
  Cfg cfg = cfg_in;
  const s2::IdealGas gas{kGamma, 287.05};
  const CaseData data = prepare_case(cfg, "");
  std::vector<double> samples;
  FluxParams params;
  params.recon = recon;
  params.limiter = limiter;
  params.limiter_k = limiter_k;
  params.muscl2_upwind_bound = upwind_bound;
  for (int rep = 0; rep < 5; ++rep) {
    std::vector<s2::Conservative> states = data.initial;
    s2::Diagnostics diag;
    const double dt0 =
        stable_dt(data.bundle.view, states, gas, data.bundle.geom,
                  data.bundle.bc, scheme, cfg.cfl, diag);
    StepControl control;
    control.cfl = cfg.cfl;
    control.t_final = 0.005;
    control.fixed_dt = dt0;
    const auto t0 = std::chrono::steady_clock::now();
    StepReport rep2 = advance_ssprk2(states, data.bundle.view, gas,
                                     data.bundle.geom, data.bundle.bc, scheme,
                                     params, control, diag);
    const auto t1 = std::chrono::steady_clock::now();
    const double sec =
        std::chrono::duration<double>(t1 - t0).count() /
        static_cast<double>(rep2.steps > 0 ? rep2.steps : 1);
    samples.push_back(sec);
    if (faces_per_step) *faces_per_step = data.bundle.view.interior_faces +
                                         static_cast<long long>(
                                             data.bundle.bc.periodic.size());
  }
  return median(samples);
}

void emit_metrics(s1::Json& j, const Metrics& m) {
  j.obj();
  j.key("aborted"); j.value(m.aborted);
  j.key("abort_step"); j.value(m.abort_step);
  j.key("abort_cell"); j.value(m.abort_cell);
  j.key("abort_detail"); j.value(m.abort_detail);
  j.key("steps"); j.value(m.steps);
  j.key("dt_min"); j.value(m.dt_min);
  j.key("dt_max"); j.value(m.dt_max);
  j.key("last_dt"); j.value(m.last_dt);
  j.key("last_step_adjusted"); j.value(m.last_step_adjusted);
  j.key("final_time"); j.value(m.final_time);
  j.key("e_rho_l1"); j.value(m.e_rho_l1);
  j.key("e_rho_l2"); j.value(m.e_rho_l2);
  j.key("e_rho_linf"); j.value(m.e_rho_linf);
  j.key("e_p_l1"); j.value(m.e_p_l1);
  j.key("e_p_l2"); j.value(m.e_p_l2);
  j.key("e_p_linf"); j.value(m.e_p_linf);
  j.key("e_mom_l1"); j.value(m.e_mom_l1);
  j.key("e_mom_l2"); j.value(m.e_mom_l2);
  j.key("e_mom_linf"); j.value(m.e_mom_linf);
  j.key("e_E_l1"); j.value(m.e_E_l1);
  j.key("e_E_l2"); j.value(m.e_E_l2);
  j.key("e_E_linf"); j.value(m.e_E_linf);
  j.key("d_mass"); j.value(m.d_mass);
  j.key("d_energy"); j.value(m.d_energy);
  j.key("d_momentum"); j.value(m.d_momentum);
  j.key("max_state_change"); j.value(m.max_state_change);
  j.key("max_u_over_a0"); j.value(m.max_u_over_a0);
  j.key("max_p_dev"); j.value(m.max_p_dev);
  j.key("min_rho_ratio"); j.value(m.min_rho_ratio);
  j.key("max_rho_ratio"); j.value(m.max_rho_ratio);
  j.key("contact_center_drift"); j.value(m.contact_center_drift);
  j.key("density_new_extremum"); j.value(m.density_new_extremum);
  j.key("entropy_drift"); j.value(m.entropy_drift);
  j.key("entropy_projection"); j.value(m.entropy_projection);
  j.key("max_p_amp_ratio"); j.value(m.max_p_amp_ratio);
  j.key("max_u_amp_ratio"); j.value(m.max_u_amp_ratio);
  j.key("vortex_center_drift"); j.value(m.vortex_center_drift);
  j.key("min_rho_over_ref"); j.value(m.min_rho_over_ref);
  j.key("min_p_over_ref"); j.value(m.min_p_over_ref);
  j.key("min_p_ratio"); j.value(m.min_p_ratio);
  j.key("max_p_ratio"); j.value(m.max_p_ratio);
  j.key("max_rho_dev"); j.value(m.max_rho_dev);
  j.key("rho_min"); j.value(m.rho_min);
  j.key("rho_max"); j.value(m.rho_max);
  j.key("p_min"); j.value(m.p_min);
  j.key("p_max"); j.value(m.p_max);
  j.key("u_min"); j.value(m.u_min);
  j.key("u_max"); j.value(m.u_max);
  j.key("n_flux_faces_per_step"); j.value(m.n_flux_faces_per_step);
  j.key("n_flux_faces_total"); j.value(m.n_flux_faces_total);
  j.endObj();
}

void emit_array(s1::Json& j, const std::vector<double>& v) {
  j.arr();
  for (double x : v) j.value(x);
  j.endArr();
}

// Convergence result for one q metric over a grid series.
struct Series {
  std::vector<int> n;
  std::vector<double> err;
  std::vector<double> p_obs;
  double p_obs_min = 0.0;
  double ratio1 = 0.0, ratio2 = 0.0;
  bool monotone = false;
};

Series build_series(const std::vector<int>& ns,
                    const std::vector<double>& errors) {
  Series s;
  s.n = ns;
  s.err = errors;
  for (std::size_t i = 0; i + 1 < errors.size(); ++i)
    s.p_obs.push_back(std::log(errors[i] / errors[i + 1]) / std::log(2.0));
  s.p_obs_min = s.p_obs.empty()
                    ? 0.0
                    : *std::min_element(s.p_obs.begin(), s.p_obs.end());
  s.monotone = errors.size() >= 2;
  for (std::size_t i = 0; i + 1 < errors.size(); ++i)
    if (!(errors[i] > errors[i + 1])) s.monotone = false;
  if (errors.size() >= 2) s.ratio1 = errors[0] / errors[1];
  if (errors.size() >= 3) s.ratio2 = errors[1] / errors[2];
  return s;
}

void emit_series(s1::Json& j, const Series& s) {
  j.obj();
  j.key("n"); j.arr();
  for (int x : s.n) j.value(x);
  j.endArr();
  j.key("errors"); emit_array(j, s.err);
  j.key("p_obs"); emit_array(j, s.p_obs);
  j.key("p_obs_min"); j.value(s.p_obs_min);
  j.key("ratio_1"); j.value(s.ratio1);
  j.key("ratio_2"); j.value(s.ratio2);
  j.key("monotone"); j.value(s.monotone);
  j.endObj();
}

}  // namespace

namespace {

// Record-only fit of the amplitude exponent p in e ~ eps^p, from the two
// measured L2 errors (1e-4, 1e-5): p = log(e1/e2) / log(eps1/eps2).
// acceptance.py does not read this; the gate reads rho_ratio only.
void emit_eps_fit(s1::Json& j, int grid, double rho_ratio_r,
                  double p_ratio_r, double rho_ratio_roe,
                  double p_ratio_roe) {
  j.obj();
  j.key("grid"); j.value(grid);
  j.key("model");
  j.value("e ~ eps^p, p = log(e1/e2)/log(eps1/eps2)");
  j.key("note");
  j.value("record-only diagnostic; acceptance.py does not read this");
  j.key("Rusanov"); j.obj();
  j.key("exponent_rho"); j.value(std::log(rho_ratio_r) / std::log(10.0));
  j.key("exponent_p"); j.value(std::log(p_ratio_r) / std::log(10.0));
  j.endObj();
  j.key("Roe"); j.obj();
  j.key("exponent_rho"); j.value(std::log(rho_ratio_roe) / std::log(10.0));
  j.key("exponent_p"); j.value(std::log(p_ratio_roe) / std::log(10.0));
  j.endObj();
  j.endObj();
}

// Diagnostic-only entry: --eps-grid N measures the A-04 scaling at grid N and
// nothing else. It must never be used to overwrite the gated verify.json.
std::string run_epsilon_grid_json(const VerifyOptions& opt) {
  FluxParams params;
  validate_flux_params(params);
  const int n = opt.eps_grid;
  if (n <= 0)
    throw S3Error(S3ErrCode::InvalidParameter, "--eps-grid must be positive",
                  "verify");

  auto run = [&](FluxScheme scheme, double eps) {
    Cfg cfg;
    cfg.id = "V5";
    cfg.n = n;
    cfg.eps = eps;
    return evaluate_case(cfg, scheme, std::string(), opt.reconstruction);
  };

  s1::Json j;
  j.obj();
  j.key("tool"); j.value("s3_euler_cli");
  j.key("mode"); j.value("epsilon_grid_diagnostic");
  j.key("stage"); j.value("S3-IMPLEMENT");
  j.key("scheme_default"); j.value("none");
  j.key("eps_grid"); j.value(n);
  j.key("eps_pair"); j.arr();
  j.value(1e-4);
  j.value(1e-5);
  j.endArr();
  j.key("cfl"); j.value(0.5);
  j.key("flux_params"); j.obj();
  j.key("recon"); j.value(recon_name(opt.reconstruction));
  j.key("roe_entropy_fix_coeff"); j.value(params.roe.entropy_fix_coeff);
  j.key("roe_fix_acoustic_only"); j.value(params.roe.fix_acoustic_only);
  j.key("rusanov_speed_safety"); j.value(params.rusanov.speed_safety);
  j.key("contact_sensor_density_jump");
  j.value(detail::kContactDensityJump);
  j.key("contact_sensor_pressure_ratio");
  j.value(detail::kContactPressureRatio);
  j.key("run_contact_density_jump"); j.value(detail::kRunContactDensityJump);
  j.endObj();

  double rr_r = 0.0, pr_r = 0.0, rr_roe = 0.0, pr_roe = 0.0;
  j.key("epsilon_scaling"); j.obj();
  const FluxScheme diss[2] = {FluxScheme::Rusanov, FluxScheme::Roe};
  for (FluxScheme s : diss) {
    const Metrics a = run(s, 1e-4);
    const Metrics b = run(s, 1e-5);
    const double rho_ratio = a.e_rho_l2 / b.e_rho_l2;
    const double p_ratio = a.e_p_l2 / b.e_p_l2;
    if (s == FluxScheme::Rusanov) {
      rr_r = rho_ratio;
      pr_r = p_ratio;
    } else {
      rr_roe = rho_ratio;
      pr_roe = p_ratio;
    }
    j.key(scheme_name(s)); j.obj();
    j.key("rho_ratio"); j.value(rho_ratio);
    j.key("p_ratio"); j.value(p_ratio);
    j.key("e_1e4_rho_l2"); j.value(a.e_rho_l2);
    j.key("e_1e5_rho_l2"); j.value(b.e_rho_l2);
    j.key("entropy_drift_1e4"); j.value(a.entropy_drift);
    j.key("entropy_drift_1e5"); j.value(b.entropy_drift);
    j.endObj();
  }
  j.endObj();
  j.key("epsilon_scaling_fit");
  emit_eps_fit(j, n, rr_r, pr_r, rr_roe, pr_roe);
  j.key("note");
  j.value("diagnostic only; the gate reads results/S3/verify.json from the "
          "unmodified full run");
  j.endObj();
  return j.str();
}

}  // namespace

V5NonlinearResult v5_nonlinear_exact(double x, double t, double eps,
                                     double rho_base, double p0, double Lx,
                                     double gamma) {
  if (eps <= 0.0 || rho_base <= 0.0 || p0 <= 0.0 || Lx <= 0.0 || gamma <= 1.0) {
    throw S3Error(S3ErrCode::InvalidParameter,
                  "invalid parameter in v5_nonlinear_exact", "V5_nonlinear");
  }
  const double c0 = sound_speed(p0, rho_base);
  const double u_amp = eps * p0 / (rho_base * c0);
  const double k = 2.0 * kPi / Lx;
  const double x_unwrapped = x;

  V5NonlinearResult res;
  double x0 = x_unwrapped - c0 * t;
  bool converged = false;
  for (int it = 0; it < 30; ++it) {
    const double x0_w = wrap_periodic(x0, Lx);
    const double u0 = u_amp * std::cos(k * x0_w);
    const double c = c0 + 0.5 * (gamma - 1.0) * u0;
    const double F = x0 + (u0 + c) * t - x_unwrapped;
    const double du0_dx0 = -u_amp * k * std::sin(k * x0_w);
    const double dF = 1.0 + du0_dx0 * 0.5 * (gamma + 1.0) * t;
    if (dF <= 0.0) {
      throw S3Error(S3ErrCode::StepAbort,
                    "characteristic crossing in V5_nonlinear", "V5_nonlinear");
    }
    if (std::fabs(F) < 1e-15) {
      res.x0 = x0;
      res.F = F;
      res.iterations = it;
      converged = true;
      break;
    }
    const double dx0 = F / dF;
    x0 -= dx0;
    if (std::fabs(dx0) < 1e-15 && std::fabs(F) < 1e-15) {
      res.x0 = x0;
      res.F = F;
      res.iterations = it + 1;
      converged = true;
      break;
    }
  }
  if (!converged) {
    const double x0_w = wrap_periodic(x0, Lx);
    const double u0 = u_amp * std::cos(k * x0_w);
    const double c = c0 + 0.5 * (gamma - 1.0) * u0;
    const double F = x0 + (u0 + c) * t - x_unwrapped;
    if (std::fabs(F) < 1e-15) {
      res.x0 = x0;
      res.F = F;
      res.iterations = 30;
      converged = true;
    }
  }
  if (!converged) {
    throw S3Error(S3ErrCode::StepAbort,
                  "Newton solver failed to converge in V5_nonlinear",
                  "V5_nonlinear");
  }

  const double x0_w = wrap_periodic(res.x0, Lx);
  const double u0 = u_amp * std::cos(k * x0_w);
  const double c = c0 + 0.5 * (gamma - 1.0) * u0;
  const double c_ratio = c / c0;

  res.state.rho = rho_base * std::pow(c_ratio, 2.0 / (gamma - 1.0));
  res.state.u = u0;
  res.state.v = 0.0;
  res.state.w = 0.0;
  res.state.p = p0 * std::pow(c_ratio, 2.0 * gamma / (gamma - 1.0));
  res.state.T = res.state.p / (res.state.rho * 287.05);
  res.state.a = c;
  return res;
}

std::string run_verification_json(const VerifyOptions& opt) {
  if (opt.eps_grid > 0) return run_epsilon_grid_json(opt);
  const s2::IdealGas gas{kGamma, 287.05};
  FluxParams params;
  validate_flux_params(params);

  // Grid series per case (approved in docs/s3_criteria_proposal.md).
  struct CaseGrid {
    std::string id;
    std::vector<int> ns;
    int accept_n;
  };
  std::vector<CaseGrid> cases = {
      {"V1", {32, 64}, 64},       {"V2", {64, 128, 256}, 256},
      {"V3", {64, 128, 256}, 256}, {"V4", {32, 64, 128}, 128},
      {"V5", {64, 128, 256}, 256}, {"V6", {32, 64, 128}, 128},
      {"V7", {1}, 1}};
  auto capn = [&](int n) {
    return opt.max_grid > 0 ? std::min(n, opt.max_grid) : n;
  };
  if (opt.max_grid > 0) {
    for (CaseGrid& c : cases) {
      while (c.ns.size() > 1 && c.ns.back() > opt.max_grid) c.ns.pop_back();
      c.accept_n = capn(c.accept_n);
    }
  }

  std::map<std::string, Metrics> cache;
  auto run = [&](const std::string& id, int n, FluxScheme scheme,
                 double eps = 1e-4, double beta = 5.0,
                 double rho_base = kRho0, double T = 0.0,
                 double cfl = 0.5) {
    std::ostringstream key;
    key << id << ":" << n << ":" << scheme_name(scheme) << ":" << eps << ":"
        << beta << ":" << rho_base << ":" << T << ":" << cfl << ":"
        << recon_name(opt.reconstruction);
    auto it = cache.find(key.str());
    if (it != cache.end()) return it->second;
    Cfg cfg;
    cfg.id = id;
    cfg.n = n;
    cfg.eps = eps;
    cfg.beta = beta;
    cfg.rho_base = rho_base;
    cfg.T = T;
    cfg.cfl = cfl;
    Metrics m = evaluate_case(cfg, scheme,
                              id == "V7" ? opt.unit_cube : std::string(),
                              opt.reconstruction, opt.limiter, opt.limiter_k,
                              opt.upwind_bound);
    cache.emplace(key.str(), m);
    return m;
  };

  s1::Json j;
  j.obj();
  j.key("tool"); j.value("s3_euler_cli");
  // S3 (Upwind4) and S4 (MUSCL2) share this harness. The metadata names the
  // criteria document actually exercised; S3 output stays byte-identical.
  const bool s4_run = opt.reconstruction == Reconstruction::MUSCL2;
  j.key("stage"); j.value(s4_run ? "S4-IMPLEMENT" : "S3-IMPLEMENT");
  j.key("criteria_status"); j.value("human_approved");
  j.key("criteria_document");
  j.value(s4_run ? "docs/s4_criteria_proposal.md"
                 : "docs/s3_criteria_proposal.md");
  j.key("scheme_default"); j.value("none");
  j.key("central_flux_scope"); j.value("diagnostic_only");
  j.key("flux_params"); j.obj();
  j.key("recon"); j.value(recon_name(opt.reconstruction));
  if (s4_run) {
    j.key("limiter"); j.value(limiter_name(opt.limiter));
    j.key("limiter_k"); j.value(opt.limiter_k);
    j.key("limiter_h"); j.value("V^(1/3)");
    j.key("upwind_bound"); j.value(opt.upwind_bound);
    j.key("phi_formula");
    j.value("(r^2+2r+eta2)/(r^2+r+2+eta2)");
  }
  j.key("roe_entropy_fix_coeff"); j.value(params.roe.entropy_fix_coeff);
  j.key("roe_fix_acoustic_only"); j.value(params.roe.fix_acoustic_only);
  j.key("rusanov_speed_safety"); j.value(params.rusanov.speed_safety);
  j.key("contact_sensor_density_jump");
  j.value(detail::kContactDensityJump);
  j.key("contact_sensor_pressure_ratio");
  j.value(detail::kContactPressureRatio);
  j.key("run_contact_density_jump"); j.value(detail::kRunContactDensityJump);
  j.key("cfl"); j.value(0.5);
  j.key("gamma"); j.value(kGamma);
  j.key("R"); j.value(287.05);
  j.endObj();
  j.key("identity"); j.raw(run_identity_json());

  // Case acceptance at the finest approved grid, plus Central baseline.
  j.key("cases"); j.obj();
  for (const CaseGrid& cg : cases) {
    j.key(cg.id); j.obj();
    j.key("grid_n"); j.value(cg.accept_n);
    j.key("used_s1_unit_cube"); j.value(cg.id == "V7" && !opt.unit_cube.empty());
    j.key("schemes"); j.obj();
    const FluxScheme schemes[3] = {FluxScheme::Rusanov, FluxScheme::Roe,
                                   FluxScheme::Central};
    for (FluxScheme s : schemes) {
      Metrics m = run(cg.id, cg.accept_n, s, 1e-4, 5.0, kRho0, 0.0, 0.5);
      j.key(scheme_name(s)); emit_metrics(j, m);
    }
    j.endObj();
    j.endObj();
  }
  j.endObj();

  // Convergence series (Rusanov/Roe only; Central is diagnostic).
  j.key("convergence"); j.obj();
  const FluxScheme diss[2] = {FluxScheme::Rusanov, FluxScheme::Roe};
  struct ConvCase {
    std::string id;
    const char* metric;
  };
  const ConvCase convs[4] = {{"V4", "e_rho_l1"},
                             {"V5", "e_rho_l2"},
                             {"V6", "e_rho_l2"},
                             {"V5_nonlinear", "e_rho_l2"}};
  for (const ConvCase& cc : convs) {
    j.key(cc.id); j.obj();
    for (FluxScheme s : diss) {
      std::vector<double> err;
      std::vector<int> ns;
      const std::vector<int> base =
          cc.id == "V4" ? std::vector<int>{32, 64, 128}
                        : ((cc.id == "V5" || cc.id == "V5_nonlinear")
                               ? std::vector<int>{64, 128, 256}
                               : std::vector<int>{32, 64, 128});
      for (int n : base) {
        if (n > capn(n)) continue;  // clamped quick mode
        Metrics m = run(cc.id, n, s);
        err.push_back(std::string(cc.metric) == "e_rho_l1" ? m.e_rho_l1
                                                          : m.e_rho_l2);
        ns.push_back(n);
      }
      j.key(scheme_name(s));
      emit_series(j, build_series(ns, err));
    }
    j.endObj();
  }
  // Pressure series where the criteria use it too.
  j.key("V5_pressure"); j.obj();
  for (FluxScheme s : diss) {
    std::vector<double> err;
    std::vector<int> ns;
    for (int n : {64, 128, 256}) {
      if (n > capn(n)) continue;
      Metrics m = run("V5", n, s);
      err.push_back(m.e_p_l2);
      ns.push_back(n);
    }
    j.key(scheme_name(s));
    emit_series(j, build_series(ns, err));
  }
  j.endObj();
  j.key("V5_nonlinear_pressure"); j.obj();
  for (FluxScheme s : diss) {
    std::vector<double> err;
    std::vector<int> ns;
    for (int n : {64, 128, 256}) {
      if (n > capn(n)) continue;
      Metrics m = run("V5_nonlinear", n, s);
      err.push_back(m.e_p_l2);
      ns.push_back(n);
    }
    j.key(scheme_name(s));
    emit_series(j, build_series(ns, err));
  }
  j.endObj();
  j.key("V6_pressure"); j.obj();
  for (FluxScheme s : diss) {
    std::vector<double> err;
    std::vector<int> ns;
    for (int n : {32, 64, 128}) {
      if (n > capn(n)) continue;
      Metrics m = run("V6", n, s);
      err.push_back(m.e_p_l2);
      ns.push_back(n);
    }
    j.key(scheme_name(s));
    emit_series(j, build_series(ns, err));
  }
  j.endObj();
  j.endObj();

  // S3-E-01: V6 entropy drift per grid (must not grow under refinement).
  j.key("entropy_series"); j.obj();
  for (FluxScheme s : diss) {
    j.key(scheme_name(s)); j.obj();
    j.key("n"); j.arr();
    std::vector<double> drift;
    std::vector<double> projection;
    for (int n : {32, 64, 128}) {
      if (n > capn(n)) continue;
      Metrics m = run("V6", n, s);
      drift.push_back(m.entropy_drift);
      projection.push_back(m.entropy_projection);
      j.value(n);
    }
    j.endArr();
    j.key("drift"); emit_array(j, drift);
    j.key("initial_projection"); emit_array(j, projection);
    j.endObj();
  }
  j.endObj();

  // Epsilon scaling at the coarsest approved V5 grid (e(1e-4)/e(1e-5)).
  const int eps_grid = capn(64);
  j.key("epsilon_scaling"); j.obj();
  j.key("eps_grid"); j.value(eps_grid);
  j.key("eps_pair"); j.arr();
  j.value(1e-4);
  j.value(1e-5);
  j.endArr();
  double rr_rus = 0.0, pr_rus = 0.0, rr_roe = 0.0, pr_roe = 0.0;
  for (FluxScheme s : diss) {
    // The linearised-acoustic reference leaves an irreducible physical O(eps^2)
    // deviation (measured: ~1.7e-8 at eps=1e-4 in the fine-grid limit, N=2048).
    // That absolute floor eventually dominates the linear truncation error and
    // makes a two-amplitude ratio depart from 10 by design. The approved V5
    // grids are 64/128/256; measure the epsilon ratio on the coarsest approved
    // grid, where the linear truncation error still dominates the O(eps^2)
    // physical term and the ratio tests linear scaling as intended.
    Metrics a = run("V5", eps_grid, s, 1e-4);
    Metrics b = run("V5", eps_grid, s, 1e-5);
    const double rho_ratio = a.e_rho_l2 / b.e_rho_l2;
    const double p_ratio = a.e_p_l2 / b.e_p_l2;
    if (s == FluxScheme::Rusanov) {
      rr_rus = rho_ratio;
      pr_rus = p_ratio;
    } else {
      rr_roe = rho_ratio;
      pr_roe = p_ratio;
    }
    j.key(scheme_name(s)); j.obj();
    j.key("rho_ratio"); j.value(rho_ratio);
    j.key("p_ratio"); j.value(p_ratio);
    j.key("e_1e4_rho_l2"); j.value(a.e_rho_l2);
    j.key("e_1e5_rho_l2"); j.value(b.e_rho_l2);
    j.key("entropy_drift_1e4"); j.value(a.entropy_drift);
    j.key("entropy_drift_1e5"); j.value(b.entropy_drift);
    j.endObj();
  }
  j.endObj();
  j.key("epsilon_scaling_fit");
  emit_eps_fit(j, eps_grid, rr_rus, pr_rus, rr_roe, pr_roe);

  // Scalar linear ODE temporal order (independent of Euler flux).
  j.key("scalar_rk2");
  {
    const double lambda = -1.0;
    std::vector<double> errs;
    std::vector<int> ns = {25, 50, 100};
    for (int n : ns) {
      const double u = ssprk2_scalar(1.0, lambda, 1.0, n);
      errs.push_back(std::fabs(u - std::exp(lambda * 1.0)));
    }
    Series s = build_series(ns, errs);
    emit_series(j, s);
  }

  // Residual identity diagnostics at the initial uniform state (R-01/R-03).
  j.key("residual"); j.obj();
  struct ResidCase {
    std::string id;
    int n;
  };
  for (const ResidCase& rc : {ResidCase{"V1", 32}, ResidCase{"V1", 64},
                              ResidCase{"V7", 1}}) {
    if (rc.n > capn(rc.n)) continue;
    Cfg cfg;
    cfg.id = rc.id;
    cfg.n = capn(rc.n);
    const CaseData data = prepare_case(
        cfg, rc.id == "V7" ? opt.unit_cube : std::string());
    const std::string key = rc.id + "_n" + std::to_string(cfg.n);
    j.key(key); j.obj();
    for (FluxScheme s : diss) {
      ResidSummary r = residual_summary(data, s, opt.reconstruction,
                                        opt.limiter, opt.limiter_k,
                                        opt.upwind_bound);
      j.key(scheme_name(s)); j.obj();
      j.key("max_abs_component"); j.value(r.max_abs_component);
      j.key("max_over_flux"); j.value(r.max_over_flux);
      j.key("flux_scale"); j.value(r.flux_scale);
      j.key("sum_mass"); j.value(r.sum_mass);
      j.key("sum_energy"); j.value(r.sum_energy);
      j.key("wall_momentum_rel"); j.value(r.wall_momentum_rel);
      j.key("total_area"); j.value(r.total_area);
      j.endObj();
    }
    j.endObj();
  }
  j.endObj();

  // C-08: injected inadmissible stage state -> abort, no clipping, state kept.
  j.key("inadmissible"); j.obj();
  for (FluxScheme s : diss) {
    CartesianSpec spec;
    spec.nx = 2;
    spec.ny = spec.nz = 1;
    spec.lx = 1.0;
    spec.ly = spec.lz = 1.0;
    spec.periodic_x = spec.periodic_y = spec.periodic_z = false;
    MeshBundle mb = make_cartesian_bundle(spec);
    s2::Primitive w0;
    w0.rho = kRho0;
    w0.u = 0.0;
    w0.v = w0.w = 0.0;
    w0.p = kP0;
    s2::Conservative U0;
    s2::Diagnostics d0;
    s2::primitive_to_conservative(w0, gas, U0, d0);
    s2::Primitive w1 = w0;
    w1.p = 1.0;  // strong but admissible pressure jump
    s2::Conservative U1;
    s2::primitive_to_conservative(w1, gas, U1, d0);
    std::vector<s2::Conservative> states = {U0, U1};
    const std::vector<s2::Conservative> before = states;
    StepControl control;
    control.cfl = 0.5;
    control.t_final = 1.0;
    control.fixed_dt = 1.0;  // deliberately far outside the stable range
    s2::Diagnostics d2;
    StepReport rep = advance_ssprk2(states, mb.view, gas, mb.geom, mb.bc, s,
                                    params, control, d2);
    bool unchanged = states.size() == before.size();
    for (std::size_t i = 0; unchanged && i < states.size(); ++i)
      unchanged = states[i].rho == before[i].rho &&
                  states[i].rho_u == before[i].rho_u &&
                  states[i].rho_v == before[i].rho_v &&
                  states[i].rho_w == before[i].rho_w &&
                  states[i].rho_E == before[i].rho_E;
    j.key(scheme_name(s)); j.obj();
    j.key("aborted"); j.value(rep.aborted);
    j.key("abort_step"); j.value(rep.abort_step);
    j.key("abort_cell"); j.value(rep.abort_cell);
    j.key("abort_detail"); j.value(rep.abort_detail);
    j.key("state_unchanged"); j.value(unchanged);
    j.key("clipping"); j.value(false);
    j.endObj();
  }
  j.endObj();

  // Cost: median per-step wall time on V6 N=64, identical fixed dt.
  j.key("cost"); j.obj();
  {
    Cfg cfg;
    cfg.id = "V6";
    cfg.n = capn(64);
    j.key("case"); j.value("V6");
    j.key("n"); j.value(cfg.n);
    j.key("schemes"); j.obj();
    for (FluxScheme s : diss) {
      long long faces = 0;
      const double tstep =
          measure_step_time(cfg, s, &faces, opt.reconstruction, opt.limiter,
                            opt.limiter_k, opt.upwind_bound);
      j.key(scheme_name(s)); j.obj();
      j.key("t_step_median"); j.value(tstep);
      j.key("n_flux_faces_per_step"); j.value(faces);
      j.endObj();
    }
    j.endObj();
  }
  j.endObj();

  // Stress set (robustness): beta=6 vortex, CFL 0.9 contacts, low-density wave.
  j.key("stress"); j.obj();
  struct StressCase {
    std::string name;
    Cfg cfg;
  };
  std::vector<StressCase> stress = {
      {"V6_beta6", Cfg{"V6", 32, 0.1, 0.5, 1e-4, 6.0, kRho0}},
      {"V2_cfl09", Cfg{"V2", 64, 0.005, 0.9, 1e-4, 5.0, kRho0}},
      {"V5_low_rho", Cfg{"V5", 64, 0.0, 0.5, 1e-4, 5.0, 1.225e-3}},
  };
  for (const StressCase& sc : stress) {
    j.key(sc.name); j.obj();
    for (FluxScheme s : diss) {
      Metrics m = run(sc.cfg.id, capn(sc.cfg.n), s, sc.cfg.eps, sc.cfg.beta,
                      sc.cfg.rho_base, sc.cfg.T, sc.cfg.cfl);
      j.key(scheme_name(s)); j.obj();
      j.key("aborted"); j.value(m.aborted);
      j.key("min_rho_over_ref"); j.value(m.min_rho_over_ref);
      j.key("min_p_over_ref"); j.value(m.min_p_over_ref);
      j.key("rho_min"); j.value(m.rho_min);
      j.key("p_min"); j.value(m.p_min);
      j.key("steps"); j.value(m.steps);
      j.endObj();
    }
    j.endObj();
  }
  j.endObj();

  // Maximum stable CFL diagnostic (separate from accuracy comparison).
  j.key("max_cfl"); j.obj();
  for (FluxScheme s : diss) {
    j.key(scheme_name(s)); j.obj();
    for (double cfl : {0.25, 0.5, 0.75, 1.0}) {
      Metrics m = run("V6", capn(32), s, 1e-4, 5.0, kRho0, 0.01, cfl);
      char key[16];
      std::snprintf(key, sizeof key, "%.2f", cfl);
      j.key(key); j.obj();
      j.key("aborted"); j.value(m.aborted);
      j.key("min_rho_over_ref"); j.value(m.min_rho_over_ref);
      j.key("min_p_over_ref"); j.value(m.min_p_over_ref);
      j.endObj();
    }
    j.endObj();
  }
  j.endObj();

  j.key("notes"); j.obj();
  j.key("s2_status"); j.value("approved (human instruction 2026-11-11)");
  j.key("main_flux_default"); j.value("pending_human_decision");
  j.key("central_excluded_from_selection"); j.value(true);
  j.key("shock_entropy_gate"); j.value("not_a_gate_pending_human");
  j.endObj();
  j.endObj();
  return j.str();
}

// Record-only S4 convergence diagnostic: only the cases the S4 gate measures
// (V5 acoustic, V6 vortex), run once each and cached. This is not the gate and
// never writes results/S4/verify.json.
std::string run_s4_diagnostic_json(const VerifyOptions& opt) {
  // Diagnostic-only: the limiter counters are off by default so the gate, the
  // tests and production runs pay nothing in the inner loop. This tool turns
  // them on for its own duration and restores the previous value on exit.
  struct LimiterDiagGuard {
    bool prev = detail::limiter_diag_enabled();
    LimiterDiagGuard() { detail::limiter_diag_enabled() = true; }
    ~LimiterDiagGuard() { detail::limiter_diag_enabled() = prev; }
  } diag_guard;
  (void)diag_guard;
  struct Entry {
    Metrics m;
    detail::LimiterDiag ld;
  };
  std::map<std::string, Entry> cache;
  auto run = [&](const std::string& id, int n, double eps) -> const Entry& {
    char key[64];
    std::snprintf(key, sizeof key, "%s|%d|%g", id.c_str(), n, eps);
    auto it = cache.find(key);
    if (it != cache.end()) return it->second;
    Cfg cfg;
    cfg.id = id;
    cfg.n = n;
    cfg.eps = eps;
    cfg.beta = 5.0;
    cfg.rho_base = kRho0;
    cfg.cfl = 0.5;
    detail::reset_limiter_diag();
    Entry e;
    e.m = evaluate_case(cfg, FluxScheme::Roe, std::string(),
                        opt.reconstruction, opt.limiter, opt.limiter_k,
                        opt.upwind_bound);
    e.ld = detail::limiter_diag();
    return cache.emplace(key, e).first->second;
  };
  auto series = [&](const std::string& id, bool pressure) -> Series {
    std::vector<int> ns;
    std::vector<double> err;
    if (id == "V5") {
      for (int n : {64, 128, 256}) {
        const Entry& e = run("V5", n, 1e-4);
        ns.push_back(n);
        err.push_back(pressure ? e.m.e_p_l2 : e.m.e_rho_l2);
      }
    } else {
      for (int n : {32, 64, 128}) {
        const Entry& e = run("V6", n, 1e-4);
        ns.push_back(n);
        err.push_back(pressure ? e.m.e_p_l2 : e.m.e_rho_l2);
      }
    }
    return build_series(ns, err);
  };

  const Series v5r = series("V5", false);
  const Series v5p = series("V5", true);
  const Series v6r = series("V6", false);
  const Series v6p = series("V6", true);
  const Entry& m6 = run("V6", 128, 1e-4);
  const Entry& a4 = run("V5", 64, 1e-4);
  const Entry& a5 = run("V5", 64, 1e-5);
  // Floor probe: the same V5 grid at eps=1e-5. The O(eps^2) reference floor
  // must fall by 100x if it is the nonlinear deviation, not scheme error.
  const Entry& f4 = run("V5", 256, 1e-4);
  const Entry& f5 = run("V5", 256, 1e-5);

  s1::Json j;
  j.obj();
  j.key("tool"); j.value("s4-diagnostic");
  j.key("note");
  j.value("record only; not read by the acceptance gate; "
          "never writes results/S4/verify.json");
  j.key("recon"); j.value(recon_name(opt.reconstruction));
  j.key("limiter"); j.value(limiter_name(opt.limiter));
  j.key("limiter_k"); j.value(opt.limiter_k);
  j.key("limiter_h"); j.value("V^(1/3)");
  j.key("upwind_bound"); j.value(opt.upwind_bound);
  j.key("V5"); j.obj();
  j.key("rho"); emit_series(j, v5r);
  j.key("p"); emit_series(j, v5p);
  j.endObj();
  j.key("V6"); j.obj();
  j.key("rho"); emit_series(j, v6r);
  j.key("p"); emit_series(j, v6p);
  j.endObj();
  j.key("C03"); j.obj();
  j.key("min_rho_ratio"); j.value(m6.m.min_rho_ratio);
  j.key("max_rho_ratio"); j.value(m6.m.max_rho_ratio);
  j.key("min_p_ratio"); j.value(m6.m.min_p_ratio);
  j.key("max_p_ratio"); j.value(m6.m.max_p_ratio);
  j.key("density_new_extremum"); j.value(m6.m.density_new_extremum);
  j.key("vortex_center_drift"); j.value(m6.m.vortex_center_drift);
  j.endObj();
  j.key("E01"); j.obj();
  j.key("n"); j.arr();
  for (int n : {32, 64, 128}) j.value(n);
  j.endArr();
  j.key("drift"); j.arr();
  for (int n : {32, 64, 128}) j.value(run("V6", n, 1e-4).m.entropy_drift);
  j.endArr();
  j.endObj();
  j.key("A05"); j.obj();
  j.key("eps_grid"); j.value(64);
  j.key("rho_ratio"); j.value(a4.m.e_rho_l2 / a5.m.e_rho_l2);
  j.key("p_ratio"); j.value(a4.m.e_p_l2 / a5.m.e_p_l2);
  j.endObj();
  j.key("floor_probe"); j.obj();
  j.key("n"); j.value(256);
  j.key("eps_pair"); j.arr(); j.value(1e-4); j.value(1e-5); j.endArr();
  j.key("e_rho_l2"); j.arr(); j.value(f4.m.e_rho_l2); j.value(f5.m.e_rho_l2);
  j.endArr();
  j.key("e_p_l2"); j.arr(); j.value(f4.m.e_p_l2); j.value(f5.m.e_p_l2);
  j.endArr();
  j.key("rho_ratio"); j.value(f4.m.e_rho_l2 / f5.m.e_rho_l2);
  j.key("p_ratio"); j.value(f4.m.e_p_l2 / f5.m.e_p_l2);
  j.endObj();
  j.key("mins"); j.obj();
  j.key("V5_rho"); j.value(v5r.p_obs_min);
  j.key("V5_p"); j.value(v5p.p_obs_min);
  j.key("V6_rho"); j.value(v6r.p_obs_min);
  j.key("V6_p"); j.value(v6p.p_obs_min);
  j.endObj();
  j.key("limiter_diag"); j.obj();
  auto emit_ld = [&](const char* name, const detail::LimiterDiag& ld) {
    j.key(name); j.obj();
    j.key("calls"); j.value(static_cast<double>(ld.calls));
    j.key("r_le_0"); j.value(static_cast<double>(ld.r_le_0));
    j.key("r_le_neg2"); j.value(static_cast<double>(ld.r_le_neg2));
    j.key("phi_lt_0_999"); j.value(static_cast<double>(ld.phi_lt_0999));
    j.key("phi_lt_0_5"); j.value(static_cast<double>(ld.phi_lt_05));
    j.key("min_r"); j.value(ld.min_r);
    j.key("mean_phi");
    j.value(ld.calls > 0 ? ld.sum_phi / static_cast<double>(ld.calls) : 0.0);
    j.key("r_bins"); j.obj();
    const char* labels[10] = {"lt-2", "-2:-1.5", "-1.5:-1", "-1:-0.5",
                              "-0.5:0", "0:0.5", "0.5:1", "1:1.5",
                              "1.5:2", "ge2"};
    for (int i = 0; i < 10; ++i) {
      j.key(labels[i]);
      j.value(static_cast<double>(ld.r_bins[i]));
    }
    j.endObj();
    j.endObj();
  };
  emit_ld("V5_64", run("V5", 64, 1e-4).ld);
  emit_ld("V5_128", run("V5", 128, 1e-4).ld);
  emit_ld("V5_256", f4.ld);
  emit_ld("V6_32", run("V6", 32, 1e-4).ld);
  emit_ld("V6_64", run("V6", 64, 1e-4).ld);
  emit_ld("V6_128", m6.ld);
  j.endObj();
  j.endObj();
  return j.str();
}


namespace {
// FNV-1a over the raw conservative-state bytes. Used only by s4-bench to prove
// that a speed optimization leaves the discrete solution bitwise unchanged.
inline unsigned long long state_checksum(
    const std::vector<s2::Conservative>& states) {
  const unsigned char* p = reinterpret_cast<const unsigned char*>(states.data());
  const std::size_t n = states.size() * sizeof(s2::Conservative);
  unsigned long long h = 1469598103934665603ULL;
  for (std::size_t i = 0; i < n; ++i) {
    h ^= static_cast<unsigned long long>(p[i]);
    h *= 1099511628211ULL;
  }
  return h;
}
}  // namespace

std::string run_s4_bench_json(const VerifyOptions& opt) {
  struct BenchCase {
    std::string id;
    int n;
    int steps;
  };
  const BenchCase cases[3] = {{"V5", 256, 100}, {"V6", 64, 100},
                              {"V6", 128, 50}};
  s1::Json j;
  j.obj();
  j.key("tool"); j.value("s4-bench");
  j.key("note");
  j.value("record only; fixed step count; not read by the acceptance gate; "
          "never writes results/S4/verify.json");
  j.key("recon"); j.value(recon_name(opt.reconstruction));
  j.key("limiter"); j.value(limiter_name(opt.limiter));
  j.key("limiter_k"); j.value(opt.limiter_k);
  j.key("upwind_bound"); j.value(opt.upwind_bound);
  j.key("cases"); j.obj();
  for (const BenchCase& bc : cases) {
    Cfg cfg;
    cfg.id = bc.id;
    cfg.n = bc.n;
    cfg.beta = 5.0;
    cfg.rho_base = kRho0;
    cfg.cfl = 0.5;
    cfg.eps = 1e-4;
    const s2::IdealGas gas{kGamma, 287.05};
    const CaseData data = prepare_case(cfg, "");
    FluxParams params;
    params.recon = opt.reconstruction;
    params.limiter = opt.limiter;
    params.limiter_k = opt.limiter_k;
    params.muscl2_upwind_bound = opt.upwind_bound;
    std::vector<double> samples;
    int ran_steps = 0;
    unsigned long long checksum = 0;
    for (int rep = 0; rep < 3; ++rep) {
      std::vector<s2::Conservative> states = data.initial;
      s2::Diagnostics diag;
      const double dt0 =
          stable_dt(data.bundle.view, states, gas, data.bundle.geom,
                    data.bundle.bc, FluxScheme::Roe, cfg.cfl, diag);
      StepControl control;
      control.cfl = cfg.cfl;
      control.t_final = dt0 * static_cast<double>(bc.steps);
      control.fixed_dt = dt0;
      const auto t0 = std::chrono::steady_clock::now();
      StepReport rep2 = advance_ssprk2(states, data.bundle.view, gas,
                                       data.bundle.geom, data.bundle.bc,
                                       FluxScheme::Roe, params, control, diag);
      const auto t1 = std::chrono::steady_clock::now();
      const double sec = std::chrono::duration<double>(t1 - t0).count();
      samples.push_back(sec / static_cast<double>(rep2.steps > 0 ? rep2.steps : 1));
      ran_steps = static_cast<int>(rep2.steps);
      if (rep == 0) checksum = state_checksum(states);
    }
    char name[32];
    std::snprintf(name, sizeof name, "%s_%d", bc.id.c_str(), bc.n);
    j.key(name); j.obj();
    j.key("n"); j.value(bc.n);
    j.key("cells"); j.value(static_cast<double>(data.bundle.view.n_cells));
    j.key("faces"); j.value(static_cast<double>(data.bundle.view.faces.size()));
    j.key("steps"); j.value(ran_steps);
    j.key("t_step_median"); j.value(median(samples));
    j.key("checksum"); j.raw(std::to_string(checksum));
    j.endObj();
  }
  j.endObj();
  j.endObj();
  return j.str();
}

}  // namespace s3
