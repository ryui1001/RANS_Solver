// S5 operator tests: uniform/periodic residual (I-01), additive contract with
// the frozen S3 assembler (I-08), adiabatic/isothermal walls (I-05/I-06),
// invalid-state abort (I-07) and uniform freestream BCs (I-11).
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <vector>

#include "s5_kernel.hpp"
#include "s5_navier.hpp"

#define CHECK(cond) ::s5test::check((cond), #cond, __FILE__, __LINE__)
#define CHECK_NEAR(a, b, rel) \
  ::s5test::check_near((a), (b), (rel), #a " ~ " #b, __FILE__, __LINE__)
#define CHECK_EQ(a, b) ::s5test::check((a) == (b), #a " == " #b, __FILE__, __LINE__)

namespace s5test {

int failures = 0;

void check(bool ok, const char* expr, const char* file, int line) {
  if (!ok) {
    ++failures;
    std::printf("FAIL %s:%d: %s\n", file, line, expr);
  }
}

void check_near(double a, double b, double rel, const char* expr,
                const char* file, int line) {
  const double scale = std::fmax(std::fabs(a), std::fabs(b));
  const double err = std::fabs(a - b);
  const bool ok = (scale == 0.0) ? (err == 0.0) : (err <= rel * scale);
  if (!ok) {
    ++failures;
    std::printf("FAIL %s:%d: %s (a=%.17g b=%.17g err=%.3g rel=%.3g)\n", file,
                line, expr, a, b, err, rel);
  }
}

// Bitwise identity, treating +0 and -0 as the same numerical zero (criteria
// wording: "bitwise, +-0 identified").
bool bitwise_double(double a, double b) {
  if (std::memcmp(&a, &b, sizeof(double)) == 0) return true;
  return a == 0.0 && b == 0.0;
}

bool bitwise_flux(const s2::Flux& a, const s2::Flux& b) {
  return bitwise_double(a.mass, b.mass) && bitwise_double(a.mx, b.mx) &&
         bitwise_double(a.my, b.my) && bitwise_double(a.mz, b.mz) &&
         bitwise_double(a.energy, b.energy);
}

bool flux_is_zero(const s2::Flux& f) {
  return f.mass == 0.0 && f.mx == 0.0 && f.my == 0.0 && f.mz == 0.0 &&
         f.energy == 0.0;
}

template <typename T>
auto tangential_wall_measure(const T& measure, int)
    -> decltype(measure.tau_t) {
  return measure.tau_t;
}

template <typename T>
double tangential_wall_measure(const T&, long) {
  return std::numeric_limits<double>::quiet_NaN();
}

s5::Gas make_gas() {
  s5::Gas g;
  g.gamma = 1.4;
  g.R = 287.05;
  g.mu = 1.8e-5;
  g.Pr = 0.72;
  g.kappa = g.mu * g.cp() / g.Pr;
  return g;
}

s5::Prim make_prim(const s5::Gas& gas, double rho, double u, double v, double w,
                   double p) {
  s5::Prim q;
  q.rho = rho;
  q.u = u;
  q.v = v;
  q.w = w;
  q.p = p;
  q.T = p / (rho * gas.R);
  q.a = std::sqrt(gas.gamma * p / rho);
  return q;
}

std::array<s5::BcType, 6> all_periodic() {
  std::array<s5::BcType, 6> s{};
  s.fill(s5::BcType::Periodic);
  return s;
}

std::vector<s2::Conservative> uniform_states(const s5::Mesh& mesh,
                                             const s5::Gas& gas,
                                             const s5::Prim& q) {
  const s2::Conservative u = s5::conservative(q, gas);
  return std::vector<s2::Conservative>(
      static_cast<std::size_t>(mesh.n_cells), u);
}

// Independent S3 view: interior + one representative face per periodic pair,
// with every boundary entry tagged Periodic. This mirrors the reduced view the
// S5 operator itself hands to the frozen assembler.
void build_reduced_s3(const s5::Mesh& mesh, s2::MeshView& view, s3::BcPlan& bc,
                      s3::CellGeometry& geom) {
  view.n_cells = mesh.n_cells;
  view.faces.clear();
  view.interior_faces = 0;
  view.boundary_faces = 0;
  std::vector<long long> map(mesh.faces.size(), -1);
  std::vector<double> face_centroid;
  std::vector<long long> reduced_boundary;
  for (std::size_t fi = 0; fi < mesh.faces.size(); ++fi) {
    const s5::BcType t = mesh.bc[fi];
    if (t != s5::BcType::Interior && t != s5::BcType::Periodic) continue;
    map[fi] = static_cast<long long>(view.faces.size());
    view.faces.push_back(mesh.faces[fi]);
    face_centroid.push_back(mesh.face_centroid[3 * fi + 0]);
    face_centroid.push_back(mesh.face_centroid[3 * fi + 1]);
    face_centroid.push_back(mesh.face_centroid[3 * fi + 2]);
    if (t == s5::BcType::Interior) {
      ++view.interior_faces;
    } else {
      ++view.boundary_faces;
      reduced_boundary.push_back(map[fi]);
    }
  }
  bc.boundary_kind.assign(reduced_boundary.size(), s3::BcKind::Periodic);
  for (const s5::PeriodicPair& pp : mesh.periodic) {
    s3::PeriodicExchange ex;
    ex.face_a = map[static_cast<std::size_t>(pp.face_a)];
    ex.face_b = map[static_cast<std::size_t>(pp.face_b)];
    ex.cell_a = pp.cell_a;
    ex.cell_b = pp.cell_b;
    bc.periodic.push_back(ex);
  }
  geom.volume = mesh.volume;
  geom.inv_volume = mesh.inv_volume;
  geom.min_volume = 0.0;
  for (double v : mesh.volume)
    if (geom.min_volume == 0.0 || v < geom.min_volume) geom.min_volume = v;
  geom.centroid = mesh.centroid;
  geom.face_centroid = face_centroid;
}

// I-01/R-01: a uniform quiescent state on a fully periodic box has an exactly
// zero residual and no boundary flux.
void test_uniform_quiescent_periodic() {
  const s5::Gas gas = make_gas();
  const s5::BoxSpec spec =
      s5::uniform_box(4, 4, 1, 1.0, 1.0, 1.0, all_periodic());
  const s5::Mesh mesh = s5::make_box_mesh(spec);

  s5::Options opt;
  opt.gas = gas;
  s5::Operator op(mesh, gas, opt);

  const double T = 300.0;
  const double p = 101325.0;
  const double rho = p / (gas.R * T);
  const s5::Prim q = make_prim(gas, rho, 0.0, 0.0, 0.0, p);
  const std::vector<s2::Conservative> states = uniform_states(mesh, gas, q);

  s2::Diagnostics diag;
  const std::vector<s2::Flux>& r = op.residual(states, diag);
  CHECK_EQ((long long)r.size(), mesh.n_cells);
  for (const s2::Flux& f : r) CHECK(flux_is_zero(f));

  const s2::Flux bf = op.boundary_flux();
  CHECK(bf.mass == 0.0);
  CHECK(!std::signbit(bf.mass));
  CHECK(flux_is_zero(bf));
}

// I-08: with mu=kappa=0 the S5 residual must equal the S3 Euler residual
// bitwise. Also checks that S5 rejects mu=0 unless the additive option is set.
void test_additive_identity() {
  const s5::Gas gas = make_gas();
  s5::Gas gas0 = gas;
  gas0.mu = 0.0;
  gas0.kappa = 0.0;

  const s5::BoxSpec spec =
      s5::uniform_box(4, 4, 1, 1.0, 1.0, 1.0, all_periodic());
  const s5::Mesh mesh = s5::make_box_mesh(spec);

  s5::Options opt;
  opt.gas = gas0;
  opt.allow_zero_viscosity = true;
  s5::Operator op(mesh, gas0, opt);

  const double T = 300.0;
  const double p = 101325.0;
  const double rho = p / (gas.R * T);
  const double amp = 20.0;
  const double two_pi = 6.283185307179586476925286766559;
  std::vector<s2::Conservative> states;
  states.reserve(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const double x = mesh.centroid[3 * static_cast<std::size_t>(c) + 0];
    const double u = amp * std::sin(two_pi * x);
    const s5::Prim q = make_prim(gas0, rho, u, 0.0, 0.0, p);
    states.push_back(s5::conservative(q, gas0));
  }
  bool non_uniform = false;
  for (std::size_t c = 1; c < states.size(); ++c)
    non_uniform = non_uniform || states[c].rho_u != states[0].rho_u;
  CHECK(non_uniform);  // genuinely non-uniform

  s2::Diagnostics diag5;
  const std::vector<s2::Flux>& r5 = op.residual(states, diag5);

  s2::MeshView view;
  s3::BcPlan bc;
  s3::CellGeometry geom;
  build_reduced_s3(mesh, view, bc, geom);
  s2::IdealGas ideal = gas0.ideal();
  s3::FluxParams params;
  params.recon = s3::Reconstruction::Upwind4;
  s3::detail::ResidualAssembler assembler(view, bc, ideal, geom);
  s2::Diagnostics diag3;
  const std::vector<s2::Flux>& r3 = assembler.assemble(
      states, s3::FluxScheme::Rusanov, params, diag3, /*states_valid=*/true);

  CHECK_EQ((long long)r5.size(), (long long)r3.size());
  bool non_trivial = false;
  for (std::size_t c = 0; c < r3.size(); ++c) {
    CHECK(bitwise_flux(r5[c], r3[c]));
    non_trivial = non_trivial || !flux_is_zero(r5[c]);
  }
  CHECK(non_trivial);  // the non-uniform state exercises a real residual

  // Production mode (allow_zero_viscosity=false) rejects mu=0.
  s5::Gas bad = gas;
  bad.mu = 0.0;
  s5::Options opt_bad;
  opt_bad.gas = bad;
  bool threw = false;
  s5::ErrCode code = s5::ErrCode::InvalidParameter;
  try {
    s5::Operator unused(mesh, bad, opt_bad);
    (void)unused;
  } catch (const s5::S5Error& e) {
    threw = true;
    code = e.code;
  }
  CHECK(threw);
  CHECK(code == s5::ErrCode::InvalidGas);
}

// I-05/I-06: adiabatic no-slip walls have exact +0.0 mass flux and Q_w; a moving
// wall group records its velocity.
void test_adiabatic_moving_wall() {
  const s5::Gas gas = make_gas();
  std::array<s5::BcType, 6> sides{};
  sides[0] = s5::BcType::Periodic;
  sides[1] = s5::BcType::Periodic;
  sides[2] = s5::BcType::NoSlipWall;
  sides[3] = s5::BcType::NoSlipWall;
  sides[4] = s5::BcType::Periodic;
  sides[5] = s5::BcType::Periodic;
  std::array<int, 6> wall_index{};
  wall_index.fill(-1);
  wall_index[2] = 0;
  wall_index[3] = 1;

  const double H = 0.01;
  const double U = 10.0;
  s5::Mesh mesh = s5::make_box_mesh(
      s5::uniform_box(1, 8, 1, 1.0, H, 1.0, sides, wall_index));
  s5::WallGroup lower;
  lower.name = "lower";
  lower.isothermal = false;
  lower.moving = false;
  s5::WallGroup upper;
  upper.name = "upper";
  upper.isothermal = false;
  upper.moving = true;
  upper.velocity[0] = U;
  mesh.walls.push_back(lower);
  mesh.walls.push_back(upper);

  s5::Options opt;
  opt.gas = gas;
  s5::Operator op(mesh, gas, opt);

  const double p0 = 101325.0;
  const double T0 = 300.0;
  const double rho0 = p0 / (gas.R * T0);
  std::vector<s2::Conservative> states;
  states.reserve(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const double y = mesh.centroid[3 * static_cast<std::size_t>(c) + 1];
    const s5::Prim q = make_prim(gas, rho0, U * y / H, 0.0, 0.0, p0);
    states.push_back(s5::conservative(q, gas));
  }
  s2::Diagnostics diag;
  op.residual(states, diag);

  const std::vector<s5::WallMeasure>& wm = op.wall_measures();
  CHECK_EQ((long long)wm.size(), 2LL);
  bool seen_lower = false;
  bool seen_upper = false;
  for (const s5::WallMeasure& meas : wm) {
    CHECK(meas.mass_flux == 0.0);
    CHECK(!std::signbit(meas.mass_flux));
    CHECK(meas.Q_w == 0.0);
    CHECK(!std::signbit(meas.Q_w));
    CHECK(!meas.isothermal);
    CHECK(std::isfinite(meas.T_face));
    CHECK(meas.T_face > 0.0);
    CHECK(std::isfinite(meas.W_w));
    if (meas.wall == 0) {
      seen_lower = true;
      CHECK(meas.velocity_wall[0] == 0.0);
      CHECK(meas.velocity_wall[1] == 0.0);
      CHECK(meas.velocity_wall[2] == 0.0);
    } else if (meas.wall == 1) {
      seen_upper = true;
      CHECK(meas.velocity_wall[0] == U);
      CHECK(meas.velocity_wall[1] == 0.0);
      CHECK(meas.velocity_wall[2] == 0.0);
    }
  }
  CHECK(seen_lower);
  CHECK(seen_upper);
  const s2::Flux bf = op.boundary_flux();
  CHECK(bf.mass == 0.0);
  CHECK(!std::signbit(bf.mass));
}

// A flat-wall Couette/normal-strain state distinguishes tangential shear from
// the full traction magnitude while preserving the documented tau_n value.
void test_wall_tangential_traction_measure() {
  const s5::Gas gas = make_gas();
  std::array<s5::BcType, 6> sides{};
  sides[0] = s5::BcType::Periodic;
  sides[1] = s5::BcType::Periodic;
  sides[2] = s5::BcType::NoSlipWall;
  sides[3] = s5::BcType::NoSlipWall;
  sides[4] = s5::BcType::Periodic;
  sides[5] = s5::BcType::Periodic;
  std::array<int, 6> wall_index{};
  wall_index.fill(-1);
  wall_index[2] = 0;
  wall_index[3] = 1;

  const double H = 0.01;
  const double du_dy = 2.5 / H;
  const double dv_dy = 1.5 / H;
  s5::Mesh mesh = s5::make_box_mesh(
      s5::uniform_box(1, 8, 1, 1.0, H, 1.0, sides, wall_index));
  s5::WallGroup lower;
  lower.name = "lower";
  s5::WallGroup upper;
  upper.name = "upper";
  mesh.walls.push_back(lower);
  mesh.walls.push_back(upper);

  s5::Options opt;
  opt.gas = gas;
  s5::Operator op(mesh, gas, opt);
  const double p0 = 101325.0;
  const double T0 = 300.0;
  const double rho0 = p0 / (gas.R * T0);
  std::vector<s2::Conservative> states;
  states.reserve(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const double y = mesh.centroid[3 * static_cast<std::size_t>(c) + 1];
    const s5::Prim q = make_prim(gas, rho0, du_dy * y, dv_dy * y, 0.0, p0);
    states.push_back(s5::conservative(q, gas));
  }
  s2::Diagnostics diag;
  op.residual(states, diag);

  const double tau_xy = gas.mu * du_dy;
  const double tau_yy = (4.0 / 3.0) * gas.mu * dv_dy;
  const double tau_n_expected = std::sqrt(tau_xy * tau_xy + tau_yy * tau_yy);
  const double tau_t_expected = std::fabs(tau_xy);
  bool seen_lower = false;
  for (const s5::WallMeasure& measure : op.wall_measures()) {
    if (measure.wall != 0) continue;
    seen_lower = true;
    CHECK_NEAR(measure.tau_n, tau_n_expected, 1e-10);
    CHECK_NEAR(tangential_wall_measure(measure, 0), tau_t_expected, 1e-10);
    CHECK(measure.tau_n > tangential_wall_measure(measure, 0));
  }
  CHECK(seen_lower);
}

// I-06: isothermal walls impose T_face = T_wall exactly and Q_w follows the
// hot-to-cold sign convention (positive leaves the fluid).
void test_isothermal_wall_sign() {
  const s5::Gas gas = make_gas();
  std::array<s5::BcType, 6> sides{};
  sides[0] = s5::BcType::Periodic;
  sides[1] = s5::BcType::Periodic;
  sides[2] = s5::BcType::NoSlipWall;
  sides[3] = s5::BcType::NoSlipWall;
  sides[4] = s5::BcType::Periodic;
  sides[5] = s5::BcType::Periodic;
  std::array<int, 6> wall_index{};
  wall_index.fill(-1);
  wall_index[2] = 0;
  wall_index[3] = 1;

  s5::Mesh mesh =
      s5::make_box_mesh(s5::uniform_box(1, 8, 1, 1.0, 1.0, 1.0, sides,
                                        wall_index));
  s5::WallGroup cold;
  cold.name = "cold";
  cold.isothermal = true;
  cold.T_wall = 300.0;
  s5::WallGroup hot;
  hot.name = "hot";
  hot.isothermal = true;
  hot.T_wall = 340.0;
  mesh.walls.push_back(cold);
  mesh.walls.push_back(hot);

  s5::Options opt;
  opt.gas = gas;
  s5::Operator op(mesh, gas, opt);

  const double rho = 1.2;
  const double ly = 1.0;
  std::vector<s2::Conservative> states;
  states.reserve(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const double y = mesh.centroid[3 * static_cast<std::size_t>(c) + 1];
    const double T = 300.0 + 40.0 * (y / ly);
    const double p = rho * gas.R * T;
    const s5::Prim q = make_prim(gas, rho, 0.0, 0.0, 0.0, p);
    states.push_back(s5::conservative(q, gas));
  }
  s2::Diagnostics diag;
  op.residual(states, diag);

  const std::vector<s5::WallMeasure>& wm = op.wall_measures();
  CHECK_EQ((long long)wm.size(), 2LL);
  bool seen_cold = false;
  bool seen_hot = false;
  for (const s5::WallMeasure& meas : wm) {
    CHECK(meas.isothermal);
    CHECK(meas.mass_flux == 0.0);
    CHECK(std::isfinite(meas.Q_w));
    if (meas.wall == 0) {
      seen_cold = true;
      CHECK(meas.T_face == 300.0);
      CHECK(meas.Q_w > 0.0);  // cold wall: heat leaves the hot fluid
    } else if (meas.wall == 1) {
      seen_hot = true;
      CHECK(meas.T_face == 340.0);
      CHECK(meas.Q_w < 0.0);  // hot wall: heat enters the colder fluid
    }
  }
  CHECK(seen_cold);
  CHECK(seen_hot);
}

// I-07: inadmissible states throw S5Error instead of being clipped/repaired.
void test_invalid_state_abort() {
  const s5::Gas gas = make_gas();
  const s5::BoxSpec spec =
      s5::uniform_box(4, 4, 1, 1.0, 1.0, 1.0, all_periodic());
  const s5::Mesh mesh = s5::make_box_mesh(spec);
  s5::Options opt;
  opt.gas = gas;
  s5::Operator op(mesh, gas, opt);

  const double T = 300.0;
  const double p = 101325.0;
  const double rho = p / (gas.R * T);
  const s5::Prim q = make_prim(gas, rho, 0.0, 0.0, 0.0, p);
  const std::vector<s2::Conservative> valid = uniform_states(mesh, gas, q);

  std::vector<s2::Conservative> negative_density = valid;
  negative_density[0].rho = -1.0;
  bool threw = false;
  s5::ErrCode code = s5::ErrCode::InvalidParameter;
  s2::Diagnostics diag_a;
  try {
    op.residual(negative_density, diag_a);
  } catch (const s5::S5Error& e) {
    threw = true;
    code = e.code;
  }
  CHECK(threw);
  CHECK(code == s5::ErrCode::NonPositiveState);

  std::vector<s2::Conservative> zero_pressure = valid;
  zero_pressure[0].rho = 1.2;
  zero_pressure[0].rho_u = 0.0;
  zero_pressure[0].rho_v = 0.0;
  zero_pressure[0].rho_w = 0.0;
  zero_pressure[0].rho_E = 0.0;
  threw = false;
  code = s5::ErrCode::InvalidParameter;
  s2::Diagnostics diag_b;
  try {
    op.residual(zero_pressure, diag_b);
  } catch (const s5::S5Error& e) {
    threw = true;
    code = e.code;
  }
  CHECK(threw);
  CHECK(code == s5::ErrCode::NonPositiveState);
}

void test_parallel_invalid_state_reports_first_cell_without_mutating_input() {
  const s5::Gas gas = make_gas();
  const s5::BoxSpec spec =
      s5::uniform_box(48, 48, 1, 1.0, 1.0, 1.0, all_periodic());
  const s5::Mesh mesh = s5::make_box_mesh(spec);
  s5::Options opt;
  opt.gas = gas;
  s5::Operator op(mesh, gas, opt);
  const double temperature = 300.0;
  const double pressure = 101325.0;
  const double density = pressure / (gas.R * temperature);
  const s5::Prim state = make_prim(gas, density, 0.0, 0.0, 0.0, pressure);
  std::vector<s2::Conservative> invalid = uniform_states(mesh, gas, state);
  invalid[17].rho = -1.0;
  invalid[5].rho = std::numeric_limits<double>::quiet_NaN();
  const std::vector<s2::Conservative> before = invalid;

  bool threw = false;
  s2::Diagnostics diag;
  try {
    (void)op.residual(invalid, diag);
  } catch (const s5::S5Error& error) {
    threw = true;
    CHECK(error.code == s5::ErrCode::NonFiniteState);
    CHECK(error.context.find("cell=5") != std::string::npos);
  }
  CHECK(threw);
  CHECK(invalid.size() == before.size());
  for (std::size_t cell = 0; cell < invalid.size(); ++cell) {
    CHECK(invalid[cell].rho == before[cell].rho ||
          (std::isnan(invalid[cell].rho) && std::isnan(before[cell].rho)));
    CHECK(invalid[cell].rho_u == before[cell].rho_u);
    CHECK(invalid[cell].rho_v == before[cell].rho_v);
    CHECK(invalid[cell].rho_w == before[cell].rho_w);
    CHECK(invalid[cell].rho_E == before[cell].rho_E);
  }
}

// I-11: a uniform freestream is preserved across subsonic inflow/outflow and
// farfield boundaries (the residual is roundoff-sized relative to the BC flux).
void test_uniform_freestream_bcs() {
  const s5::Gas gas = make_gas();
  std::array<s5::BcType, 6> sides{};
  sides[0] = s5::BcType::SubsonicInflow;
  sides[1] = s5::BcType::SubsonicOutflow;
  sides[2] = s5::BcType::Farfield;
  sides[3] = s5::BcType::Farfield;
  sides[4] = s5::BcType::Periodic;
  sides[5] = s5::BcType::Periodic;
  const s5::Mesh mesh =
      s5::make_box_mesh(s5::uniform_box(8, 4, 1, 1.0, 1.0, 1.0, sides));

  const double p = 101325.0;
  const double T = 300.0;
  const double u = 50.0;
  const double v = 0.0;
  const double w = 0.0;
  const double rho = p / (gas.R * T);

  s5::Options opt;
  opt.gas = gas;
  opt.inflow.p = p;
  opt.inflow.T = T;
  opt.inflow.u = u;
  opt.inflow.v = v;
  opt.inflow.w = w;
  opt.p_back = p;
  s5::Operator op(mesh, gas, opt);

  const s5::Prim q = make_prim(gas, rho, u, v, w, p);
  const std::vector<s2::Conservative> states = uniform_states(mesh, gas, q);

  s2::Diagnostics diag;
  const std::vector<s2::Flux>& r = op.residual(states, diag);

  double area_max = 0.0;
  for (const s2::FaceGeometry& f : mesh.faces)
    area_max = std::fmax(area_max, f.area);
  const double speed = std::sqrt(u * u + v * v + w * w);
  const double e0 = rho * (gas.cv() * T + 0.5 * (u * u + v * v + w * w));
  const double scale_mass = rho * speed * area_max;
  const double scale_momentum = (rho * speed * speed + p) * area_max;
  const double scale_energy = (e0 + p) * speed * area_max;
  CHECK(scale_mass > 0.0);
  CHECK(scale_momentum > 0.0);
  CHECK(scale_energy > 0.0);

  double worst = 0.0;
  for (const s2::Flux& f : r) {
    CHECK(std::isfinite(f.mass));
    CHECK(std::isfinite(f.mx));
    CHECK(std::isfinite(f.my));
    CHECK(std::isfinite(f.mz));
    CHECK(std::isfinite(f.energy));
    worst = std::fmax(worst, std::fabs(f.mass) / scale_mass);
    worst = std::fmax(worst, std::fabs(f.mx) / scale_momentum);
    worst = std::fmax(worst, std::fabs(f.my) / scale_momentum);
    worst = std::fmax(worst, std::fabs(f.mz) / scale_momentum);
    worst = std::fmax(worst, std::fabs(f.energy) / scale_energy);
  }
  CHECK(worst <= 1e-10);
}

}  // namespace s5test

int main() {
  s5test::test_uniform_quiescent_periodic();
  s5test::test_additive_identity();
  s5test::test_adiabatic_moving_wall();
  s5test::test_wall_tangential_traction_measure();
  s5test::test_isothermal_wall_sign();
  s5test::test_invalid_state_abort();
  s5test::test_parallel_invalid_state_reports_first_cell_without_mutating_input();
  s5test::test_uniform_freestream_bcs();

  if (s5test::failures == 0) {
    std::printf("ALL PASS s5_operator_tests\n");
    return 0;
  }
  std::printf("%d FAILURE(S) s5_operator_tests\n", s5test::failures);
  return 1;
}
