// S5 kernel unit tests: primitive round trip, Newtonian stress algebra (I-04),
// Fourier/Rusanov/viscous-flux construction and the G2 wall reconstruction.
#include <cmath>
#include <cstdio>
#include <cstring>

#include "s5_kernel.hpp"
#include "s5_blasius_metrics.hpp"
#include "s5_navier.hpp"

#define CHECK(cond) ::s5test::check((cond), #cond, __FILE__, __LINE__)
#define CHECK_NEAR(a, b, rel) \
  ::s5test::check_near((a), (b), (rel), #a " ~ " #b, __FILE__, __LINE__)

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

// Bitwise identity, treating +0 and -0 as the same numerical zero (the
// criteria document uses "bitwise, +-0 identified").
bool bitwise_double(double a, double b) {
  if (std::memcmp(&a, &b, sizeof(double)) == 0) return true;
  return a == 0.0 && b == 0.0;
}

bool bitwise_flux(const s2::Flux& a, const s2::Flux& b) {
  return bitwise_double(a.mass, b.mass) && bitwise_double(a.mx, b.mx) &&
         bitwise_double(a.my, b.my) && bitwise_double(a.mz, b.mz) &&
         bitwise_double(a.energy, b.energy);
}

s5::Gas test_gas() {
  s5::Gas g;
  g.gamma = 1.4;
  g.R = 287.05;
  g.mu = 1.8e-5;
  g.Pr = 0.72;
  g.kappa = g.mu * g.cp() / g.Pr;
  return g;
}

s5::Prim sample_prim() {
  s5::Prim w;
  w.rho = 1.234;
  w.u = 37.5;
  w.v = -12.25;
  w.w = 8.75;
  w.p = 98765.4;
  w.T = 280.0;
  w.a = 340.0;
  return w;
}

// to_conservative -> to_primitive must recover the primitive state.
void test_primitive_round_trip() {
  const s5::Gas gas = test_gas();
  const s5::Prim w = sample_prim();
  const s2::Conservative u = s5::detail::to_conservative(w, gas);
  const s5::Prim r = s5::detail::to_primitive(u, gas);
  CHECK_NEAR(r.rho, w.rho, 1e-13);
  CHECK_NEAR(r.u, w.u, 1e-13);
  CHECK_NEAR(r.v, w.v, 1e-13);
  CHECK_NEAR(r.w, w.w, 1e-13);
  CHECK_NEAR(r.p, w.p, 1e-13);
  CHECK_NEAR(r.T, w.p / (w.rho * gas.R), 1e-13);
  CHECK_NEAR(r.a, std::sqrt(gas.gamma * w.p / w.rho), 1e-13);
}

// I-04: tau_ij == tau_ji bitwise and the Stokes trace is zero to roundoff.
void test_stress_symmetry_and_trace() {
  double gu[3] = {0.7, -1.3, 2.1};
  double gv[3] = {0.4, 1.9, -0.6};
  double gw[3] = {-2.2, 0.8, 1.1};
  const double mu = 3.7e-4;
  double tau[3][3];
  s5::detail::stress_tensor(gu, gv, gw, mu, tau);

  for (int i = 0; i < 3; ++i)
    for (int j = i + 1; j < 3; ++j) {
      CHECK(bitwise_double(tau[i][j], tau[j][i]));
      CHECK(tau[i][j] != 0.0);  // non-trivial stencil
    }

  const double trace = tau[0][0] + tau[1][1] + tau[2][2];
  double tmax = 0.0;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      tmax = std::fmax(tmax, std::fabs(tau[i][j]));
  CHECK(std::fabs(trace) <= 1e-14 * std::fmax(1.0, tmax));
}

// Newtonian stress for a known simple shear: grad(u)_y is the only entry.
void test_stress_simple_shear() {
  const double shear = 2.5;
  const double mu = 1.8e-5;
  double gu[3] = {0.0, shear, 0.0};
  double gv[3] = {0.0, 0.0, 0.0};
  double gw[3] = {0.0, 0.0, 0.0};
  double tau[3][3];
  s5::detail::stress_tensor(gu, gv, gw, mu, tau);

  CHECK(tau[0][0] == 0.0);
  CHECK(tau[1][1] == 0.0);
  CHECK(tau[2][2] == 0.0);
  CHECK(tau[0][2] == 0.0);
  CHECK(tau[1][2] == 0.0);
  CHECK(tau[0][1] == mu * shear);
  CHECK(tau[1][0] == mu * shear);
}

// Wall shear keeps only the component of the traction tangent to the wall.
void test_tangential_traction_norm() {
  const double n[3] = {0.0, -1.0, 0.0};
  const double mixed[3] = {3.0, 4.0, 0.0};
  CHECK_NEAR(s5::detail::tangential_traction_norm(mixed, n), 3.0, 1e-14);

  const double pure_normal[3] = {0.0, 4.0, 0.0};
  CHECK_NEAR(s5::detail::tangential_traction_norm(pure_normal, n), 0.0, 1e-14);

  const double pure_tangent[3] = {3.0, 0.0, 4.0};
  CHECK_NEAR(s5::detail::tangential_traction_norm(pure_tangent, n), 5.0, 1e-14);
}

// The production Blasius sampler must turn interpolated tau_t into Cf; tau_n
// is deliberately different so using the full traction cannot pass.
void test_blasius_cf_uses_tangential_traction() {
  s5::Mesh mesh;
  mesh.bc = {s5::BcType::NoSlipWall, s5::BcType::NoSlipWall};
  mesh.face_centroid = {0.25, 0.0, 0.0, 0.75, 0.0, 0.0};
  std::vector<s5::WallMeasure> walls(2);
  walls[0].face = 0;
  walls[0].tau_n = 100.0;
  walls[0].tau_t = 2.0;
  walls[1].face = 1;
  walls[1].tau_n = 200.0;
  walls[1].tau_t = 4.0;

  const std::vector<double> x_samples{0.5};
  const s5::detail::BlasiusWallMetrics result =
      s5::detail::blasius_wall_metrics(mesh, walls, x_samples, 10.0);
  CHECK(result.cf.size() == 1);
  CHECK_NEAR(result.cf[0], 0.3, 1e-14);
  CHECK_NEAR(result.tau_mean, 3.0, 1e-14);
}

// A wall measure that points outside the mesh is corrupted input, not a
// non-wall sample to silently omit from the plate metrics.
void test_blasius_wall_metrics_rejects_invalid_face_or_geometry() {
  s5::Mesh mesh;
  mesh.bc = {s5::BcType::NoSlipWall};
  mesh.face_centroid = {0.5, 0.0, 0.0};
  std::vector<s5::WallMeasure> walls(1);
  walls[0].tau_t = 2.0;

  const int invalid_faces[] = {-1, 1};  // Valid ids are [0, mesh.bc.size()).
  for (int face : invalid_faces) {
    walls[0].face = face;
    bool rejected = false;
    try {
      (void)s5::detail::blasius_wall_metrics(mesh, walls, {0.5}, 10.0);
    } catch (const s5::S5Error& error) {
      rejected = error.code == s5::ErrCode::InvalidMesh;
    }
    CHECK(rejected);
  }

  walls[0].face = 0;
  mesh.face_centroid.pop_back();
  bool rejected = false;
  try {
    (void)s5::detail::blasius_wall_metrics(mesh, walls, {0.5}, 10.0);
  } catch (const s5::S5Error& error) {
    rejected = error.code == s5::ErrCode::InvalidMesh;
  }
  CHECK(rejected);
}

// G2 wall derivative is exact for a quadratic sampled through cell averages.
void test_wall_derivative_quadratic() {
  const double c0 = 0.5;
  const double c1 = 1.5;
  const double c2 = 0.8;
  const double d1 = 0.1;
  const double d2 = 0.3;
  const double h1 = 2.0 * d1;
  const double h2 = 2.0 * (d2 - h1);
  CHECK(h1 > 0.0);
  CHECK(h2 > 0.0);
  // Cell 1 spans [0,h1], cell 2 spans [h1,h1+h2]; both averages are analytic.
  const double phi1 = c0 + c1 * (0.5 * h1) + c2 * (h1 * h1 / 3.0);
  const double phi2 =
      c0 + c1 * (h1 + 0.5 * h2) +
      c2 * (h1 * h1 + h1 * h2 + h2 * h2 / 3.0);
  const double b =
      s5::detail::wall_derivative(c0, phi1, d1, phi2, d2, true);
  CHECK_NEAR(b, c1, 1e-13);
}

// Identical left/right states: Rusanov dissipation vanishes exactly.
void test_rusanov_uniform_equals_physical() {
  const s5::Gas gas = test_gas();
  const s5::Prim w = sample_prim();
  const s2::Conservative u = s5::detail::to_conservative(w, gas);

  s2::FaceGeometry face;
  face.owner = 0;
  face.neighbour = 1;
  face.s[0] = 1.7;
  face.s[1] = -0.9;
  face.s[2] = 0.6;
  face.area = std::sqrt(1.7 * 1.7 + 0.9 * 0.9 + 0.6 * 0.6);

  const s2::Flux numerical = s5::detail::rusanov(u, w, u, w, face);
  const s2::Flux physical = s5::detail::physical(u, w, face.s);
  CHECK(bitwise_flux(numerical, physical));
}

// Rusanov must be homogeneous in face area: f(A) = A * f(1) for the same unit
// normal.  The dissipation term must carry face.area exactly like S3's
// scale = 0.5*area*wave; omitting it breaks dimensional consistency on every
// non-unit-area boundary face (the M1 defect found by review).
void test_rusanov_area_scaling() {
  const s5::Gas gas = test_gas();
  s5::Prim wl = sample_prim();
  s5::Prim wr = sample_prim();
  wr.rho *= 0.8;
  wr.u += 5.0;
  wr.p *= 0.9;
  wr.T = wr.p / (wr.rho * gas.R);
  wr.a = std::sqrt(gas.gamma * wr.p / wr.rho);
  const s2::Conservative ul = s5::detail::to_conservative(wl, gas);
  const s2::Conservative ur = s5::detail::to_conservative(wr, gas);

  const double n[3] = {0.6, -0.48, 0.64};
  const double A = 2.75;
  s2::FaceGeometry f1;
  f1.owner = 0;
  f1.neighbour = 1;
  f1.s[0] = n[0];
  f1.s[1] = n[1];
  f1.s[2] = n[2];
  f1.area = 1.0;
  s2::FaceGeometry fa = f1;
  fa.s[0] = A * n[0];
  fa.s[1] = A * n[1];
  fa.s[2] = A * n[2];
  fa.area = A;

  const s2::Flux g1 = s5::detail::rusanov(ul, wl, ur, wr, f1);
  const s2::Flux ga = s5::detail::rusanov(ul, wl, ur, wr, fa);
  CHECK_NEAR(ga.mass, A * g1.mass, 1e-12);
  CHECK_NEAR(ga.mx, A * g1.mx, 1e-12);
  CHECK_NEAR(ga.my, A * g1.my, 1e-12);
  CHECK_NEAR(ga.mz, A * g1.mz, 1e-12);
  CHECK_NEAR(ga.energy, A * g1.energy, 1e-12);
}

// The viscous mass flux is exactly +0.0 (no penetration) and finite.
void test_visc_flux_mass_zero() {
  const s5::Gas gas = test_gas();
  const double n[3] = {0.6, -0.48, 0.64};
  double gu[3] = {0.1, -0.2, 0.3};
  double gv[3] = {-0.4, 0.5, -0.6};
  double gw[3] = {0.7, -0.8, 0.9};
  double gT[3] = {2.0, -1.0, 0.5};
  const s2::Flux fv = s5::detail::visc_flux(n, 1.7, gu, gv, gw, gT, 3.2, -1.4,
                                            0.5, gas);
  CHECK(fv.mass == 0.0);
  CHECK(!std::signbit(fv.mass));
  CHECK(s5::detail::finite_flux(fv));
}

// Remaining kernel outputs must stay finite on a valid input (the exact
// adiabatic heat-flux construction belongs to the operator test).
void test_kernels_finite() {
  const double b2 =
      s5::detail::wall_derivative(300.0, 301.0, 0.01, 302.0, 0.03, true);
  const double b1 = s5::detail::wall_derivative(300.0, 301.0, 0.01, 0.0, 0.0,
                                                false);
  CHECK(std::isfinite(b2));
  CHECK(std::isfinite(b1));

  const s5::Gas gas = test_gas();
  const double n[3] = {0.0, 1.0, 0.0};
  double gu[3] = {0.2, 0.0, -0.4};
  double gv[3] = {0.0, 0.0, 0.0};
  double gw[3] = {0.1, 0.0, 0.3};
  double gT[3] = {0.0, 5.0, 0.0};
  const s2::Flux fv =
      s5::detail::visc_flux(n, 2.0, gu, gv, gw, gT, 0.0, 0.0, 0.0, gas);
  CHECK(s5::detail::finite_flux(fv));
}

}  // namespace s5test

int main() {
  using s5test::test_primitive_round_trip;
  using s5test::test_stress_symmetry_and_trace;
  using s5test::test_stress_simple_shear;
  using s5test::test_tangential_traction_norm;
  using s5test::test_blasius_cf_uses_tangential_traction;
  using s5test::test_blasius_wall_metrics_rejects_invalid_face_or_geometry;
  using s5test::test_wall_derivative_quadratic;
  using s5test::test_rusanov_uniform_equals_physical;
  using s5test::test_rusanov_area_scaling;
  using s5test::test_visc_flux_mass_zero;
  using s5test::test_kernels_finite;
  test_primitive_round_trip();
  test_stress_symmetry_and_trace();
  test_stress_simple_shear();
  test_tangential_traction_norm();
  test_blasius_cf_uses_tangential_traction();
  test_blasius_wall_metrics_rejects_invalid_face_or_geometry();
  test_wall_derivative_quadratic();
  test_rusanov_uniform_equals_physical();
  test_rusanov_area_scaling();
  test_visc_flux_mass_zero();
  test_kernels_finite();

  if (s5test::failures == 0) {
    std::printf("ALL PASS s5_kernel_tests\n");
    return 0;
  }
  std::printf("%d FAILURE(S) s5_kernel_tests\n", s5test::failures);
  return 1;
}
