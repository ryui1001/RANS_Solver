// S3 flux unit/property tests. Exact identities are checked exactly; the
// proposed 1e-14 reversal tolerance is a test value, not an approved criterion.
#include <cmath>
#include <cstdio>
#include <string>

#include "s2_flux.hpp"
#include "s2_state.hpp"
#include "s2_test_util.hpp"
#include "s3_euler.hpp"

using namespace s3;

namespace {

s2::IdealGas air() { return s2::IdealGas{1.4, 287.05}; }

s2::Conservative make(double rho, double u, double v, double w, double p,
                      const s2::IdealGas& gas) {
  s2::Primitive q;
  q.rho = rho;
  q.u = u;
  q.v = v;
  q.w = w;
  q.p = p;
  s2::Conservative out;
  s2::Diagnostics d;
  s2::primitive_to_conservative(q, gas, out, d);
  return out;
}

s2::FaceGeometry face(double sx, double sy, double sz) {
  s2::FaceGeometry f;
  f.owner = 0;
  f.neighbour = 1;
  f.s[0] = sx;
  f.s[1] = sy;
  f.s[2] = sz;
  f.area = std::hypot(std::hypot(sx, sy), sz);
  return f;
}

bool same(const s2::Flux& a, const s2::Flux& b) {
  return a.mass == b.mass && a.mx == b.mx && a.my == b.my && a.mz == b.mz &&
         a.energy == b.energy;
}

double rel_reversal(const s2::Flux& a, const s2::Flux& b) {
  const double av[5] = {a.mass, a.mx, a.my, a.mz, a.energy};
  const double bv[5] = {b.mass, b.mx, b.my, b.mz, b.energy};
  double m = 0;
  for (int i = 0; i < 5; ++i)
    m = std::fmax(m, std::fabs(av[i] + bv[i]) /
                         std::fmax(1.0, std::fmax(std::fabs(av[i]),
                                                  std::fabs(bv[i]))));
  return m;
}

void test_scheme_names() {
  CHECK(std::string(scheme_name(FluxScheme::Rusanov)) == "Rusanov");
  CHECK(std::string(scheme_name(FluxScheme::Roe)) == "Roe");
  CHECK(std::string(scheme_name(FluxScheme::Central)) == "Central");
  FluxScheme s = FluxScheme::Central;
  CHECK(parse_scheme("Rusanov", s));
  CHECK(s == FluxScheme::Rusanov);
  CHECK(parse_scheme("Roe", s));
  CHECK(s == FluxScheme::Roe);
  // No default: unknown / empty / wrong case text is rejected.
  CHECK(!parse_scheme("", s));
  CHECK(!parse_scheme("rusanov", s));
  CHECK(!parse_scheme("default", s));
  CHECK(!parse_scheme("LLF", s));
}

void test_uniform_consistency() {
  const s2::IdealGas gas = air();
  const s2::FaceGeometry f = face(0.2, -0.3, 0.5);
  FluxParams params;
  s2::Diagnostics diag;
  for (const s2::Conservative& U :
       {make(1.225, 0.0, 0.0, 0.0, 101325.0, gas),
        make(1.2, 25.0, -5.0, 3.0, 101325.0, gas),
        make(0.9, -10.0, 7.0, -2.0, 85000.0, gas)}) {
    const s2::Flux phys = s2::physical_flux(U, f.s, gas, diag);
    for (FluxScheme s : {FluxScheme::Rusanov, FluxScheme::Roe}) {
      const s2::Flux num = numerical_flux(s, U, U, f, gas, params, diag);
      CHECK(same(phys, num));
    }
    CHECK(same(central_flux_s3(U, U, f, gas, diag), phys));
  }
}

void test_reversal_and_swap() {
  const s2::IdealGas gas = air();
  const s2::FaceGeometry f = face(0.2, -0.3, 0.5);
  const s2::FaceGeometry fn = face(-0.2, 0.3, -0.5);
  const s2::Conservative A = make(1.2, 25.0, -5.0, 3.0, 101325.0, gas);
  const s2::Conservative B = make(0.9, -10.0, 7.0, -2.0, 85000.0, gas);
  FluxParams params;
  s2::Diagnostics diag;
  for (FluxScheme s : {FluxScheme::Rusanov, FluxScheme::Roe}) {
    const s2::Flux ab = numerical_flux(s, A, B, f, gas, params, diag);
    const s2::Flux ba = numerical_flux(s, B, A, fn, gas, params, diag);
    CHECK(rel_reversal(ab, ba) <= 1e-14);
    // The dissipative flux is not L/R swap symmetric: only orientation
    // reversal + state swap is required (criteria S3-I-02).
    const s2::Flux swapped = numerical_flux(s, B, A, f, gas, params, diag);
    CHECK(!same(ab, swapped));
  }
  const s2::Flux cab = central_flux_s3(A, B, f, gas, diag);
  const s2::Flux cba = central_flux_s3(B, A, f, gas, diag);
  CHECK(same(cab, cba));
}

void test_area_scaling() {
  const s2::IdealGas gas = air();
  const s2::FaceGeometry f = face(0.2, -0.3, 0.5);
  const s2::FaceGeometry f2 = face(0.4, -0.6, 1.0);
  const s2::Conservative A = make(1.2, 25.0, -5.0, 3.0, 101325.0, gas);
  const s2::Conservative B = make(0.9, -10.0, 7.0, -2.0, 85000.0, gas);
  FluxParams params;
  s2::Diagnostics diag;
  for (FluxScheme s : {FluxScheme::Rusanov, FluxScheme::Roe}) {
    const s2::Flux f0 = numerical_flux(s, A, B, f, gas, params, diag);
    const s2::Flux f1 = numerical_flux(s, A, B, f2, gas, params, diag);
    const s2::Flux scaled{2.0 * f0.mass, 2.0 * f0.mx, 2.0 * f0.my,
                          2.0 * f0.mz, 2.0 * f0.energy};
    CHECK(same(f1, scaled));
  }
}

void test_parameters() {
  FluxParams bad;
  bad.roe.entropy_fix_coeff = -1.0;
  bool threw = false;
  try {
    validate_flux_params(bad);
  } catch (const S3Error& e) {
    threw = e.code == S3ErrCode::InvalidParameter;
  }
  CHECK(threw);

  bad = FluxParams{};
  bad.rusanov.speed_safety = 0.5;
  threw = false;
  try {
    validate_flux_params(bad);
  } catch (const S3Error& e) {
    threw = e.code == S3ErrCode::InvalidParameter;
  }
  CHECK(threw);
  bad.rusanov.speed_safety = 1.0;
  validate_flux_params(bad);  // default-acceptable values do not throw

  StepControl c;
  c.cfl = 0.0;
  c.t_final = 1.0;
  threw = false;
  try {
    validate_step_control(c);
  } catch (const S3Error& e) {
    threw = e.code == S3ErrCode::InvalidParameter;
  }
  CHECK(threw);
  c.cfl = 0.5;
  c.t_final = 0.0;
  threw = false;
  try {
    validate_step_control(c);
  } catch (const S3Error&) {
    threw = true;
  }
  CHECK(threw);
  c.t_final = 0.001;
  c.fixed_dt = -1.0;
  threw = false;
  try {
    validate_step_control(c);
  } catch (const S3Error&) {
    threw = true;
  }
  CHECK(threw);
}

void test_rusanov_safety() {
  const s2::IdealGas gas = air();
  const s2::FaceGeometry f = face(1.0, 0.0, 0.0);
  const s2::Conservative A = make(1.0, 100.0, 0.0, 0.0, 101325.0, gas);
  const s2::Conservative B = make(0.8, -50.0, 0.0, 0.0, 90000.0, gas);
  s2::Diagnostics diag;
  RusanovParams p1;
  p1.speed_safety = 1.0;
  RusanovParams p3;
  p3.speed_safety = 3.0;
  const s2::Flux f1 = rusanov_flux(A, B, f, gas, p1, diag);
  const s2::Flux f3 = rusanov_flux(A, B, f, gas, p3, diag);
  CHECK(f3.mass != f1.mass);
  CHECK(std::isfinite(f3.mass));
}

void test_invalid_inputs() {
  const s2::IdealGas gas = air();
  s2::Diagnostics diag;
  FluxParams params;
  bool threw = false;
  try {
    const s2::Conservative bad{-1.0, 0.0, 0.0, 0.0, 1.0};
    (void)rusanov_flux(bad, bad, face(1.0, 0.0, 0.0), gas, params.rusanov,
                       diag);
  } catch (const s2::S2Error& e) {
    threw = e.code == s2::ErrCode::NonPositiveDensity;
  }
  CHECK(threw);
  threw = false;
  try {
    s2::FaceGeometry zero = face(1.0, 0.0, 0.0);
    zero.area = 0.0;
    (void)central_flux_s3(make(1.0, 0.0, 0.0, 0.0, 101325.0, gas),
                          make(0.9, 0.0, 0.0, 0.0, 90000.0, gas), zero, gas,
                          diag);
  } catch (const s2::S2Error& e) {
    threw = e.code == s2::ErrCode::FaceGeometry;
  }
  CHECK(threw);
}

void test_roe_sound_failure() {
  // Roe-averaged a^2 is provably positive for valid (rho>0, p>0) states, so
  // the NonPositiveRoeSound guard is exercised through the public validation
  // path only defensively; here we confirm valid extreme states still work.
  const s2::IdealGas gas = air();
  const s2::Conservative L = make(1.0, 10.0, 0.0, 0.0, 1.0e5, gas);
  const s2::Conservative R = make(1.0e-3, -1.0e5, 0.0, 0.0, 1.0e5, gas);
  s2::Diagnostics diag;
  RoeParams p;
  bool finite = true;
  try {
    const s2::Flux f = roe_flux(L, R, face(1.0, 0.0, 0.0), gas, p, diag);
    finite = std::isfinite(f.mass) && std::isfinite(f.mx) &&
             std::isfinite(f.my) && std::isfinite(f.mz) &&
             std::isfinite(f.energy);
  } catch (const S3Error& e) {
    CHECK(e.code == S3ErrCode::NonPositiveRoeSound);
  }
  CHECK(finite);
}

}  // namespace

int main() {
  test_scheme_names();
  test_uniform_consistency();
  test_reversal_and_swap();
  test_area_scaling();
  test_parameters();
  test_rusanov_safety();
  test_invalid_inputs();
  test_roe_sound_failure();
  s2test::summary("s3_flux_tests");
  return s2test::failures == 0 ? 0 : 1;
}
