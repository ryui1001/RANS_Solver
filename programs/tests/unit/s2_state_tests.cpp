// S2 state/EOS unit tests. Proposed tolerances are 1e-14 relative and are not
// approved numerical criteria; exact identities are checked exactly.
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <string>

#include "s2_state.hpp"
#include "s2_test_util.hpp"

using namespace s2;

namespace {

bool catches(const std::function<void()>& fn, ErrCode want) {
  try {
    fn();
  } catch (const S2Error& e) {
    return e.code == want;
  }
  return false;
}

void test_gas() {
  IdealGas air;
  CHECK(valid_gas(air));
  IdealGas bad = air;
  bad.gamma = 1.0;
  CHECK(!valid_gas(bad));
  bad = air;
  bad.R = 0.0;
  CHECK(!valid_gas(bad));
  bad = air;
  bad.gamma = std::numeric_limits<double>::quiet_NaN();
  CHECK(!valid_gas(bad));
  bad = air;
  bad.R = std::numeric_limits<double>::infinity();
  CHECK(!valid_gas(bad));
}

void test_roundtrip() {
  const IdealGas gas{1.4, 287.05};
  Primitive w;
  w.rho = 1.225;
  w.u = 30.0;
  w.v = -12.5;
  w.w = 4.0;
  w.p = 101325.0;
  Conservative u;
  Diagnostics diag;
  primitive_to_conservative(w, gas, u, diag);
  CHECK(diag.ok());
  CHECK_EQ(u.rho, w.rho);
  CHECK_EQ(u.rho_u, w.rho * w.u);
  const double expected_e = w.p / ((gas.gamma - 1.0) * w.rho) +
                            0.5 * (w.u * w.u + w.v * w.v + w.w * w.w);
  CHECK_NEAR(u.rho_E, w.rho * expected_e, 1e-14);

  Primitive back;
  conservative_to_primitive(u, gas, back, diag);
  CHECK(diag.ok());
  CHECK_NEAR(back.rho, w.rho, 1e-14);
  CHECK_NEAR(back.u, w.u, 1e-14);
  CHECK_NEAR(back.v, w.v, 1e-14);
  CHECK_NEAR(back.w, w.w, 1e-14);
  CHECK_NEAR(back.p, w.p, 1e-14);
  CHECK_NEAR(back.T, w.p / (w.rho * gas.R), 1e-14);
  CHECK_NEAR(back.a, std::sqrt(gas.gamma * w.p / w.rho), 1e-14);
  CHECK(back.T > 0.0);
  CHECK(back.a > 0.0);
}

void test_tiny_positive() {
  const IdealGas gas{1.4, 287.05};
  Primitive w;
  w.rho = 1e-300;
  w.p = 1e-300;
  Conservative u;
  Diagnostics diag;
  primitive_to_conservative(w, gas, u, diag);
  CHECK(diag.ok());
  CHECK(u.rho_E > 0.0);
  Primitive back;
  conservative_to_primitive(u, gas, back, diag);
  CHECK(diag.ok());
  CHECK_NEAR(back.rho, w.rho, 1e-14);
  CHECK_NEAR(back.p, w.p, 1e-14);
  CHECK(back.rho > 0.0);
  CHECK(back.p > 0.0);
}

void test_invalid_primitive() {
  const IdealGas gas{1.4, 287.05};
  Primitive good;
  good.rho = 1.2;
  good.u = 10.0;
  good.v = 0.0;
  good.w = 0.0;
  good.p = 100000.0;

  Diagnostics diag;
  Primitive zero_density = good;
  zero_density.rho = 0.0;
  Conservative out;
  out.rho = -999.0;
  CHECK(catches([&] { primitive_to_conservative(zero_density, gas, out, diag); },
                ErrCode::NonPositiveDensity));
  CHECK_EQ(out.rho, -999.0);  // no repair/clipping of output

  Primitive neg_density = good;
  neg_density.rho = -1.0;
  CHECK(catches([&] { primitive_to_conservative(neg_density, gas, out, diag); },
                ErrCode::NonPositiveDensity));

  Primitive zero_p = good;
  zero_p.p = 0.0;
  CHECK(catches([&] { primitive_to_conservative(zero_p, gas, out, diag); },
                ErrCode::NonPositivePressure));

  Primitive neg_p = good;
  neg_p.p = -3.0;
  CHECK(catches([&] { primitive_to_conservative(neg_p, gas, out, diag); },
                ErrCode::NonPositivePressure));

  Primitive nan = good;
  nan.u = std::numeric_limits<double>::quiet_NaN();
  CHECK(catches([&] { primitive_to_conservative(nan, gas, out, diag); },
                ErrCode::NonFiniteState));

  Primitive inf = good;
  inf.rho = std::numeric_limits<double>::infinity();
  CHECK(catches([&] { primitive_to_conservative(inf, gas, out, diag); },
                ErrCode::NonFiniteState));

  IdealGas bad_gas = gas;
  bad_gas.R = -1.0;
  CHECK(catches([&] { primitive_to_conservative(good, bad_gas, out, diag); },
                ErrCode::InvalidGas));

  CHECK(diag.nonpositive_density == 2);
  CHECK(diag.nonpositive_pressure == 2);
  CHECK(diag.nonfinite == 2);
  CHECK(diag.invalid_gas == 1);
}

void test_invalid_conservative() {
  const IdealGas gas{1.4, 287.05};
  Conservative u;
  u.rho = 1.0;
  u.rho_E = 0.0;  // p == 0 exactly for u=v=w=0
  Primitive out;
  out.rho = -999.0;
  Diagnostics diag;
  CHECK(catches([&] { conservative_to_primitive(u, gas, out, diag); },
                ErrCode::NonPositivePressure));
  CHECK_EQ(out.rho, -999.0);

  // same p == 0 case again, now after reset
  u = Conservative{};
  u.rho = 1.0;
  CHECK(catches([&] { conservative_to_primitive(u, gas, out, diag); },
                ErrCode::NonPositivePressure));

  // negative density
  u = Conservative{};
  u.rho = -2.0;
  u.rho_E = 1.0;
  CHECK(catches([&] { conservative_to_primitive(u, gas, out, diag); },
                ErrCode::NonPositiveDensity));

  // non-finite rho_u
  u = Conservative{};
  u.rho = 1.0;
  u.rho_u = std::numeric_limits<double>::infinity();
  u.rho_E = 1.0;
  CHECK(catches([&] { conservative_to_primitive(u, gas, out, diag); },
                ErrCode::NonFiniteState));

  // validate_conservative records a cell location without throwing.
  Diagnostics d2;
  CHECK(!validate_conservative(u, gas, d2, 7));
  CHECK_EQ(d2.first_cell, (long long)7);
  CHECK_EQ(d2.nonfinite, (long long)1);
}

}  // namespace

int main() {
  test_gas();
  test_roundtrip();
  test_tiny_positive();
  test_invalid_primitive();
  test_invalid_conservative();
  s2test::summary("s2_state_tests");
  return s2test::failures == 0 ? 0 : 1;
}
