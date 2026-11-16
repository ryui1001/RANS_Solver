// S4-A-02 nonlinear isentropic simple wave reference case unit tests.
// Pins exact solution properties:
// 1. t=0 identity: matches the analytic initial simple-wave condition bitwise/1e-15.
// 2. Characteristic residual < 1e-14: x0 + (u + c) * t == x_unwrapped.
// 3. Periodic continuity: solution is periodic across x + k*Lx within 1e-14.
// 4. Riemann invariant conservation: J- = u - 2*c/(gamma-1) is constant to < 1e-14.
#include <cmath>
#include <cstdio>
#include <vector>

#include "s2_test_util.hpp"
#include "s3_euler.hpp"

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kGamma = 1.4;
constexpr double kP0 = 101325.0;
constexpr double kRho0 = 1.225;
constexpr double kLx = 1.0;
constexpr double kEps = 1e-4;

double sound_speed(double p, double rho) {
  return std::sqrt(kGamma * p / rho);
}

void test_t0_identity() {
  const double c0 = sound_speed(kP0, kRho0);
  const double u_amp = kEps * kP0 / (kRho0 * c0);
  const double k = 2.0 * kPi / kLx;

  const double xs[] = {0.0, 0.05, 0.1, 0.25, 0.333, 0.5, 0.75, 0.9, 0.999};
  for (double x : xs) {
    const s3::V5NonlinearResult res =
        s3::v5_nonlinear_exact(x, 0.0, kEps, kRho0, kP0, kLx, kGamma);
    CHECK(res.iterations == 0);
    CHECK(std::fabs(res.F) < 1e-15);
    CHECK(std::fabs(res.x0 - x) < 1e-15);

    const double u0_expected = u_amp * std::cos(k * x);
    const double c0_expected = c0 + 0.5 * (kGamma - 1.0) * u0_expected;
    const double c_ratio = c0_expected / c0;
    const double rho0_expected =
        kRho0 * std::pow(c_ratio, 2.0 / (kGamma - 1.0));
    const double p0_expected =
        kP0 * std::pow(c_ratio, 2.0 * kGamma / (kGamma - 1.0));

    CHECK(std::fabs(res.state.u - u0_expected) < 1e-15);
    CHECK(std::fabs(res.state.rho - rho0_expected) < 1e-15);
    CHECK(std::fabs(res.state.p - p0_expected) < 1e-14);
    CHECK(res.state.v == 0.0);
    CHECK(res.state.w == 0.0);
  }
}

void test_characteristic_residual() {
  const double c0 = sound_speed(kP0, kRho0);
  const double T = kLx / c0;

  const double times[] = {0.0, 0.1 * T, 0.25 * T, 0.5 * T, 0.75 * T, 1.0 * T};
  const double xs[] = {0.0, 0.07, 0.15, 0.25, 0.42, 0.5, 0.68, 0.75, 0.89, 0.999};

  for (double t : times) {
    for (double x : xs) {
      const s3::V5NonlinearResult res =
          s3::v5_nonlinear_exact(x, t, kEps, kRho0, kP0, kLx, kGamma);
      CHECK(std::fabs(res.F) < 1e-14);

      // Independent check from returned state:
      const double c = sound_speed(res.state.p, res.state.rho);
      const double char_x = res.x0 + (res.state.u + c) * t;
      const double residual = std::fabs(char_x - x);
      CHECK(residual < 1e-14);
    }
  }
}

void test_periodic_continuity() {
  const double c0 = sound_speed(kP0, kRho0);
  const double T = kLx / c0;

  const double times[] = {0.25 * T, 0.5 * T, 1.0 * T};
  const double xs[] = {0.0, 0.1, 0.25, 0.5, 0.75, 0.9};

  for (double t : times) {
    for (double x : xs) {
      const s3::V5NonlinearResult r1 =
          s3::v5_nonlinear_exact(x, t, kEps, kRho0, kP0, kLx, kGamma);
      const s3::V5NonlinearResult r2 =
          s3::v5_nonlinear_exact(x + kLx, t, kEps, kRho0, kP0, kLx, kGamma);
      const s3::V5NonlinearResult r3 =
          s3::v5_nonlinear_exact(x - kLx, t, kEps, kRho0, kP0, kLx, kGamma);

      CHECK(std::fabs(r1.state.rho - r2.state.rho) < 1e-14);
      CHECK(std::fabs(r1.state.u - r2.state.u) < 1e-14);
      CHECK(std::fabs(r1.state.p - r2.state.p) < 1e-14);

      CHECK(std::fabs(r1.state.rho - r3.state.rho) < 1e-14);
      CHECK(std::fabs(r1.state.u - r3.state.u) < 1e-14);
      CHECK(std::fabs(r1.state.p - r3.state.p) < 1e-14);
    }
    // Boundary match: x = 0.0 vs x = 1.0
    const s3::V5NonlinearResult r0 =
        s3::v5_nonlinear_exact(0.0, t, kEps, kRho0, kP0, kLx, kGamma);
    const s3::V5NonlinearResult rL =
        s3::v5_nonlinear_exact(kLx, t, kEps, kRho0, kP0, kLx, kGamma);
    CHECK(std::fabs(r0.state.rho - rL.state.rho) < 1e-14);
    CHECK(std::fabs(r0.state.u - rL.state.u) < 1e-14);
    CHECK(std::fabs(r0.state.p - rL.state.p) < 1e-14);
  }
}

void test_riemann_invariant_conservation() {
  const double c0 = sound_speed(kP0, kRho0);
  const double T = kLx / c0;
  const double J_minus_expected = -2.0 * c0 / (kGamma - 1.0);
  const double s0_expected = kP0 / std::pow(kRho0, kGamma);

  const double times[] = {0.0, 0.2 * T, 0.5 * T, 0.8 * T, 1.0 * T};
  const int nx = 100;
  for (double t : times) {
    for (int i = 0; i < nx; ++i) {
      const double x = (static_cast<double>(i) + 0.5) / static_cast<double>(nx);
      const s3::V5NonlinearResult res =
          s3::v5_nonlinear_exact(x, t, kEps, kRho0, kP0, kLx, kGamma);

      // Using exact speed of sound c stored in primitive state (a):
      const double c = res.state.a;
      const double J_minus = res.state.u - 2.0 * c / (kGamma - 1.0);
      CHECK(std::fabs(J_minus - J_minus_expected) /
                std::fabs(J_minus_expected) <
            1e-14);
      CHECK(std::fabs(J_minus - J_minus_expected) < 1e-12);

      // Also verify via EOS sound_speed sqrt(gamma * p / rho) to machine precision:
      const double c_eos = sound_speed(res.state.p, res.state.rho);
      const double J_eos = res.state.u - 2.0 * c_eos / (kGamma - 1.0);
      CHECK(std::fabs(J_eos - J_minus_expected) / std::fabs(J_minus_expected) <
            1e-14);

      const double s = res.state.p / std::pow(res.state.rho, kGamma);
      CHECK(std::fabs(s - s0_expected) / s0_expected < 1e-14);
    }
  }
}

void test_error_handling() {
  // Invalid parameters
  bool threw = false;
  try {
    (void)s3::v5_nonlinear_exact(0.5, 0.0, -1e-4);
  } catch (const s3::S3Error& e) {
    threw = (e.code == s3::S3ErrCode::InvalidParameter);
  }
  CHECK(threw);

  // Characteristic crossing (huge amplitude shock formation)
  threw = false;
  try {
    // Large amplitude eps = 0.5 at t = 0.1s -> characteristics cross
    (void)s3::v5_nonlinear_exact(0.5, 0.1, 0.5);
  } catch (const s3::S3Error& e) {
    threw = (e.code == s3::S3ErrCode::StepAbort);
  }
  CHECK(threw);
}

}  // namespace

int main() {
  test_t0_identity();
  test_characteristic_residual();
  test_periodic_continuity();
  test_riemann_invariant_conservation();
  test_error_handling();
  s2test::summary("s4_v5_nonlinear_tests");
  return s2test::failures == 0 ? 0 : 1;
}
