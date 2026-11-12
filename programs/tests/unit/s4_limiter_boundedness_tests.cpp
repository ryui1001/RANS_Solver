// S4-C-01 (Revision 2): scalar periodic advection with MUSCL2 + VK-eps.
//
// C-01a: smooth bump at N=64/128/256. Bounds are the exact-solution max/min,
//        Q = max_x |q0''(x)| evaluated from the analytic initial condition.
// C-01b: square wave at N=64/128, q_max=1, q_min=0, Q=1/h.
// Gate: C_obs(N) <= 1.0 and ov(2N) <= 0.75*ov(N) + 1e-14.
//
// The face value calls the same production limiter function used by the Euler
// reconstruction; this test does not duplicate the limiter formula.
#include <cmath>
#include <cstdio>
#include <vector>

#include "s2_test_util.hpp"
#include "s3_euler.hpp"
#include "s3_reconstruct.hpp"

namespace {

double bump(double x) {
  const double z = (x - 0.5) / 0.12;
  return 0.5 + 0.5 * std::exp(-z * z);
}

double bump_min() { return bump(0.0); }

double bump_curvature_max() {
  const int n = 1000000;
  double qmax = 0.0;
  for (int i = 0; i <= n; ++i) {
    const double x = static_cast<double>(i) / static_cast<double>(n);
    const double z = (x - 0.5) / 0.12;
    const double d2 =
        0.5 * std::exp(-z * z) * (4.0 * z * z - 2.0) / (0.12 * 0.12);
    qmax = std::fmax(qmax, std::fabs(d2));
  }
  return qmax;
}

double square_wave(double x) {
  return (x > 0.25 && x < 0.75) ? 1.0 : 0.0;
}

struct Result {
  int n = 0;
  double h = 0.0, q_max = 0.0, q_min = 0.0, Q = 0.0;
  double ov = 0.0, C_obs = 0.0;
  double min0 = 0.0, max0 = 0.0, min1 = 0.0, max1 = 0.0;
  double min_ratio = 1.0, max_ratio = 1.0;
  double TV0 = 0.0, TV1 = 0.0;
};

Result run_case(int n, double t_final, bool square) {
  const double dx = 1.0 / static_cast<double>(n);
  std::vector<double> q(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    const double x = (static_cast<double>(i) + 0.5) * dx;
    q[static_cast<std::size_t>(i)] = square ? square_wave(x) : bump(x);
  }
  Result b;
  b.n = n;
  b.h = dx;
  b.q_max = 1.0;
  b.q_min = square ? 0.0 : bump_min();
  b.Q = square ? 1.0 / dx : bump_curvature_max();
  b.min0 = b.max0 = q[0];
  for (double x : q) {
    b.min0 = std::fmin(b.min0, x);
    b.max0 = std::fmax(b.max0, x);
  }
  for (int i = 0; i < n; ++i) {
    const int ip = (i + 1) % n;
    b.TV0 += std::fabs(q[static_cast<std::size_t>(ip)] -
                       q[static_cast<std::size_t>(i)]);
  }

  auto residual = [&](const std::vector<double>& s) {
    std::vector<double> g(static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
      const int im = (i + n - 1) % n;
      const int ip = (i + 1) % n;
      g[static_cast<std::size_t>(i)] =
          (s[static_cast<std::size_t>(ip)] -
           s[static_cast<std::size_t>(im)]) / (2.0 * dx);
    }
    std::vector<double> flux(static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
      const int im = (i + n - 1) % n;
      const int ip = (i + 1) % n;
      const double qc = s[static_cast<std::size_t>(i)];
      const double qn = s[static_cast<std::size_t>(ip)];
      const double qup = s[static_cast<std::size_t>(im)];
      flux[static_cast<std::size_t>(i)] = s3::detail::muscl2_component_lim(
          qc, qn, &qup, g[static_cast<std::size_t>(i)], 0.5 * dx, dx,
          s3::Limiter::VenkatakrishnanEps, 1.0, true);
    }
    std::vector<double> r(static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
      const int im = (i + n - 1) % n;
      r[static_cast<std::size_t>(i)] =
          -(flux[static_cast<std::size_t>(i)] -
            flux[static_cast<std::size_t>(im)]) / dx;
    }
    return r;
  };

  const double cfl = 0.4;
  const double dt0 = cfl * dx;
  double t = 0.0;
  while (t < t_final) {
    double dt = dt0;
    if (t + dt > t_final) dt = t_final - t;
    const std::vector<double> r0 = residual(q);
    std::vector<double> u1(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i)
      u1[static_cast<std::size_t>(i)] =
          q[static_cast<std::size_t>(i)] + dt * r0[static_cast<std::size_t>(i)];
    const std::vector<double> r1 = residual(u1);
    for (int i = 0; i < n; ++i)
      q[static_cast<std::size_t>(i)] =
          0.5 * q[static_cast<std::size_t>(i)] +
          0.5 * (u1[static_cast<std::size_t>(i)] +
                 dt * r1[static_cast<std::size_t>(i)]);
    t += dt;
  }

  b.min1 = b.max1 = q[0];
  for (double x : q) {
    b.min1 = std::fmin(b.min1, x);
    b.max1 = std::fmax(b.max1, x);
  }
  for (int i = 0; i < n; ++i) {
    const int ip = (i + 1) % n;
    b.TV1 += std::fabs(q[static_cast<std::size_t>(ip)] -
                       q[static_cast<std::size_t>(i)]);
  }
  b.ov = std::fmax(0.0, std::fmax(b.max1 - b.q_max, b.q_min - b.min1));
  b.C_obs = b.ov / (dx * dx * b.Q);
  b.min_ratio = b.min1 / b.min0;
  b.max_ratio = b.max1 / b.max0;
  return b;
}

void print_row(const char* label, const Result& b, double prev_ov,
               bool first) {
  const double decay = first ? 0.0 : b.ov / prev_ov;
  std::printf("%s n=%d h=%.17g Q=%.17g ov=%.17g C_obs=%.17g "
              "min0=%.17g max0=%.17g min1=%.17g max1=%.17g "
              "min_ratio=%.17g max_ratio=%.17g TV0=%.17g TV1=%.17g "
              "ov_ratio=%.17g\n",
              label, b.n, b.h, b.Q, b.ov, b.C_obs, b.min0, b.max0, b.min1,
              b.max1, b.min_ratio, b.max_ratio, b.TV0, b.TV1, decay);
}

void check_case(const char* label, bool square, const std::vector<int>& ns) {
  double prev_ov = 0.0;
  bool first = true;
  for (int n : ns) {
    const Result b = run_case(n, 1.0, square);
    print_row(label, b, prev_ov, first);
    CHECK(b.C_obs <= 1.0);
    if (!first) CHECK(b.ov <= 0.75 * prev_ov + 1e-14);
    prev_ov = b.ov;
    first = false;
  }
}

}  // namespace

int main() {
  check_case("smooth_bump", false, {64, 128, 256});
  check_case("square_wave", true, {64, 128});
  s2test::summary("s4_limiter_boundedness_tests");
  return s2test::failures == 0 ? 0 : 1;
}
