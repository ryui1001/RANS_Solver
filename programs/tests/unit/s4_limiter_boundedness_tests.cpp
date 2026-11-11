// S4-C-01: scalar periodic advection with MUSCL2 + Venkatakrishnan limiter.
//
// The test uses the same limiter and face-normal reconstruction rule as the
// production Euler reconstruction on a 1D periodic scalar field. A smooth bump
// is advanced for one period with SSP-RK2. The limiter must not create a new
// extremum: min/max stay inside the initial cell-average band to 1e-12.
#include <cmath>
#include <cstdio>
#include <vector>

#include "s2_test_util.hpp"
#include "s3_euler.hpp"
#include "s3_reconstruct.hpp"

namespace {

struct Bounds {
  double min_ratio = 1.0;
  double max_ratio = 1.0;
  bool new_extremum = false;
  int n = 0;
  double min0 = 0.0, max0 = 0.0;
  double min1 = 0.0, max1 = 0.0;
};

double wrap(double x) {
  x -= std::floor(x);
  return x < 0.0 ? x + 1.0 : x;
}

double initial_bump(double x) {
  const double z = (x - 0.5) / 0.12;
  // A positive bump (min 0.5, max 1.0) so the max-principle ratio is not
  // dominated by roundoff against an exponentially small initial minimum.
  return 0.5 + 0.5 * std::exp(-z * z);
}

// One face value with the face-normal limiter. `d` is the signed distance from
// the cell centroid to the face measured along `n`. `qup` is the upwind cell
// state; bounding the ratio by both differences preserves the scalar max
// principle while keeping a linear field exact (both ratios are 2).
double limited_face(double qc, double qn, double qup, double g, double d) {
  const double denom = g * d;
  if (denom == 0.0) return qc;
  double r = (qn - qc) / denom;
  r = std::fmin(r, (qc - qup) / denom);
  return qc + s3::detail::venkatakrishnan_limiter(r) * denom;
}

std::vector<double> residual(const std::vector<double>& q, double dx) {
  const int n = static_cast<int>(q.size());
  std::vector<double> g(static_cast<std::size_t>(n), 0.0);
  for (int i = 0; i < n; ++i) {
    const int im = (i + n - 1) % n;
    const int ip = (i + 1) % n;
    g[static_cast<std::size_t>(i)] =
        (q[static_cast<std::size_t>(ip)] - q[static_cast<std::size_t>(im)]) /
        (2.0 * dx);
  }
  std::vector<double> flux(static_cast<std::size_t>(n), 0.0);
  for (int i = 0; i < n; ++i) {
    const int ip = (i + 1) % n;
    const int im = (i + n - 1) % n;
    const double qc = q[static_cast<std::size_t>(i)];
    const double qn = q[static_cast<std::size_t>(ip)];
    const double qup = q[static_cast<std::size_t>(im)];
    const double qL = limited_face(qc, qn, qup,
                                   g[static_cast<std::size_t>(i)], 0.5 * dx);
    flux[static_cast<std::size_t>(i)] = qL;  // upwind speed +1
  }
  std::vector<double> r(static_cast<std::size_t>(n), 0.0);
  for (int i = 0; i < n; ++i) {
    const int im = (i + n - 1) % n;
    r[static_cast<std::size_t>(i)] =
        -(flux[static_cast<std::size_t>(i)] -
          flux[static_cast<std::size_t>(im)]) /
        dx;
  }
  return r;
}

Bounds run_case(int n, double t_final) {
  const double dx = 1.0 / static_cast<double>(n);
  std::vector<double> q(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i)
    q[static_cast<std::size_t>(i)] =
        initial_bump((static_cast<double>(i) + 0.5) * dx);

  Bounds b;
  b.n = n;
  b.min0 = b.max0 = q[0];
  for (double x : q) {
    b.min0 = std::fmin(b.min0, x);
    b.max0 = std::fmax(b.max0, x);
  }

  const double cfl = 0.4;
  const double dt0 = cfl * dx;  // speed = 1
  double t = 0.0;
  while (t < t_final) {
    double dt = dt0;
    if (t + dt > t_final) dt = t_final - t;
    const std::vector<double> r0 = residual(q, dx);
    std::vector<double> u1(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i)
      u1[static_cast<std::size_t>(i)] =
          q[static_cast<std::size_t>(i)] + dt * r0[static_cast<std::size_t>(i)];
    const std::vector<double> r1 = residual(u1, dx);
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
  b.min_ratio = b.min1 / b.min0;
  b.max_ratio = b.max1 / b.max0;
  b.new_extremum = (b.min_ratio < 1.0 - 1e-12) ||
                   (b.max_ratio > 1.0 + 1e-12);
  return b;
}

}  // namespace

int main() {
  for (int n : {64, 128}) {
    const Bounds b = run_case(n, 1.0);
    std::printf("n=%d min0=%.17g max0=%.17g min1=%.17g max1=%.17g "
                "min_ratio=%.17g max_ratio=%.17g\n",
                b.n, b.min0, b.max0, b.min1, b.max1, b.min_ratio,
                b.max_ratio);
    CHECK(b.min_ratio >= 1.0 - 1e-12);
    CHECK(b.max_ratio <= 1.0 + 1e-12);
    CHECK(!b.new_extremum);
  }
  s2test::summary("s4_limiter_boundedness_tests");
  return s2test::failures == 0 ? 0 : 1;
}
