// Independent dense checks for the production Newton preconditioner dispatch.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <limits>
#include <vector>

#include "s5_newton_operator.hpp"

namespace {
using s5::newton_detail::Vec;
int failures = 0;

bool near(double actual, double expected) {
  if (!std::isfinite(actual) || !std::isfinite(expected)) return false;
  const double scale = std::max(std::fabs(actual), std::fabs(expected));
  return std::fabs(actual - expected) <=
         1e-13 * std::max(1.0, scale);
}

void check_near(double actual, double expected, const char* label) {
  if (!near(actual, expected)) {
    ++failures;
    std::printf("FAIL %s: actual=%.17g expected=%.17g\n", label, actual,
                expected);
  }
}

void check_true(bool condition, const char* label) {
  if (!condition) {
    ++failures;
    std::printf("FAIL %s\n", label);
  }
}

void raw_dense_inverse(const Vec& rhs, Vec& out) {
  // Two variables on two cells, each component's inter-cell matrix is
  // M = [[4,-1],[-1,3]]. The raw callback is M^-1 rhs.
  out = {(3.0 * rhs[0] + rhs[2]) / 11.0,
         (3.0 * rhs[1] + rhs[3]) / 11.0,
         (rhs[0] + 4.0 * rhs[2]) / 11.0,
         (rhs[1] + 4.0 * rhs[3]) / 11.0};
}

void test_production_sweep_and_line_dispatch() {
  const Vec rhs{1.0, 1.0, 2.0, 2.0};
  const Vec row_weight{0.25, 3.0};
  const double column_scale[2] = {2.0, 5.0};
  const Vec expected{19.0 / 33.0, 38.0 / 165.0,
                     10.0 / 33.0, 4.0 / 33.0};

  for (int mode : {2, 3, 4, 5}) {
    int scalar_calls = 0, block_calls = 0, raw_calls = 0, line_calls = 0;
    Vec actual;
    s5::newton_detail::apply_newton_preconditioner(
        mode, rhs, actual, row_weight, column_scale, 2,
        [&](const Vec&, Vec&) { ++scalar_calls; },
        [&](const Vec&, Vec&) { ++block_calls; },
        [&](const Vec& input, Vec& output) {
          ++raw_calls;
          raw_dense_inverse(input, output);
        },
        [&](const Vec& input, Vec& output) {
          ++line_calls;
          raw_dense_inverse(input, output);
        });

    check_true(scalar_calls == 0 && block_calls == 0,
               "sweep/line modes avoid Jacobi callbacks");
    check_true(raw_calls == (mode == 5 ? 0 : 1),
               "modes 2-4 use raw sweep callback");
    check_true(line_calls == (mode == 5 ? 1 : 0),
               "mode 5 uses the line callback");
    for (std::size_t i = 0; i < actual.size(); ++i)
      check_near(actual[i], expected[i], "production dispatch scaled result");

    for (std::size_t k = 0; k < 2; ++k) {
      const double dx0 = column_scale[k] * actual[k];
      const double dx1 = column_scale[k] * actual[2 + k];
      check_near(row_weight[0] * (4.0 * dx0 - dx1), rhs[k],
                 "S M D x = rhs, cell 0");
      check_near(row_weight[1] * (-dx0 + 3.0 * dx1), rhs[2 + k],
                 "S M D x = rhs, cell 1");
    }
  }
}

void test_production_scalar_jacobi_dispatch() {
  const Vec rhs{1.0, 2.0, 3.0, 4.0};
  const Vec row_weight{0.25, 3.0};
  const double column_scale[2] = {2.0, 5.0};
  const double raw_diagonal[2] = {4.0, 3.0};
  int scalar_calls = 0, other_calls = 0;
  Vec actual;
  s5::newton_detail::apply_newton_preconditioner(
      1, rhs, actual, row_weight, column_scale, 2,
      [&](const Vec& input, Vec& output) {
        ++scalar_calls;
        output.resize(input.size());
        for (std::size_t i = 0; i < input.size(); ++i)
          output[i] = input[i] / raw_diagonal[i / 2];
      },
      [&](const Vec&, Vec&) { ++other_calls; },
      [&](const Vec&, Vec&) { ++other_calls; },
      [&](const Vec&, Vec&) { ++other_calls; });

  check_true(scalar_calls == 1 && other_calls == 0,
             "mode 1 selects scalar Jacobi callback");
  for (std::size_t cell = 0; cell < 2; ++cell)
    for (std::size_t k = 0; k < 2; ++k) {
      const std::size_t i = 2 * cell + k;
      const double scaled_diagonal =
          row_weight[cell] * raw_diagonal[cell] * column_scale[k];
      check_near(scaled_diagonal * actual[i], rhs[i],
                 "mode 1 scaled scalar-Jacobi equation");
      const double legacy_value =
          (rhs[i] / raw_diagonal[cell]) /
          (row_weight[cell] * column_scale[k]);
      check_near(actual[i], legacy_value,
                 "mode 1 retains legacy scalar-Jacobi formula");
    }
}

void test_production_block_jacobi_dispatch() {
  const Vec rhs{1.0, 2.0, 2.0, 1.0};
  const Vec row_weight{0.25, 3.0};
  const double column_scale[2] = {2.0, 5.0};
  int block_calls = 0, other_calls = 0;
  Vec actual;
  s5::newton_detail::apply_newton_preconditioner(
      6, rhs, actual, row_weight, column_scale, 2,
      [&](const Vec&, Vec&) { ++other_calls; },
      [&](const Vec& input, Vec& output) {
        ++block_calls;
        output.resize(input.size());
        for (std::size_t cell = 0; cell < 2; ++cell) {
          const double b0 = input[2 * cell];
          const double b1 = input[2 * cell + 1];
          output[2 * cell] = (3.0 * b0 + b1) / 11.0;
          output[2 * cell + 1] = (b0 + 4.0 * b1) / 11.0;
        }
      },
      [&](const Vec&, Vec&) { ++other_calls; },
      [&](const Vec&, Vec&) { ++other_calls; });

  check_true(block_calls == 1 && other_calls == 0,
             "mode 6 selects block-Jacobi callback");
  for (std::size_t cell = 0; cell < 2; ++cell) {
    const double dx0 = column_scale[0] * actual[2 * cell];
    const double dx1 = column_scale[1] * actual[2 * cell + 1];
    check_near(row_weight[cell] * (4.0 * dx0 - dx1), rhs[2 * cell],
               "mode 6 S B D inverse, row 0");
    check_near(row_weight[cell] * (-dx0 + 3.0 * dx1), rhs[2 * cell + 1],
               "mode 6 S B D inverse, row 1");
    const double legacy0 =
        ((3.0 * rhs[2 * cell] + rhs[2 * cell + 1]) / 11.0) /
        (row_weight[cell] * column_scale[0]);
    const double legacy1 =
        ((rhs[2 * cell] + 4.0 * rhs[2 * cell + 1]) / 11.0) /
        (row_weight[cell] * column_scale[1]);
    check_near(actual[2 * cell], legacy0,
               "mode 6 retains legacy block-Jacobi row 0 formula");
    check_near(actual[2 * cell + 1], legacy1,
               "mode 6 retains legacy block-Jacobi row 1 formula");
  }
}

void test_production_identity_dispatch() {
  const Vec rhs{1.0, -2.0, 3.0};
  const Vec row_weight{0.25, 3.0};
  const double column_scale[2] = {2.0, 5.0};
  int callback_calls = 0;
  Vec actual;
  auto unused = [&](const Vec&, Vec&) { ++callback_calls; };
  s5::newton_detail::apply_newton_preconditioner(
      0, rhs, actual, row_weight, column_scale, 2, unused, unused, unused,
      unused);
  check_true(actual == rhs, "mode 0 remains identity");
  check_true(callback_calls == 0, "mode 0 skips inverse callbacks");
}

void test_unknown_mode_preserves_legacy_fallback() {
  const Vec rhs{1.0, 1.0, 2.0, 2.0};
  const Vec row_weight{0.25, 3.0};
  const double column_scale[2] = {2.0, 5.0};
  Vec actual, expected;
  raw_dense_inverse(rhs, expected);
  int raw_calls = 0, line_calls = 0;
  s5::newton_detail::apply_newton_preconditioner(
      7, rhs, actual, row_weight, column_scale, 2,
      [](const Vec&, Vec&) {}, [](const Vec&, Vec&) {},
      [&](const Vec& input, Vec& output) {
        ++raw_calls;
        raw_dense_inverse(input, output);
      },
      [&](const Vec&, Vec&) { ++line_calls; });
  check_true(raw_calls == 1 && line_calls == 0,
             "unknown mode retains raw fallback callback");
  for (std::size_t i = 0; i < actual.size(); ++i)
    check_near(actual[i], expected[i], "unknown mode retains legacy scaling");
}

void test_nonfinite_comparisons_fail() {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double infinity = std::numeric_limits<double>::infinity();
  check_true(!near(nan, 0.0) && !near(0.0, nan) && !near(nan, nan) &&
                 !near(infinity, infinity),
             "near predicate rejects nonfinite values");
}
}  // namespace

int main() {
  test_production_sweep_and_line_dispatch();
  test_production_scalar_jacobi_dispatch();
  test_production_block_jacobi_dispatch();
  test_production_identity_dispatch();
  test_unknown_mode_preserves_legacy_fallback();
  test_nonfinite_comparisons_fail();
  if (failures != 0) {
    std::printf("%d failure(s)\n", failures);
    return 1;
  }
  std::puts("ALL PASS s5_newton_scaling_tests");
  return 0;
}
