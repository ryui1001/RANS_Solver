// Independent regression for the production Newton linear-operator helper.
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

#include "s5_newton_operator.hpp"

namespace {
int failures = 0;

void check(bool ok, const char* description, double value) {
  if (!ok) {
    ++failures;
    std::printf("FAIL %s (value=%.17g)\n", description, value);
  }
}

double norm(const std::vector<double>& values) {
  double sum = 0.0;
  for (double value : values) sum += value * value;
  return std::sqrt(sum);
}
}  // namespace

int main() {
  constexpr std::size_t nvar = 2;
  constexpr std::size_t n = 4;
  const std::array<std::array<double, n>, n> jacobian{{
      {{3.0, -1.0, 0.5, 0.0}},
      {{2.0, 4.0, 0.0, 0.25}},
      {{0.0, -0.5, 2.0, 1.0}},
      {{0.75, 0.0, -1.0, 5.0}},
  }};
  const std::vector<double> row_weight{0.25, 3.0};
  const std::vector<double> cell_diagonal{2.0, 7.0};
  const std::vector<double> physical_step{0.3, -0.4, 0.2, 0.5};
  constexpr double ptc_diag = 0.125;

  // Assemble S J dx and S (J + tau D) dx independently from a dense matrix.
  std::vector<double> scaled_jacobian_step(n, 0.0);
  std::vector<double> rhs_from_full_operator(n, 0.0);
  for (std::size_t row = 0; row < n; ++row) {
    const std::size_t cell = row / nvar;
    for (std::size_t column = 0; column < n; ++column) {
      scaled_jacobian_step[row] +=
          row_weight[cell] * jacobian[row][column] * physical_step[column];
      double shifted_entry = jacobian[row][column];
      if (row == column) shifted_entry += ptc_diag * cell_diagonal[cell];
      rhs_from_full_operator[row] +=
          row_weight[cell] * shifted_entry * physical_step[column];
    }
  }

  std::vector<double> production_product = scaled_jacobian_step;
  const double relative = s5::newton_detail::relative_system_residual(
      rhs_from_full_operator, production_product, physical_step, row_weight,
      cell_diagonal, ptc_diag, nvar);
  check(relative < 1e-14,
        "production residual uses the same row-scaled PTC operator as matvec",
        relative);

  std::vector<double> legacy_residual(n, 0.0);
  for (std::size_t i = 0; i < n; ++i)
    legacy_residual[i] = rhs_from_full_operator[i] - scaled_jacobian_step[i];
  const double legacy_relative =
      norm(legacy_residual) / norm(rhs_from_full_operator);
  check(legacy_relative > 1e-3,
        "case distinguishes the old PTC-omitting calculation", legacy_relative);

  // With no PTC shift, the same production helper must reduce to
  // ||b-SJdx||/||b||.
  const std::vector<double> rhs_unshifted{0.7, -0.2, 1.3, 0.1};
  std::vector<double> unshifted_product = scaled_jacobian_step;
  const double actual_unshifted = s5::newton_detail::relative_system_residual(
      rhs_unshifted, unshifted_product, physical_step, row_weight,
      cell_diagonal, 0.0, nvar);
  std::vector<double> unshifted_residual(n, 0.0);
  for (std::size_t i = 0; i < n; ++i)
    unshifted_residual[i] = rhs_unshifted[i] - scaled_jacobian_step[i];
  const double expected_unshifted =
      norm(unshifted_residual) / norm(rhs_unshifted);
  check(std::fabs(actual_unshifted - expected_unshifted) < 1e-15,
        "tau=0 preserves the unshifted residual",
        actual_unshifted - expected_unshifted);

  if (failures != 0) {
    std::printf("%d Newton operator checks failed\n", failures);
    return 1;
  }
  std::puts("ALL PASS");
  return 0;
}
