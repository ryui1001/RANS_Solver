// Newton workspace regressions: compare cached/repeated operations with
// independent small dense references and guard against per-call allocation.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <new>
#include <vector>

#include "s5_newton_operator.hpp"
#include "s5_newton_workspace.hpp"

namespace {
using s5::newton_detail::Vec;
bool track_allocations = false;
std::size_t tracked_allocations = 0;
int failures = 0;

void check(bool condition, const char* label, double value = 0.0) {
  if (!condition) {
    ++failures;
    std::printf("FAIL %s (value=%.17g)\n", label, value);
  }
}

bool near(double actual, double expected) {
  return std::isfinite(actual) && std::isfinite(expected) &&
         std::fabs(actual - expected) <=
             2e-14 * std::max({1.0, std::fabs(actual), std::fabs(expected)});
}

void check_vector(const std::vector<double>& actual,
                  const std::vector<double>& expected, const char* label) {
  check(actual.size() == expected.size(), label,
        static_cast<double>(actual.size()) - expected.size());
  if (actual.size() != expected.size()) return;
  for (std::size_t i = 0; i < actual.size(); ++i)
    check(near(actual[i], expected[i]), label, actual[i] - expected[i]);
}

void test_newton_preconditioner_modes_against_legacy_formulas() {
  using s5::newton_detail::Vec;
  const Vec row_weight{0.5, 2.0};
  const double column_scale[2] = {2.0, 4.0};
  const Vec rhs{2.0, 4.0, 6.0, 8.0};
  auto scalar = [](const Vec& input, Vec& output) {
    output.resize(input.size());
    for (std::size_t i = 0; i < input.size(); ++i)
      output[i] = input[i] / (i < 2 ? 4.0 : 2.0);
  };
  auto block = [](const Vec& input, Vec& output) {
    output.resize(input.size());
    for (std::size_t cell = 0; cell < 2; ++cell) {
      const double a = input[2 * cell], b = input[2 * cell + 1];
      output[2 * cell] = (3.0 * a + b) / 11.0;
      output[2 * cell + 1] = (a + 4.0 * b) / 11.0;
    }
  };
  auto raw = [](const Vec& input, Vec& output) {
    output.resize(input.size());
    for (std::size_t i = 0; i < input.size(); ++i) output[i] = input[i] * 0.5;
  };
  auto line = [](const Vec& input, Vec& output) {
    output.resize(input.size());
    for (std::size_t i = 0; i < input.size(); ++i) output[i] = input[i] * 0.25;
  };

  for (int mode = 0; mode <= 6; ++mode) {
    Vec actual(rhs.size(), -99.0);
    s5::newton_detail::apply_newton_preconditioner(
        mode, rhs, actual, row_weight, column_scale, 2, scalar, block, raw,
        line);
    Vec expected(rhs.size());
    for (std::size_t i = 0; i < rhs.size(); ++i) {
      const std::size_t cell = i / 2;
      if (mode == 0) {
        expected[i] = rhs[i];
      } else if (mode == 1) {
        expected[i] = (rhs[i] / (cell == 0 ? 4.0 : 2.0)) /
                      (row_weight[cell] * column_scale[i % 2]);
      } else if (mode == 6) {
        const double q0 = (3.0 * rhs[2 * cell] + rhs[2 * cell + 1]) / 11.0;
        const double q1 = (rhs[2 * cell] + 4.0 * rhs[2 * cell + 1]) / 11.0;
        expected[2 * cell] = q0 / (row_weight[cell] * column_scale[0]);
        expected[2 * cell + 1] =
            q1 / (row_weight[cell] * column_scale[1]);
      } else {
        const double inverse_value = mode == 5 ? 0.25 : 0.5;
        expected[i] = ((rhs[i] / row_weight[cell]) * inverse_value) /
                      column_scale[i % 2];
      }
    }
    char label[80];
    std::snprintf(label, sizeof(label), "legacy preconditioner mode %d", mode);
    check_vector(actual, expected, label);
  }
}

void test_scaled_preconditioner_reuses_raw_rhs_storage() {
  using s5::newton_detail::Vec;
  const Vec row_weight{0.5, 2.0};
  const double column_scale[2] = {2.0, 4.0};
  Vec rhs{2.0, 4.0, 6.0, 8.0};
  Vec output(rhs.size(), 0.0);
  Vec raw_rhs(rhs.size(), 0.0);
  auto identity_raw_apply = [](const Vec& input, Vec& result) {
    result.resize(input.size());
    for (std::size_t i = 0; i < input.size(); ++i) result[i] = input[i];
  };

  tracked_allocations = 0;
  track_allocations = true;
  s5::newton_detail::apply_scaled_right_preconditioner(
      rhs, output, row_weight, column_scale, 2, identity_raw_apply, raw_rhs);
  track_allocations = false;
  check(tracked_allocations == 0,
        "scaled preconditioner reuses raw RHS buffer", tracked_allocations);
  check_vector(output, Vec{2.0, 2.0, 1.5, 1.0},
               "scaled preconditioner keeps legacy result");
}

using Matrix5 = std::array<double, 25>;

bool legacy_solve5(Matrix5 matrix, const double* input, double* output) {
  double rhs[5];
  for (int i = 0; i < 5; ++i) rhs[i] = input[i];
  for (int col = 0; col < 5; ++col) {
    int pivot = col;
    double best = std::fabs(matrix[static_cast<std::size_t>(col * 5 + col)]);
    for (int row = col + 1; row < 5; ++row) {
      const double value = std::fabs(matrix[static_cast<std::size_t>(row * 5 + col)]);
      if (value > best) {
        best = value;
        pivot = row;
      }
    }
    if (!(best > 0.0)) return false;
    if (pivot != col) {
      for (int k = 0; k < 5; ++k)
        std::swap(matrix[static_cast<std::size_t>(col * 5 + k)],
                  matrix[static_cast<std::size_t>(pivot * 5 + k)]);
      std::swap(rhs[col], rhs[pivot]);
    }
    const double diagonal = matrix[static_cast<std::size_t>(col * 5 + col)];
    for (int row = col + 1; row < 5; ++row) {
      const double factor = matrix[static_cast<std::size_t>(row * 5 + col)] / diagonal;
      if (factor == 0.0) continue;
      for (int k = col; k < 5; ++k)
        matrix[static_cast<std::size_t>(row * 5 + k)] -=
            factor * matrix[static_cast<std::size_t>(col * 5 + k)];
      rhs[row] -= factor * rhs[col];
    }
  }
  for (int row = 4; row >= 0; --row) {
    double value = rhs[row];
    for (int col = row + 1; col < 5; ++col)
      value -= matrix[static_cast<std::size_t>(row * 5 + col)] * output[col];
    output[row] = value / matrix[static_cast<std::size_t>(row * 5 + row)];
  }
  return true;
}

bool legacy_inverse5(const Matrix5& matrix, Matrix5& inverse) {
  for (int col = 0; col < 5; ++col) {
    double basis[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    double result[5];
    basis[col] = 1.0;
    if (!legacy_solve5(matrix, basis, result)) return false;
    for (int row = 0; row < 5; ++row)
      inverse[static_cast<std::size_t>(row * 5 + col)] = result[row];
  }
  return true;
}

void legacy_multiply5(const Matrix5& left, const Matrix5& right,
                      Matrix5& result) {
  Matrix5 product{};
  for (int row = 0; row < 5; ++row)
    for (int k = 0; k < 5; ++k) {
      const double value = left[static_cast<std::size_t>(row * 5 + k)];
      if (value == 0.0) continue;
      for (int col = 0; col < 5; ++col)
        product[static_cast<std::size_t>(row * 5 + col)] +=
            value * right[static_cast<std::size_t>(k * 5 + col)];
    }
  result = product;
}

void legacy_line_apply(const std::vector<Matrix5>& diagonal,
                       const std::vector<Matrix5>& lower,
                       const std::vector<Matrix5>& upper, const Vec& rhs,
                       const Vec& cell_diagonal, Vec& output) {
  const std::size_t count = diagonal.size();
  output.assign(rhs.size(), 0.0);
  std::vector<Matrix5> reduced(count), transform(count);
  std::vector<std::array<double, 5>> reduced_rhs(count);
  reduced[0] = diagonal[0];
  for (int k = 0; k < 5; ++k) reduced_rhs[0][k] = rhs[k];
  bool ok = true;
  for (std::size_t row = 1; row < count && ok; ++row) {
    Matrix5 inverse{};
    if (!legacy_inverse5(reduced[row - 1], inverse)) {
      ok = false;
      break;
    }
    legacy_multiply5(lower[row], inverse, transform[row]);
    Matrix5 correction{};
    legacy_multiply5(transform[row], upper[row - 1], correction);
    reduced[row] = diagonal[row];
    for (std::size_t i = 0; i < 25; ++i) reduced[row][i] -= correction[i];
    double product[5]{};
    for (int r = 0; r < 5; ++r)
      for (int c = 0; c < 5; ++c)
        product[r] += transform[row][static_cast<std::size_t>(r * 5 + c)] *
                      reduced_rhs[row - 1][c];
    for (int k = 0; k < 5; ++k)
      reduced_rhs[row][k] = rhs[5 * row + k] - product[k];
  }
  if (!ok) {
    for (std::size_t row = 0; row < count; ++row)
      for (int k = 0; k < 5; ++k)
        output[5 * row + k] = rhs[5 * row + k] / cell_diagonal[row];
    return;
  }
  double next[5];
  if (!legacy_solve5(reduced.back(), reduced_rhs.back().data(), next)) {
    for (std::size_t row = 0; row < count; ++row)
      for (int k = 0; k < 5; ++k)
        output[5 * row + k] = rhs[5 * row + k] / cell_diagonal[row];
    return;
  }
  for (int k = 0; k < 5; ++k) output[5 * (count - 1) + k] = next[k];
  for (std::size_t back = count - 1; back-- > 0;) {
    double product[5]{};
    for (int r = 0; r < 5; ++r)
      for (int c = 0; c < 5; ++c)
        product[r] += upper[back][static_cast<std::size_t>(r * 5 + c)] * next[c];
    double reduced_row_rhs[5];
    for (int k = 0; k < 5; ++k)
      reduced_row_rhs[k] = reduced_rhs[back][k] - product[k];
    double current[5];
    if (!legacy_solve5(reduced[back], reduced_row_rhs, current)) break;
    for (int k = 0; k < 5; ++k) output[5 * back + k] = current[k];
    for (int k = 0; k < 5; ++k) next[k] = current[k];
  }
}

void test_line_factor_reuse_rebuild_and_legacy_fallback() {
  using s5::newton_detail::LineColumn5;
  constexpr std::size_t count = 3;
  std::vector<Matrix5> diagonal(count), lower(count), upper(count);
  for (std::size_t row = 0; row < count; ++row) {
    for (int r = 0; r < 5; ++r)
      for (int c = 0; c < 5; ++c) {
        const std::size_t index = static_cast<std::size_t>(r * 5 + c);
        diagonal[row][index] = r == c ? 7.0 + row + r : 0.015 * (r + c + 1);
        lower[row][index] = r == c ? (row == 0 ? 0.0 : -0.17) : 0.002 * (r + 1);
        upper[row][index] = r == c ? (row + 1 == count ? 0.0 : 0.11) : -0.001 * (c + 1);
      }
  }
  const Vec cell_diagonal{3.0, 4.0, 5.0};
  Vec rhs{1, 2, 3, 4, 5, -2, 1, 4, -1, 3, 2, -3, 1, 5, -4};
  Vec expected, actual(rhs.size(), -99.0);
  LineColumn5 cached;
  cached.reset(count);
  for (std::size_t row = 0; row < count; ++row)
    cached.set_row(row, diagonal[row], lower[row], upper[row]);
  check(cached.factor(), "line matrix factors once per Newton step");
  legacy_line_apply(diagonal, lower, upper, rhs, cell_diagonal, expected);
  cached.apply(rhs, actual, cell_diagonal, 1, 0);
  check(actual == expected,
        "cached line solve preserves legacy floating-point operation order");
  check_vector(actual, expected, "cached line solve matches legacy arithmetic");

  for (double& value : rhs) value = -0.3 * value + 0.25;
  legacy_line_apply(diagonal, lower, upper, rhs, cell_diagonal, expected);
  tracked_allocations = 0;
  track_allocations = true;
  cached.apply(rhs, actual, cell_diagonal, 1, 0);
  track_allocations = false;
  check(tracked_allocations == 0,
        "line application reuses RHS and output storage", tracked_allocations);
  check_vector(actual, expected, "cached line factors accept a repeated RHS");

  for (std::size_t row = 0; row < count; ++row)
    for (int r = 0; r < 5; ++r)
      diagonal[row][static_cast<std::size_t>(r * 5 + r)] += 1.75;
  tracked_allocations = 0;
  track_allocations = true;
  cached.reset(count);
  for (std::size_t row = 0; row < count; ++row)
    cached.set_row(row, diagonal[row], lower[row], upper[row]);
  const bool rebuilt = cached.factor();
  track_allocations = false;
  check(tracked_allocations == 0,
        "line factors rebuild in retained storage", tracked_allocations);
  check(rebuilt, "changed Newton state rebuilds line factors");
  legacy_line_apply(diagonal, lower, upper, rhs, cell_diagonal, expected);
  cached.apply(rhs, actual, cell_diagonal, 1, 0);
  check_vector(actual, expected, "rebuilt line factors use new state matrices");

  std::vector<Matrix5> singular_diagonal(2), zero_lower(2), zero_upper(2);
  for (auto& matrix : singular_diagonal) matrix.fill(0.0);
  for (auto& matrix : zero_lower) matrix.fill(0.0);
  for (auto& matrix : zero_upper) matrix.fill(0.0);
  cached.reset(2);
  for (std::size_t row = 0; row < 2; ++row)
    cached.set_row(row, singular_diagonal[row], zero_lower[row], zero_upper[row]);
  check(!cached.factor(), "singular line retains scalar fallback path");
  Vec fallback_rhs{2, 4, 6, 8, 10, 12, 14, 16, 18, 20};
  Vec fallback_output(fallback_rhs.size());
  const Vec fallback_diag{2, 4};
  cached.apply(fallback_rhs, fallback_output, fallback_diag, 1, 0);
  check_vector(fallback_output,
               Vec{1, 2, 3, 4, 5, 3, 3.5, 4, 4.5, 5},
               "singular line uses legacy scalar-diagonal fallback");
}

void test_parallel_line_columns_write_disjoint_preallocated_output() {
  using s5::newton_detail::LineColumn5;
  constexpr std::size_t rows = 3;
  constexpr std::size_t columns = 4;
  std::vector<Matrix5> diagonal(rows), lower(rows), upper(rows);
  for (std::size_t row = 0; row < rows; ++row) {
    for (int r = 0; r < 5; ++r)
      for (int c = 0; c < 5; ++c) {
        const std::size_t index = static_cast<std::size_t>(r * 5 + c);
        diagonal[row][index] = r == c ? 9.0 + row + r : 0.01 * (r + c + 1);
        lower[row][index] = r == c ? (row == 0 ? 0.0 : -0.08) : 0.001 * (r + 1);
        upper[row][index] = r == c ? (row + 1 == rows ? 0.0 : 0.06) : -0.001 * (c + 1);
      }
  }
  std::vector<LineColumn5> lines(columns);
  for (std::size_t column = 0; column < columns; ++column) {
    lines[column].reset(rows);
    for (std::size_t row = 0; row < rows; ++row) {
      Matrix5 d = diagonal[row];
      for (int k = 0; k < 5; ++k)
        d[static_cast<std::size_t>(k * 5 + k)] += 0.25 * column;
      lines[column].set_row(row, d, lower[row], upper[row]);
    }
    check(lines[column].factor(), "parallel test line factors");
  }

  const std::size_t cells = rows * columns;
  Vec rhs(5 * cells), cell_diagonal(cells), actual(5 * cells, -77.0);
  for (std::size_t cell = 0; cell < cells; ++cell) {
    cell_diagonal[cell] = 2.0 + 0.1 * cell;
    for (int k = 0; k < 5; ++k)
      rhs[5 * cell + k] = 0.25 + 0.3 * cell - 0.1 * k;
  }
  double* const output_storage = actual.data();
  const int workers = s5::newton_detail::apply_line_columns(
      lines, rhs, actual, cell_diagonal, columns, 4, 1);
  check(workers >= 1 && workers <= 4,
        "line-column workers obey request and resource caps", workers);
  check(actual.data() == output_storage,
        "parallel line apply does not resize shared output");

  Vec expected(actual.size(), 0.0);
  for (std::size_t column = 0; column < columns; ++column) {
    Vec column_rhs(5 * rows), column_diagonal(rows), column_expected;
    for (std::size_t row = 0; row < rows; ++row) {
      const std::size_t cell = column + columns * row;
      column_diagonal[row] = cell_diagonal[cell];
      for (int k = 0; k < 5; ++k)
        column_rhs[5 * row + k] = rhs[5 * cell + k];
    }
    std::vector<Matrix5> column_diagonal_matrices = diagonal;
    for (std::size_t row = 0; row < rows; ++row)
      for (int k = 0; k < 5; ++k)
        column_diagonal_matrices[row][static_cast<std::size_t>(k * 5 + k)] +=
            0.25 * column;
    legacy_line_apply(column_diagonal_matrices, lower, upper, column_rhs,
                      column_diagonal, column_expected);
    for (std::size_t row = 0; row < rows; ++row) {
      const std::size_t cell = column + columns * row;
      for (int k = 0; k < 5; ++k)
        expected[5 * cell + k] = column_expected[5 * row + k];
    }
  }
  check(actual == expected,
        "parallel line columns exactly match serial legacy arithmetic");
}

std::vector<double> independent_dense_solve(
    const std::array<std::array<double, 3>, 3>& matrix,
    const std::vector<double>& rhs) {
  std::array<std::array<double, 4>, 3> augmented{};
  for (std::size_t row = 0; row < 3; ++row) {
    for (std::size_t col = 0; col < 3; ++col)
      augmented[row][col] = matrix[row][col];
    augmented[row][3] = rhs[row];
  }
  for (std::size_t col = 0; col < 3; ++col) {
    std::size_t pivot = col;
    for (std::size_t row = col + 1; row < 3; ++row)
      if (std::fabs(augmented[row][col]) > std::fabs(augmented[pivot][col]))
        pivot = row;
    std::swap(augmented[col], augmented[pivot]);
    for (std::size_t row = col + 1; row < 3; ++row) {
      const double factor = augmented[row][col] / augmented[col][col];
      for (std::size_t k = col; k < 4; ++k)
        augmented[row][k] -= factor * augmented[col][k];
    }
  }
  std::vector<double> answer(3);
  for (int row = 2; row >= 0; --row) {
    double value = augmented[static_cast<std::size_t>(row)][3];
    for (int col = row + 1; col < 3; ++col)
      value -= augmented[static_cast<std::size_t>(row)][col] *
               answer[static_cast<std::size_t>(col)];
    answer[static_cast<std::size_t>(row)] =
        value / augmented[static_cast<std::size_t>(row)][row];
  }
  return answer;
}

void test_gmres_reuses_basis_and_solves_new_rhs() {
  using s5::newton_detail::GmresWorkspace;
  constexpr std::array<std::array<double, 3>, 3> matrix{{
      {{4.0, 1.0, 0.0}}, {{2.0, 5.0, 1.0}}, {{0.0, -1.0, 3.0}}}};
  auto matvec = [&](const Vec& input, Vec& output) {
    output.resize(3);
    for (std::size_t row = 0; row < 3; ++row) {
      output[row] = 0.0;
      for (std::size_t col = 0; col < 3; ++col)
        output[row] += matrix[row][col] * input[col];
    }
  };
  auto identity = [](const Vec& input, Vec& output) { output = input; };
  GmresWorkspace workspace;
  Vec solution(3);
  const Vec first_rhs{1.0, -2.0, 4.0};
  const Vec first_expected = independent_dense_solve(matrix, first_rhs);
  s5::newton_detail::gmres(first_rhs, solution, matvec, identity, 6, 3, 1e-13,
                           workspace);
  check_vector(solution, first_expected, "GMRES agrees with independent dense solve");

  const double* basis_storage = workspace.basis[0].data();
  const double* hessenberg_storage = workspace.hessenberg[0].data();
  const Vec second_rhs{-3.0, 0.5, 2.0};
  const Vec second_expected = independent_dense_solve(matrix, second_rhs);
  tracked_allocations = 0;
  track_allocations = true;
  s5::newton_detail::gmres(second_rhs, solution, matvec, identity, 6, 3, 1e-13,
                           workspace);
  track_allocations = false;
  check_vector(solution, second_expected,
               "reused GMRES basis handles a different RHS");
  check(tracked_allocations == 0,
        "GMRES reuses basis and Hessenberg allocations", tracked_allocations);
  check(workspace.basis[0].data() == basis_storage &&
            workspace.hessenberg[0].data() == hessenberg_storage,
        "GMRES storage addresses persist across solves");
}

struct TestState {
  double rho, rho_u, rho_v, rho_w, rho_E;
};

void test_add_direction_overwrites_reused_state_buffer() {
  std::vector<TestState> base{{1, 2, 3, 4, 5}, {6, 7, 8, 9, 10}};
  Vec direction{1, -1, 2, -2, 3, 4, -4, 5, -5, 6};
  std::vector<TestState> output(2);
  s5::newton_detail::add_state_direction(base, 0.5, direction, output);
  const std::array<double, 10> expected{1.5, 1.5, 4, 3, 6.5,
                                       8, 5, 10.5, 6.5, 13};
  const double* storage = reinterpret_cast<const double*>(output.data());
  for (std::size_t cell = 0; cell < output.size(); ++cell) {
    const double actual[5] = {output[cell].rho, output[cell].rho_u,
                              output[cell].rho_v, output[cell].rho_w,
                              output[cell].rho_E};
    for (std::size_t k = 0; k < 5; ++k)
      check(near(actual[k], expected[5 * cell + k]),
            "direction overwrite matches base plus alpha increment",
            actual[k] - expected[5 * cell + k]);
  }
  base = {{11, 12, 13, 14, 15}, {16, 17, 18, 19, 20}};
  direction.assign(10, -2.0);
  tracked_allocations = 0;
  track_allocations = true;
  s5::newton_detail::add_state_direction(base, 0.25, direction, output);
  track_allocations = false;
  check(tracked_allocations == 0,
        "direction update reuses fully overwritten state buffer",
        tracked_allocations);
  check(reinterpret_cast<const double*>(output.data()) == storage,
        "direction output storage remains reusable");
  check(near(output[0].rho, 10.5) && near(output[1].rho_E, 19.5),
        "direction update uses the latest base state");
}

void test_parallel_newton_vector_kernels_preserve_element_order() {
  constexpr std::size_t cells = 2048;
  constexpr std::size_t components = 5;
  std::vector<TestState> base(cells), output(cells);
  Vec direction(components * cells);
  for (std::size_t cell = 0; cell < cells; ++cell) {
    base[cell] = {1.0 + 0.001 * cell, 2.0 - 0.002 * cell,
                  -0.5 + 0.0003 * cell, 0.25, 8.0 + 0.004 * cell};
    for (std::size_t k = 0; k < components; ++k)
      direction[components * cell + k] = 0.01 * (cell % 19) - 0.02 * k;
  }
  const auto* state_storage = output.data();
  s5::newton_detail::add_state_direction(base, 0.375, direction, output, 4);
  check(output.data() == state_storage,
        "parallel state generation retains preallocated storage");
  for (std::size_t cell = 0; cell < cells; ++cell) {
    const double actual[5] = {output[cell].rho, output[cell].rho_u,
                              output[cell].rho_v, output[cell].rho_w,
                              output[cell].rho_E};
    const double initial[5] = {base[cell].rho, base[cell].rho_u,
                                base[cell].rho_v, base[cell].rho_w,
                                base[cell].rho_E};
    for (std::size_t k = 0; k < components; ++k)
      check(actual[k] == initial[k] + 0.375 * direction[components * cell + k],
            "parallel state generation preserves each scalar expression",
            actual[k] - initial[k]);
  }

  Vec x(components * cells), y(components * cells), expected;
  for (std::size_t i = 0; i < x.size(); ++i) {
    x[i] = 0.125 * static_cast<double>(i % 23) - 1.0;
    y[i] = 0.0625 * static_cast<double>(i % 17) + 0.5;
  }
  expected = y;
  for (std::size_t i = 0; i < expected.size(); ++i)
    expected[i] += -0.75 * x[i];
  s5::newton_detail::workspace_axpy(-0.75, x, y, 4);
  check(y == expected, "parallel axpy exactly preserves per-element arithmetic");

  Vec weights(cells), rhs(components * cells), scaled, raw_rhs;
  const double scale[5] = {0.5, 1.25, 2.0, 4.0, 8.0};
  for (std::size_t cell = 0; cell < cells; ++cell) {
    weights[cell] = 0.75 + 0.001 * (cell % 37);
    for (std::size_t k = 0; k < components; ++k)
      rhs[components * cell + k] = 0.25 * (cell % 29) - 0.125 * k;
  }
  auto identity = [](const Vec& input, Vec& result) {
    result.resize(input.size());
    for (std::size_t i = 0; i < input.size(); ++i) result[i] = input[i];
  };
  s5::newton_detail::apply_scaled_right_preconditioner(
      rhs, scaled, weights, scale, components, identity, raw_rhs, 4);
  Vec expected_scaled(rhs.size());
  for (std::size_t cell = 0; cell < cells; ++cell)
    for (std::size_t k = 0; k < components; ++k) {
      const std::size_t i = components * cell + k;
      expected_scaled[i] = (rhs[i] / weights[cell]) / scale[k];
    }
  check(scaled == expected_scaled,
        "parallel Newton scaling exactly preserves serial arithmetic");

  Vec dispatched, raw_workspace;
  auto identity_apply = [](const Vec& input, Vec& result) {
    result.resize(input.size());
    for (std::size_t i = 0; i < input.size(); ++i) result[i] = input[i];
  };
  s5::newton_detail::apply_newton_preconditioner(
      6, rhs, dispatched, weights, scale, components, identity_apply,
      identity_apply, identity_apply, identity_apply, raw_workspace, 4);
  Vec expected_dispatched(rhs.size());
  for (std::size_t cell = 0; cell < cells; ++cell)
    for (std::size_t k = 0; k < components; ++k) {
      const std::size_t i = components * cell + k;
      expected_dispatched[i] = rhs[i] / (weights[cell] * scale[k]);
    }
  check(dispatched == expected_dispatched,
        "parallel block-preconditioner scaling preserves legacy expression");

  Vec ptc_product(rhs.size()), physical_step(rhs.size());
  for (std::size_t i = 0; i < rhs.size(); ++i) {
    ptc_product[i] = 0.1 * static_cast<double>(i % 13);
    physical_step[i] = -0.05 * static_cast<double>(i % 31);
  }
  Vec expected_ptc = ptc_product;
  constexpr double ptc = 1.25;
  for (std::size_t cell = 0; cell < cells; ++cell) {
    const double shift = weights[cell] * (0.5 + weights[cell]) * ptc;
    for (std::size_t k = 0; k < components; ++k) {
      const std::size_t i = components * cell + k;
      expected_ptc[i] += shift * physical_step[i];
    }
  }
  Vec diagonal(cells);
  for (std::size_t cell = 0; cell < cells; ++cell)
    diagonal[cell] = 0.5 + weights[cell];
  s5::newton_detail::add_ptc_diagonal(ptc_product, physical_step, weights,
                                      diagonal, ptc, components, 4);
  check(ptc_product == expected_ptc,
        "parallel PTC diagonal update preserves per-cell arithmetic");
}
}  // namespace

void* operator new(std::size_t size) {
  if (track_allocations) ++tracked_allocations;
  if (void* allocation = std::malloc(size == 0 ? 1 : size)) return allocation;
  throw std::bad_alloc();
}

void operator delete(void* allocation) noexcept { std::free(allocation); }
void operator delete(void* allocation, std::size_t) noexcept {
  std::free(allocation);
}

int main() {
  test_newton_preconditioner_modes_against_legacy_formulas();
  test_scaled_preconditioner_reuses_raw_rhs_storage();
  test_line_factor_reuse_rebuild_and_legacy_fallback();
  test_parallel_line_columns_write_disjoint_preallocated_output();
  test_gmres_reuses_basis_and_solves_new_rhs();
  test_add_direction_overwrites_reused_state_buffer();
  test_parallel_newton_vector_kernels_preserve_element_order();
  if (failures != 0) {
    std::printf("%d Newton workspace check(s) failed\n", failures);
    return 1;
  }
  std::puts("ALL PASS s5_workspace_tests");
  return 0;
}
