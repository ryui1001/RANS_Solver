// Internal reusable storage and line-solve factors for the S5 Newton path.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "s5_newton_operator.hpp"
#include "s5_parallel.hpp"

namespace s5::newton_detail {

using Matrix5 = std::array<double, 25>;

template <typename State>
inline void add_state_direction(const std::vector<State>& base, double alpha,
                                const Vec& direction,
                                std::vector<State>& output,
                                long long requested_threads =
                                    ::s5::detail::configured_threads()) {
  output.resize(base.size());
  auto update_cell = [&](std::size_t cell) {
    output[cell].rho = base[cell].rho + alpha * direction[5 * cell + 0];
    output[cell].rho_u = base[cell].rho_u + alpha * direction[5 * cell + 1];
    output[cell].rho_v = base[cell].rho_v + alpha * direction[5 * cell + 2];
    output[cell].rho_w = base[cell].rho_w + alpha * direction[5 * cell + 3];
    output[cell].rho_E = base[cell].rho_E + alpha * direction[5 * cell + 4];
  };
  if (base.size() >= 2048)
    ::s5::detail::parallel_chunks(
        base.size(), 512, requested_threads,
        [&update_cell](std::size_t begin, std::size_t end) {
          for (std::size_t cell = begin; cell < end; ++cell)
            update_cell(cell);
        });
  else
    for (std::size_t cell = 0; cell < base.size(); ++cell) update_cell(cell);
}

struct GmresWorkspace {
  std::vector<Vec> basis;
  std::vector<Vec> hessenberg;
  Vec cosine, sine, residual_coefficients;
  Vec solution, residual, product, least_squares;

  void prepare(std::size_t n, int restart) {
    const std::size_t width = static_cast<std::size_t>(restart);
    basis.resize(width + 1);
    for (Vec& row : basis) row.resize(n);
    hessenberg.resize(width + 1);
    for (Vec& row : hessenberg) row.resize(width + 1);
    cosine.resize(width + 1);
    sine.resize(width + 1);
    residual_coefficients.resize(width + 2);
    solution.resize(n);
    residual.resize(n);
    product.resize(n);
    least_squares.resize(width);
  }
};

inline double workspace_dot(const Vec& a, const Vec& b) {
  double sum = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) sum += a[i] * b[i];
  return sum;
}

inline double workspace_norm(const Vec& values) {
  return std::sqrt(workspace_dot(values, values));
}

inline void workspace_axpy(
    double alpha, const Vec& x, Vec& y,
    long long requested_threads = ::s5::detail::configured_threads()) {
  auto update = [&](std::size_t i) { y[i] += alpha * x[i]; };
  if (x.size() >= 8192)
    ::s5::detail::parallel_chunks(
        x.size(), 2048, requested_threads,
        [&update](std::size_t begin, std::size_t end) {
          for (std::size_t i = begin; i < end; ++i) update(i);
        });
  else
    for (std::size_t i = 0; i < x.size(); ++i) update(i);
}

inline void workspace_givens(double a, double b, double* cosine,
                             double* sine) {
  const double radius = std::sqrt(a * a + b * b);
  if (radius == 0.0) {
    *cosine = 1.0;
    *sine = 0.0;
  } else {
    *cosine = a / radius;
    *sine = b / radius;
  }
}

// Restarted GMRES with persistent Arnoldi / Hessenberg / solve buffers.
// Arithmetic ordering mirrors the original local Newton implementation.
template <typename MatVec, typename PApply>
int gmres(const Vec& b, Vec& x, MatVec matvec, PApply papply, int max_iter,
          int restart, double tol, GmresWorkspace& workspace) {
  const std::size_t n = b.size();
  workspace.prepare(n, restart);
  const double beta0 = workspace_norm(b);
  x.resize(n);
  if (beta0 == 0.0) {
    std::fill(x.begin(), x.end(), 0.0);
    return 0;
  }
  Vec& ysol = workspace.solution;
  std::fill(ysol.begin(), ysol.end(), 0.0);
  Vec& r = workspace.residual;
  std::copy(b.begin(), b.end(), r.begin());
  double beta = beta0;
  int used = 0;
  while (used < max_iter && beta > tol * beta0) {
    const int m = std::min(restart, max_iter - used);
    for (std::size_t i = 0; i < n; ++i)
      workspace.basis[0][i] = r[i] / beta;
    Vec& g = workspace.residual_coefficients;
    g[0] = beta;
    int k = 0;
    double res = beta;
    while (k < m && res > tol * beta0) {
      Vec& w = workspace.product;
      matvec(workspace.basis[static_cast<std::size_t>(k)], w);
      ++used;
      if (std::getenv("S5_GMRES_DEBUG") != nullptr && k < 3)
        std::fprintf(stderr, "  gmres k=%d |v|=%.3g |Jv|=%.3g |r|=%.3g\n", k,
                     workspace_norm(workspace.basis[static_cast<std::size_t>(k)]),
                     workspace_norm(w), beta);
      static const int reorth_passes = [] {
        const char* value = std::getenv("S5_NEWTON_REORTH");
        return value ? std::max(1, std::atoi(value)) : 2;
      }();
      for (int pass = 0; pass < reorth_passes; ++pass) {
        for (int i = 0; i <= k; ++i) {
          const double hi = workspace_dot(
              w, workspace.basis[static_cast<std::size_t>(i)]);
          workspace_axpy(-hi, workspace.basis[static_cast<std::size_t>(i)], w);
          if (pass == 0)
            workspace.hessenberg[static_cast<std::size_t>(i)][k] = hi;
          else
            workspace.hessenberg[static_cast<std::size_t>(i)][k] += hi;
        }
      }
      const double hn = workspace_norm(w);
      if (std::getenv("S5_GMRES_DEBUG") && k < 6)
        std::fprintf(stderr, "  gmres k=%d |Jv|=%.3g hn=%.3g\n", k,
                     workspace_norm(workspace.basis[static_cast<std::size_t>(k)]),
                     hn);
      workspace.hessenberg[static_cast<std::size_t>(k) + 1][k] = hn;
      if (hn > 0.0)
        for (std::size_t i = 0; i < n; ++i)
          workspace.basis[static_cast<std::size_t>(k) + 1][i] = w[i] / hn;
      else
        std::fill(workspace.basis[static_cast<std::size_t>(k) + 1].begin(),
                  workspace.basis[static_cast<std::size_t>(k) + 1].end(), 0.0);
      for (int i = 0; i < k; ++i) {
        const double t = workspace.cosine[static_cast<std::size_t>(i)] *
                             workspace.hessenberg[static_cast<std::size_t>(i)][k] +
                         workspace.sine[static_cast<std::size_t>(i)] *
                             workspace.hessenberg[static_cast<std::size_t>(i) + 1][k];
        workspace.hessenberg[static_cast<std::size_t>(i) + 1][k] =
            -workspace.sine[static_cast<std::size_t>(i)] *
                workspace.hessenberg[static_cast<std::size_t>(i)][k] +
            workspace.cosine[static_cast<std::size_t>(i)] *
                workspace.hessenberg[static_cast<std::size_t>(i) + 1][k];
        workspace.hessenberg[static_cast<std::size_t>(i)][k] = t;
      }
      double c = 0.0, s = 0.0;
      workspace_givens(workspace.hessenberg[static_cast<std::size_t>(k)][k],
                       workspace.hessenberg[static_cast<std::size_t>(k) + 1][k],
                       &c, &s);
      workspace.cosine[static_cast<std::size_t>(k)] = c;
      workspace.sine[static_cast<std::size_t>(k)] = s;
      workspace.hessenberg[static_cast<std::size_t>(k)][k] =
          c * workspace.hessenberg[static_cast<std::size_t>(k)][k] +
          s * workspace.hessenberg[static_cast<std::size_t>(k) + 1][k];
      workspace.hessenberg[static_cast<std::size_t>(k) + 1][k] = 0.0;
      g[static_cast<std::size_t>(k) + 1] = -s * g[static_cast<std::size_t>(k)];
      g[static_cast<std::size_t>(k)] = c * g[static_cast<std::size_t>(k)];
      res = std::fabs(g[static_cast<std::size_t>(k) + 1]);
      ++k;
      if (std::getenv("S5_GMRES_DEBUG") &&
          std::atoi(std::getenv("S5_GMRES_DEBUG")) >= 2 &&
          (k <= 12 || k % 25 == 0))
        std::fprintf(stderr, "  gmres k=%d res/b0=%.3g\n", k, res / beta0);
    }
    Vec& y = workspace.least_squares;
    std::fill(y.begin(), y.begin() + k, 0.0);
    for (int i = k - 1; i >= 0; --i) {
      double sum = g[static_cast<std::size_t>(i)];
      for (int j = i + 1; j < k; ++j)
        sum -= workspace.hessenberg[static_cast<std::size_t>(i)]
                                    [static_cast<std::size_t>(j)] *
               y[static_cast<std::size_t>(j)];
      y[static_cast<std::size_t>(i)] =
          sum / workspace.hessenberg[static_cast<std::size_t>(i)]
                                    [static_cast<std::size_t>(i)];
    }
    for (int i = 0; i < k; ++i)
      workspace_axpy(y[static_cast<std::size_t>(i)],
                      workspace.basis[static_cast<std::size_t>(i)], ysol);
    matvec(ysol, r);
    for (std::size_t i = 0; i < n; ++i) r[i] = b[i] - r[i];
    beta = workspace_norm(r);
    ++used;
  }
  papply(ysol, x);
  return used;
}

inline void workspace_m5_axpy(double alpha, const Matrix5& x, Matrix5& y) {
  for (std::size_t i = 0; i < 25; ++i) y[i] += alpha * x[i];
}

inline void workspace_m5_mul(const Matrix5& a, const Matrix5& b, Matrix5& c) {
  Matrix5 product{};
  for (int row = 0; row < 5; ++row)
    for (int k = 0; k < 5; ++k) {
      const double value = a[static_cast<std::size_t>(row * 5 + k)];
      if (value == 0.0) continue;
      for (int col = 0; col < 5; ++col)
        product[static_cast<std::size_t>(row * 5 + col)] +=
            value * b[static_cast<std::size_t>(k * 5 + col)];
    }
  c = product;
}

inline void workspace_m5_vec(const Matrix5& a, const double* v, double* out) {
  for (int row = 0; row < 5; ++row) {
    double sum = 0.0;
    for (int k = 0; k < 5; ++k)
      sum += a[static_cast<std::size_t>(row * 5 + k)] * v[k];
    out[row] = sum;
  }
}

// Cached form of the legacy Gaussian elimination. Pivot selection and each
// RHS elimination operation retain the original order; only matrix-only work
// is moved to the per-Newton-step factorization.
class Matrix5Factor {
 public:
  bool factor(const Matrix5& input) {
    upper_ = input;
    elimination_.fill(0.0);
    valid_ = false;
    for (int col = 0; col < 5; ++col) {
      int pivot = col;
      double best = std::fabs(upper_[static_cast<std::size_t>(col * 5 + col)]);
      for (int row = col + 1; row < 5; ++row) {
        const double value =
            std::fabs(upper_[static_cast<std::size_t>(row * 5 + col)]);
        if (value > best) {
          best = value;
          pivot = row;
        }
      }
      if (!(best > 0.0)) return false;
      pivots_[static_cast<std::size_t>(col)] = pivot;
      if (pivot != col)
        for (int k = 0; k < 5; ++k)
          std::swap(upper_[static_cast<std::size_t>(col * 5 + k)],
                    upper_[static_cast<std::size_t>(pivot * 5 + k)]);
      const double diagonal = upper_[static_cast<std::size_t>(col * 5 + col)];
      for (int row = col + 1; row < 5; ++row) {
        const double multiplier =
            upper_[static_cast<std::size_t>(row * 5 + col)] / diagonal;
        elimination_[static_cast<std::size_t>(row * 5 + col)] = multiplier;
        if (multiplier == 0.0) continue;
        for (int k = col; k < 5; ++k)
          upper_[static_cast<std::size_t>(row * 5 + k)] -=
              multiplier * upper_[static_cast<std::size_t>(col * 5 + k)];
      }
    }
    valid_ = true;
    return true;
  }

  bool solve(const double* input, double* output) const {
    if (!valid_) return false;
    double rhs[5];
    for (int i = 0; i < 5; ++i) rhs[i] = input[i];
    for (int col = 0; col < 5; ++col) {
      const int pivot = pivots_[static_cast<std::size_t>(col)];
      if (pivot != col) std::swap(rhs[col], rhs[pivot]);
      for (int row = col + 1; row < 5; ++row) {
        const double multiplier =
            elimination_[static_cast<std::size_t>(row * 5 + col)];
        if (multiplier == 0.0) continue;
        rhs[row] -= multiplier * rhs[col];
      }
    }
    for (int row = 4; row >= 0; --row) {
      double sum = rhs[row];
      for (int col = row + 1; col < 5; ++col)
        sum -= upper_[static_cast<std::size_t>(row * 5 + col)] * output[col];
      output[row] = sum / upper_[static_cast<std::size_t>(row * 5 + row)];
    }
    return true;
  }

 private:
  Matrix5 upper_{};
  Matrix5 elimination_{};
  std::array<int, 5> pivots_{};
  bool valid_ = false;
};

class LineColumn5 {
 public:
  void reset(std::size_t rows) {
    diagonal_.resize(rows);
    lower_.resize(rows);
    upper_.resize(rows);
    reduced_.resize(rows);
    transform_.resize(rows);
    factors_.resize(rows);
    reduced_rhs_.resize(rows);
    valid_ = false;
  }

  void set_row(std::size_t row, const Matrix5& diagonal,
               const Matrix5& lower, const Matrix5& upper) {
    diagonal_[row] = diagonal;
    lower_[row] = lower;
    upper_[row] = upper;
  }

  bool factor() {
    valid_ = false;
    if (diagonal_.empty()) return false;
    reduced_[0] = diagonal_[0];
    for (std::size_t row = 1; row < diagonal_.size(); ++row) {
      Matrix5 inverse;
      if (!inverse5(reduced_[row - 1], inverse)) return false;
      workspace_m5_mul(lower_[row], inverse, transform_[row]);
      Matrix5 correction;
      workspace_m5_mul(transform_[row], upper_[row - 1], correction);
      reduced_[row] = diagonal_[row];
      workspace_m5_axpy(-1.0, correction, reduced_[row]);
    }
    for (std::size_t row = 0; row < reduced_.size(); ++row)
      if (!factors_[row].factor(reduced_[row])) return false;
    valid_ = true;
    return true;
  }

  // The caller supplies a shared flattened (cell,component) vector. Cells in
  // one column are column + nx*j. On an invalid factorization the historical
  // scalar-diagonal fallback is applied to this entire column.
  void apply(const Vec& rhs, Vec& out, const Vec& cell_diagonal,
             std::size_t nx, std::size_t column) const {
    out.resize(rhs.size());
    apply_into(rhs, out, cell_diagonal, nx, column);
  }

  // The caller sizes and initializes the shared output once before dispatch;
  // this column writes only its own cells and never resizes that buffer.
  void apply_into(const Vec& rhs, Vec& out, const Vec& cell_diagonal,
                  std::size_t nx, std::size_t column) const {
    const std::size_t rows = diagonal_.size();
    // apply_line clears the full output once so partial legacy back-substitution
    // failures leave untouched cells at the same zero value.
    if (!valid_) {
      scalar_fallback(rhs, out, cell_diagonal, nx, column);
      return;
    }

    const std::size_t first_cell = column;
    for (int k = 0; k < 5; ++k)
      reduced_rhs_[0][static_cast<std::size_t>(k)] = rhs[5 * first_cell + k];
    for (std::size_t row = 1; row < rows; ++row) {
      double product[5];
      workspace_m5_vec(transform_[row], reduced_rhs_[row - 1].data(), product);
      const std::size_t cell = column + nx * row;
      for (int k = 0; k < 5; ++k)
        reduced_rhs_[row][static_cast<std::size_t>(k)] =
            rhs[5 * cell + k] - product[k];
    }

    double next[5];
    if (!factors_.back().solve(reduced_rhs_.back().data(), next)) {
      scalar_fallback(rhs, out, cell_diagonal, nx, column);
      return;
    }
    const std::size_t last_cell = column + nx * (rows - 1);
    for (int k = 0; k < 5; ++k) out[5 * last_cell + k] = next[k];
    for (std::size_t back = rows - 1; back-- > 0;) {
      double upper_product[5];
      workspace_m5_vec(upper_[back], next, upper_product);
      double row_rhs[5];
      for (int k = 0; k < 5; ++k)
        row_rhs[k] = reduced_rhs_[back][static_cast<std::size_t>(k)] -
                     upper_product[k];
      double current[5];
      if (!factors_[back].solve(row_rhs, current)) break;
      const std::size_t cell = column + nx * back;
      for (int k = 0; k < 5; ++k) out[5 * cell + k] = current[k];
      for (int k = 0; k < 5; ++k) next[k] = current[k];
    }
  }

 private:
  static bool solve5(const Matrix5& input, const double* input_rhs,
                     double* output) {
    Matrix5 matrix = input;
    double rhs[5];
    for (int i = 0; i < 5; ++i) rhs[i] = input_rhs[i];
    for (int col = 0; col < 5; ++col) {
      int pivot = col;
      double best = std::fabs(matrix[static_cast<std::size_t>(col * 5 + col)]);
      for (int row = col + 1; row < 5; ++row) {
        const double value =
            std::fabs(matrix[static_cast<std::size_t>(row * 5 + col)]);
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
        const double multiplier =
            matrix[static_cast<std::size_t>(row * 5 + col)] / diagonal;
        if (multiplier == 0.0) continue;
        for (int k = col; k < 5; ++k)
          matrix[static_cast<std::size_t>(row * 5 + k)] -=
              multiplier * matrix[static_cast<std::size_t>(col * 5 + k)];
        rhs[row] -= multiplier * rhs[col];
      }
    }
    for (int row = 4; row >= 0; --row) {
      double sum = rhs[row];
      for (int col = row + 1; col < 5; ++col)
        sum -= matrix[static_cast<std::size_t>(row * 5 + col)] * output[col];
      output[row] = sum / matrix[static_cast<std::size_t>(row * 5 + row)];
    }
    return true;
  }

  static bool inverse5(const Matrix5& matrix, Matrix5& inverse) {
    for (int col = 0; col < 5; ++col) {
      double basis[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
      double result[5];
      basis[col] = 1.0;
      if (!solve5(matrix, basis, result)) return false;
      for (int row = 0; row < 5; ++row)
        inverse[static_cast<std::size_t>(row * 5 + col)] = result[row];
    }
    return true;
  }

  void scalar_fallback(const Vec& rhs, Vec& out, const Vec& cell_diagonal,
                       std::size_t nx, std::size_t column) const {
    for (std::size_t row = 0; row < diagonal_.size(); ++row) {
      const std::size_t cell = column + nx * row;
      const double inverse = 1.0 / cell_diagonal[cell];
      for (int k = 0; k < 5; ++k)
        out[5 * cell + k] = rhs[5 * cell + k] * inverse;
    }
  }

  std::vector<Matrix5> diagonal_, lower_, upper_, reduced_, transform_;
  std::vector<Matrix5Factor> factors_;
  mutable std::vector<std::array<double, 5>> reduced_rhs_;
  bool valid_ = false;
};

inline int apply_line_columns(const std::vector<LineColumn5>& columns,
                              const Vec& rhs, Vec& out,
                              const Vec& cell_diagonal, std::size_t nx,
                              long long requested_threads,
                              std::size_t min_columns_per_thread = 1) {
  out.assign(rhs.size(), 0.0);
  return ::s5::detail::parallel_chunks(
      columns.size(), min_columns_per_thread, requested_threads,
      [&columns, &rhs, &out, &cell_diagonal, nx](std::size_t begin,
                                                 std::size_t end) {
        for (std::size_t column = begin; column < end; ++column)
          columns[column].apply_into(rhs, out, cell_diagonal, nx, column);
      });
}

}  // namespace s5::newton_detail
