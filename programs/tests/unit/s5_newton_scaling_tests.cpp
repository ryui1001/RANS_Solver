// Independent dense checks for the production Newton preconditioner dispatch.
#include <algorithm>
#include <array>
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

std::vector<double> dense_gaussian_solve(std::vector<double> a,
                                         std::vector<double> b,
                                         std::size_t n) {
  for (std::size_t col = 0; col < n; ++col) {
    std::size_t piv = col;
    double best = std::fabs(a[col * n + col]);
    for (std::size_t r = col + 1; r < n; ++r) {
      const double v = std::fabs(a[r * n + col]);
      if (v > best) {
        best = v;
        piv = r;
      }
    }
    check_true(best > 0.0, "dense reference pivot is nonzero");
    if (piv != col) {
      for (std::size_t k = 0; k < n; ++k)
        std::swap(a[col * n + k], a[piv * n + k]);
      std::swap(b[col], b[piv]);
    }
    const double d = a[col * n + col];
    for (std::size_t r = col + 1; r < n; ++r) {
      const double f = a[r * n + col] / d;
      for (std::size_t k = col; k < n; ++k) a[r * n + k] -= f * a[col * n + k];
      b[r] -= f * b[col];
    }
  }
  std::vector<double> x(n, 0.0);
  for (std::size_t i = n; i-- > 0;) {
    double s = b[i];
    for (std::size_t k = i + 1; k < n; ++k) s -= a[i * n + k] * x[k];
    x[i] = s / a[i * n + i];
  }
  return x;
}

void test_block_tridiagonal_matches_dense_solve() {
  constexpr int ny = 4;
  constexpr int nv = 5;
  constexpr std::size_t n = static_cast<std::size_t>(ny * nv);
  using s5::newton_detail::M5;

  std::vector<M5> B(ny), L(ny), U(ny);
  for (int j = 0; j < ny; ++j) {
    B[j].fill(0.0);
    L[j].fill(0.0);
    U[j].fill(0.0);
    for (int r = 0; r < nv; ++r) {
      for (int c = 0; c < nv; ++c) {
        const double phase = 0.37 * (j + 1) + 0.19 * (r + 1) - 0.13 * (c + 1);
        B[j][r * nv + c] = (r == c ? 12.0 + 3.0 * j : 0.4 * std::sin(phase));
        if (j > 0)
          L[j][r * nv + c] =
              (r == c ? -2.5 : 0.0) + 0.3 * std::cos(phase + 0.5);
        if (j + 1 < ny)
          U[j][r * nv + c] =
              (r == c ? -1.8 : 0.0) + 0.25 * std::sin(phase + 1.1);
      }
    }
  }

  std::vector<double> dense(n * n, 0.0);
  std::vector<double> rhs_dense(n, 0.0);
  for (int j = 0; j < ny; ++j) {
    for (int r = 0; r < nv; ++r) {
      const std::size_t row = static_cast<std::size_t>(j * nv + r);
      rhs_dense[row] = 1.0 + 0.5 * static_cast<double>(row) -
                       0.2 * std::sin(static_cast<double>(row));
      for (int c = 0; c < nv; ++c) {
        dense[row * n + static_cast<std::size_t>(j * nv + c)] =
            B[j][r * nv + c];
        if (j > 0)
          dense[row * n + static_cast<std::size_t>((j - 1) * nv + c)] =
              L[j][r * nv + c];
        if (j + 1 < ny)
          dense[row * n + static_cast<std::size_t>((j + 1) * nv + c)] =
              U[j][r * nv + c];
      }
    }
  }
  const std::vector<double> expected =
      dense_gaussian_solve(dense, rhs_dense, n);

  std::vector<M5> K(ny), Bp_inv(ny);
  const bool factored = s5::newton_detail::factor_block_tridiagonal(
      ny, B.data(), L.data(), U.data(), K.data(), Bp_inv.data());
  check_true(factored, "block tridiagonal factorization succeeds");

  // Verify strided access matching c = i + nx*j (here nx=3, col i=1 -> offset 5,
  // stride 15).
  constexpr std::size_t nx = 3;
  constexpr std::size_t col_i = 1;
  constexpr std::size_t stride = nx * nv;
  std::vector<double> rhs_strided(ny * stride, -999.0);
  std::vector<double> out_strided(ny * stride, -777.0);
  for (int j = 0; j < ny; ++j)
    for (int k = 0; k < nv; ++k)
      rhs_strided[j * stride + col_i * nv + k] = rhs_dense[j * nv + k];

  std::vector<std::array<double, nv>> work(ny);
  s5::newton_detail::solve_block_tridiagonal(
      ny, K.data(), U.data(), Bp_inv.data(), &rhs_strided[col_i * nv], stride,
      &out_strided[col_i * nv], work.data());

  for (int j = 0; j < ny; ++j) {
    for (int k = 0; k < nv; ++k) {
      check_near(out_strided[j * stride + col_i * nv + k],
                 expected[j * nv + k],
                 "strided block tridiagonal matches dense Gaussian solve");
      if (col_i > 0)
        check_near(out_strided[j * stride + k], -777.0,
                   "strided solve preserves neighbouring columns");
    }
  }
}

void test_ser_next_cfl() {
  double damping = 1.0;
  const double cfl0 = 15.0;
  const double c0 = s5::newton_detail::ser_next_cfl(
      100.0, 100.0, 100.0, cfl0, 1.0, damping, 1.5, 1e12);
  check_near(c0, cfl0, "SER starts at cfl0 when norm == residual0");

  const double c1 = s5::newton_detail::ser_next_cfl(
      100.0, 10.0, 100.0, cfl0, 1.0, damping, 1.5, 1e12);
  check_near(c1, cfl0 * std::pow(10.0, 1.5),
             "SER grows as (r0/norm)^p on residual decrease");

  const double c_worsen = s5::newton_detail::ser_next_cfl(
      100.0, 20.0, 10.0, cfl0, 1.0, damping, 1.5, 1e12);
  check_near(damping, 0.25, "SER damps when residual worsens");
  check_near(c_worsen, 0.25 * cfl0 * std::pow(5.0, 1.5),
             "SER uses damped CFL after residual increase");

  const double c_cap = s5::newton_detail::ser_next_cfl(
      100.0, 1e-12, 20.0, cfl0, 1.0, damping, 1.5, 1e12);
  check_near(c_cap, 1e12, "SER caps CFL at cfl_max");
}

void test_line_sgs_matches_dense_solve() {
  constexpr int nx = 3;
  constexpr int ny = 4;
  constexpr int nv = 5;
  constexpr std::size_t nc = static_cast<std::size_t>(nx * ny);
  constexpr std::size_t n = nc * nv;
  using s5::newton_detail::M5;

  std::vector<M5> B(nc), L(nc), U(nc), Lx(nc), Ux(nc), bdiag_inv(nc);
  for (int i = 0; i < nx; ++i) {
    for (int j = 0; j < ny; ++j) {
      const std::size_t col_idx = static_cast<std::size_t>(i * ny + j);
      B[col_idx].fill(0.0);
      L[col_idx].fill(0.0);
      U[col_idx].fill(0.0);
      Lx[col_idx].fill(0.0);
      Ux[col_idx].fill(0.0);
      bdiag_inv[col_idx].fill(0.0);
      for (int r = 0; r < nv; ++r) {
        bdiag_inv[col_idx][r * nv + r] = 1.0;
        for (int c = 0; c < nv; ++c) {
          const double ph = 0.29 * (i + 1) + 0.43 * (j + 1) + 0.17 * (r - c);
          B[col_idx][r * nv + c] =
              (r == c ? 16.0 + 2.0 * i + 1.5 * j : 0.35 * std::sin(ph));
          if (j > 0)
            L[col_idx][r * nv + c] =
                (r == c ? -2.2 : 0.0) + 0.25 * std::cos(ph + 0.3);
          if (j + 1 < ny)
            U[col_idx][r * nv + c] =
                (r == c ? -1.9 : 0.0) + 0.22 * std::sin(ph + 0.7);
          if (i > 0)
            Lx[col_idx][r * nv + c] =
                (r == c ? -1.4 : 0.0) + 0.18 * std::cos(ph - 0.4);
          if (i + 1 < nx)
            Ux[col_idx][r * nv + c] =
                (r == c ? -1.2 : 0.0) + 0.15 * std::sin(ph - 0.9);
        }
      }
    }
  }

  std::vector<M5> K(nc), Bp_inv(nc);
  std::vector<char> line_ok(nx, 0);
  for (int i = 0; i < nx; ++i) {
    const std::size_t off = static_cast<std::size_t>(i * ny);
    line_ok[i] = s5::newton_detail::factor_block_tridiagonal(
                     ny, &B[off], &L[off], &U[off], &K[off], &Bp_inv[off])
                     ? 1
                     : 0;
    check_true(line_ok[i] == 1, "Line-SGS column factorization succeeds");
  }

  // Build dense Dx, Lx_dense, Ux_dense in c = i + nx*j ordering.
  std::vector<double> Dx(n * n, 0.0), Lx_d(n * n, 0.0), Ux_d(n * n, 0.0);
  for (int i = 0; i < nx; ++i) {
    for (int j = 0; j < ny; ++j) {
      const std::size_t col_idx = static_cast<std::size_t>(i * ny + j);
      const std::size_t c = static_cast<std::size_t>(i + nx * j);
      for (int r = 0; r < nv; ++r) {
        const std::size_t row = c * nv + static_cast<std::size_t>(r);
        for (int q = 0; q < nv; ++q) {
          Dx[row * n + c * nv + q] = B[col_idx][r * nv + q];
          if (j > 0) {
            const std::size_t cm = static_cast<std::size_t>(i + nx * (j - 1));
            Dx[row * n + cm * nv + q] = L[col_idx][r * nv + q];
          }
          if (j + 1 < ny) {
            const std::size_t cp = static_cast<std::size_t>(i + nx * (j + 1));
            Dx[row * n + cp * nv + q] = U[col_idx][r * nv + q];
          }
          if (i > 0) {
            const std::size_t cl = static_cast<std::size_t>((i - 1) + nx * j);
            Lx_d[row * n + cl * nv + q] = Lx[col_idx][r * nv + q];
          }
          if (i + 1 < nx) {
            const std::size_t cr = static_cast<std::size_t>((i + 1) + nx * j);
            Ux_d[row * n + cr * nv + q] = Ux[col_idx][r * nv + q];
          }
        }
      }
    }
  }

  std::vector<double> rhs(n, 0.0);
  for (std::size_t idx = 0; idx < n; ++idx)
    rhs[idx] = 1.0 + 0.3 * std::sin(0.41 * static_cast<double>(idx));

  // Independent dense reference for (Dx + Lx) Dx^-1 (Dx + Ux) x = rhs:
  // Step 1: (Dx + Lx) x^* = rhs; Step 2: (Dx + Ux) x = Dx x^*.
  std::vector<double> D_plus_L(n * n), D_plus_U(n * n);
  for (std::size_t q = 0; q < n * n; ++q) {
    D_plus_L[q] = Dx[q] + Lx_d[q];
    D_plus_U[q] = Dx[q] + Ux_d[q];
  }
  const std::vector<double> xstar = dense_gaussian_solve(D_plus_L, rhs, n);
  std::vector<double> Dx_xstar(n, 0.0);
  for (std::size_t r = 0; r < n; ++r)
    for (std::size_t c = 0; c < n; ++c) Dx_xstar[r] += Dx[r * n + c] * xstar[c];
  const std::vector<double> expected =
      dense_gaussian_solve(D_plus_U, Dx_xstar, n);

  std::vector<double> out(n, 0.0);
  std::vector<double> rhs_scratch(ny * nv, 0.0), sol_scratch(ny * nv, 0.0);
  std::vector<std::array<double, nv>> work(ny);
  s5::newton_detail::apply_line_sgs(
      nx, ny, K.data(), U.data(), Bp_inv.data(), line_ok.data(),
      bdiag_inv.data(), Lx.data(), Ux.data(), rhs.data(), out.data(),
      rhs_scratch.data(), sol_scratch.data(), work.data());

  for (std::size_t idx = 0; idx < n; ++idx)
    check_near(out[idx], expected[idx],
               "Line-SGS matches dense (Dx+Lx) Dx^-1 (Dx+Ux) solve");
}

void test_eisenstat_walker_and_ser_safety() {
  using s5::newton_detail::eisenstat_walker_eta;
  using s5::newton_detail::ser_next_cfl;

  check_near(eisenstat_walker_eta(10.0, 10.0), 0.02,
             "EW Type 2 caps initial/flat ratio at eta_max=0.02");
  check_near(eisenstat_walker_eta(0.05, 1.0), 0.9 * std::pow(0.05, 1.5),
             "EW Type 2 scales as gamma * (norm/prev)^alpha");
  check_near(eisenstat_walker_eta(1e-5, 1.0), 1e-4,
             "EW Type 2 floors at eta_min near convergence");
  check_near(eisenstat_walker_eta(20.0, 10.0), 0.02,
             "EW Type 2 returns eta_max when residual increases");
  check_near(eisenstat_walker_eta(1.0, 0.0), 0.02,
             "EW Type 2 guards zero prev_norm");

  // SER safety controls: 2.0x max growth cap and monotone CFL preservation.
  double damping = 1.0;
  const double cfl0 = 15.0;
  const double prev_cfl = 127.0;
  // Without cap, cfl0 * (100/1)^1.5 = 15000 (cf. 127 -> 1180 jump); cap <= 2x.
  const double capped = ser_next_cfl(100.0, 1.0, 10.0, cfl0, 1.0, damping, 1.5,
                                     1e12, prev_cfl, 0.1, 2.0);
  check_near(capped, 2.0 * prev_cfl, "SER caps 1-step CFL growth at 2.0x");

  double d_lin = 1.0;
  const double keep_lin = ser_next_cfl(100.0, 1.0, 10.0, cfl0, 1.0, d_lin, 1.5,
                                       1e12, 200.0, 0.9, 2.0);
  check_true(keep_lin >= 200.0 - 1e-12 && keep_lin <= 400.0 + 1e-12,
             "SER does not drop CFL on linear_res > 0.5");

  double d_alpha = 1.0;
  const double keep_alpha = ser_next_cfl(100.0, 5.0, 10.0, cfl0, 0.05, d_alpha,
                                         1.5, 1e12, 200.0, 0.1, 2.0);
  check_near(keep_alpha, 200.0,
             "SER preserves prev_cfl when alpha < 0.25 (admissible)");

  double d_pure = 1.0;
  const double keep_pure = ser_next_cfl(100.0, 1.0, 1.5, cfl0, 1.0, d_pure,
                                        1.5, 1e12, 1e8, 0.8, 2.0);
  check_true(keep_pure >= 1e8 - 1.0,
             "SER does not pull cfl=1e8 back to cfl0*ratio^p");

  double d_floor = 0.1;
  const double c_floor = ser_next_cfl(100.0, 100.0, 100.0, cfl0, 1.0, d_floor,
                                      1.5, 1e12, 0.0, 0.0, 2.0);
  check_true(c_floor >= 2.0 - 1e-12,
             "SER enforces cfl_floor >= 2.0 rather than collapsing to 0.15");
}

double dense_det5(const s5::newton_detail::M5& m) {
  std::array<double, 25> a = m;
  double det = 1.0;
  for (int col = 0; col < 5; ++col) {
    int piv = col;
    double best = std::fabs(a[col * 5 + col]);
    for (int r = col + 1; r < 5; ++r) {
      const double v = std::fabs(a[r * 5 + col]);
      if (v > best) {
        best = v;
        piv = r;
      }
    }
    if (!(best > 0.0)) return 0.0;
    if (piv != col) {
      for (int k = 0; k < 5; ++k) std::swap(a[col * 5 + k], a[piv * 5 + k]);
      det = -det;
    }
    det *= a[col * 5 + col];
    for (int r = col + 1; r < 5; ++r) {
      const double f = a[r * 5 + col] / a[col * 5 + col];
      for (int k = col; k < 5; ++k) a[r * 5 + k] -= f * a[col * 5 + k];
    }
  }
  return det;
}

void test_weiss_smith_gamma() {
  using s5::newton_detail::M5;
  const double gamma = 1.4;
  const double R = 287.05;
  const double rho = 1.2;
  const double p = 101325.0;
  const double T = p / (rho * R);
  const double a = std::sqrt(gamma * p / rho);

  // Supersonic / sonic limit M >= 1 => Gamma == I.
  for (double mach : {1.0, 2.3}) {
    M5 G{};
    s5::newton_detail::weiss_smith_gamma(rho, mach * a, 0.1 * a, 0.0, p, gamma,
                                         0.05, G);
    for (int r = 0; r < 5; ++r)
      for (int c = 0; c < 5; ++c)
        check_near(G[r * 5 + c], r == c ? 1.0 : 0.0,
                   "Weiss-Smith Gamma reduces to I for M >= 1");
  }

  // Low-Mach: compare against explicit (dU/dQ) * Gamma_q * (dQ/dU) where
  // Q = (p, u, v, w, T) and check positive eigenvalues / determinant = a^2/ur^2.
  const double m_cut = 0.05;
  const double u = 0.12 * a;
  const double v = -0.04 * a;
  const double w = 0.02 * a;
  const double q2 = u * u + v * v + w * w;
  const double umag = std::sqrt(q2);
  const double ur = std::min(a, std::max(umag, m_cut * a));

  M5 G{};
  s5::newton_detail::weiss_smith_gamma(rho, u, v, w, p, gamma, m_cut, G);

  // Explicit dU/dQ, Gamma_q, dQ/dU in Q = (p, u, v, w, T) space.
  const double cp = gamma * R / (gamma - 1.0);
  const double rho_p = 1.0 / (R * T);
  const double rho_T = -rho / T;
  const double H = cp * T + 0.5 * q2;
  const double theta = 1.0 / (ur * ur) - rho_T / (rho * cp);

  std::vector<double> dUdQ(25, 0.0), dQdU(25, 0.0), Gamma_q(25, 0.0);
  // dU/dQ
  dUdQ[0 * 5 + 0] = rho_p;
  dUdQ[0 * 5 + 4] = rho_T;
  dUdQ[1 * 5 + 0] = rho_p * u;
  dUdQ[1 * 5 + 1] = rho;
  dUdQ[1 * 5 + 4] = rho_T * u;
  dUdQ[2 * 5 + 0] = rho_p * v;
  dUdQ[2 * 5 + 2] = rho;
  dUdQ[2 * 5 + 4] = rho_T * v;
  dUdQ[3 * 5 + 0] = rho_p * w;
  dUdQ[3 * 5 + 3] = rho;
  dUdQ[3 * 5 + 4] = rho_T * w;
  dUdQ[4 * 5 + 0] = rho_p * H - 1.0;
  dUdQ[4 * 5 + 1] = rho * u;
  dUdQ[4 * 5 + 2] = rho * v;
  dUdQ[4 * 5 + 3] = rho * w;
  dUdQ[4 * 5 + 4] = rho_T * H + rho * cp;

  // dQ/dU = (dU/dQ)^-1
  for (int col = 0; col < 5; ++col) {
    std::vector<double> e(5, 0.0);
    e[col] = 1.0;
    const std::vector<double> col_inv = dense_gaussian_solve(dUdQ, e, 5);
    for (int row = 0; row < 5; ++row) dQdU[row * 5 + col] = col_inv[row];
  }

  // Gamma_q = (dU/dQ)^-1 * Gamma_U
  std::vector<double> Gamma_U = dUdQ;
  Gamma_U[0 * 5 + 0] = theta;
  Gamma_U[1 * 5 + 0] = theta * u;
  Gamma_U[2 * 5 + 0] = theta * v;
  Gamma_U[3 * 5 + 0] = theta * w;
  Gamma_U[4 * 5 + 0] = theta * H - 1.0;
  for (int r = 0; r < 5; ++r)
    for (int c = 0; c < 5; ++c)
      for (int k = 0; k < 5; ++k)
        Gamma_q[r * 5 + c] += dQdU[r * 5 + k] * Gamma_U[k * 5 + c];

  std::vector<double> tmp(25, 0.0), expected(25, 0.0);
  for (int r = 0; r < 5; ++r)
    for (int c = 0; c < 5; ++c)
      for (int k = 0; k < 5; ++k)
        tmp[r * 5 + c] += dUdQ[r * 5 + k] * Gamma_q[k * 5 + c];
  for (int r = 0; r < 5; ++r)
    for (int c = 0; c < 5; ++c)
      for (int k = 0; k < 5; ++k)
        expected[r * 5 + c] += tmp[r * 5 + k] * dQdU[k * 5 + c];

  for (int idx = 0; idx < 25; ++idx)
    check_near(G[idx], expected[idx],
               "Weiss-Smith Gamma matches (dU/dQ) Gamma_q (dQ/dU)");

  const double det = dense_det5(G);
  const double expected_det = (a * a) / (ur * ur);
  check_near(det, expected_det, "Weiss-Smith Gamma det == (a/ur)^2 > 0");

  // Near-stagnation cutoff: |u| = 0 uses M_cut * a, remaining finite & > 0.
  M5 G_stag{};
  s5::newton_detail::weiss_smith_gamma(rho, 0.0, 0.0, 0.0, p, gamma, m_cut,
                                       G_stag);
  check_near(dense_det5(G_stag), 1.0 / (m_cut * m_cut),
             "Weiss-Smith Gamma respects M_cut floor at stagnation");
}
}  // namespace

int main() {
  test_production_sweep_and_line_dispatch();
  test_production_scalar_jacobi_dispatch();
  test_production_block_jacobi_dispatch();
  test_production_identity_dispatch();
  test_unknown_mode_preserves_legacy_fallback();
  test_nonfinite_comparisons_fail();
  test_block_tridiagonal_matches_dense_solve();
  test_ser_next_cfl();
  test_line_sgs_matches_dense_solve();
  test_eisenstat_walker_and_ser_safety();
  test_weiss_smith_gamma();
  if (failures != 0) {
    std::printf("%d failure(s)\n", failures);
    return 1;
  }
  std::puts("ALL PASS s5_newton_scaling_tests");
  return 0;
}
