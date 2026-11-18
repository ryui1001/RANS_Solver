// Independent unit tests for S5 Blasius Grid Sequencing (D-13) interpolation.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

#include "s5_navier.hpp"

namespace s5::blasius_detail {
std::vector<double> blasius_eta_nodes(int ny);
std::vector<s2::Conservative> interpolate_grid_states(
    const Mesh& coarse_mesh, int coarse_nx, int coarse_ny,
    const std::vector<s2::Conservative>& coarse_states,
    const Mesh& fine_mesh, int fine_nx, int fine_ny,
    const Gas& gas);
void eval_blasius_similarity(double eta, double& f, double& fp, double& gv);
std::vector<s2::Conservative> initialize_blasius_profile_states(
    const Mesh& mesh, double p_inf, double T_inf, double U_inf, double nu,
    const Gas& gas);
}  // namespace s5::blasius_detail

namespace {

int failures = 0;

void check(bool ok, const char* expr, const char* file, int line) {
  if (!ok) {
    ++failures;
    std::printf("FAIL %s:%d: %s\n", file, line, expr);
  }
}

void check_near(double actual, double expected, double rel, const char* expr,
                const char* file, int line) {
  const double scale = std::fmax(1.0, std::fmax(std::fabs(actual), std::fabs(expected)));
  const double err = std::fabs(actual - expected);
  if (!std::isfinite(err) || err > rel * scale) {
    ++failures;
    std::printf("FAIL %s:%d: %s (actual=%.17g expected=%.17g err=%.3g)\n",
                file, line, expr, actual, expected, err);
  }
}

#define CHECK(cond) check((cond), #cond, __FILE__, __LINE__)
#define CHECK_NEAR(a, b, rel) \
  check_near((a), (b), (rel), #a " ~ " #b, __FILE__, __LINE__)

struct BlasiusParams {
  double p = 41368.54;
  double T = 388.889;
  double U = 39.5326;
  double nu = 6.042817e-5;
  double L = 0.3048;
  double gamma = 1.4;
  double R = 287.05;
  double Pr = 0.72;
  double rho = p / (R * T);
  s5::Gas gas() const {
    s5::Gas g;
    g.gamma = gamma;
    g.R = R;
    g.mu = rho * nu;
    g.Pr = Pr;
    g.kappa = g.mu * (gamma * R / (gamma - 1.0)) / Pr;
    return g;
  }
};

s5::Mesh make_blasius_mesh(int nx, int ny, const BlasiusParams& bp) {
  s5::FlatPlateSpec spec;
  spec.nx = nx;
  spec.ny = ny;
  spec.nz = 1;
  spec.x_min = -0.2549 * bp.L;
  spec.L = bp.L;
  spec.U = bp.U;
  spec.nu = bp.nu;
  spec.eta = s5::blasius_detail::blasius_eta_nodes(ny);
  return s5::make_flat_plate_mesh(spec);
}

bool bitwise_equal(const s2::Conservative& a, const s2::Conservative& b) {
  return std::memcmp(&a.rho, &b.rho, sizeof(double)) == 0 &&
         std::memcmp(&a.rho_u, &b.rho_u, sizeof(double)) == 0 &&
         std::memcmp(&a.rho_v, &b.rho_v, sizeof(double)) == 0 &&
         std::memcmp(&a.rho_w, &b.rho_w, sizeof(double)) == 0 &&
         std::memcmp(&a.rho_E, &b.rho_E, sizeof(double)) == 0;
}

void test_uniform_freestream_preservation() {
  const BlasiusParams bp;
  const s5::Gas gas = bp.gas();
  const s5::Mesh coarse = make_blasius_mesh(64, 48, bp);
  const s5::Mesh fine = make_blasius_mesh(128, 64, bp);

  s5::Prim q0;
  q0.rho = bp.rho;
  q0.u = bp.U;
  q0.v = 0.0;
  q0.w = 0.0;
  q0.p = bp.p;
  q0.T = bp.T;
  q0.a = std::sqrt(bp.gamma * bp.p / bp.rho);
  const s2::Conservative u0 = s5::conservative(q0, gas);

  const std::vector<s2::Conservative> coarse_states(
      static_cast<std::size_t>(coarse.n_cells), u0);
  const std::vector<s2::Conservative> fine_states =
      s5::blasius_detail::interpolate_grid_states(
          coarse, 64, 48, coarse_states, fine, 128, 64, gas);

  CHECK(fine_states.size() == static_cast<std::size_t>(fine.n_cells));
  for (std::size_t c = 0; c < fine_states.size(); ++c) {
    CHECK(bitwise_equal(fine_states[c], u0));
  }
}

void test_boundary_layer_monotonicity_and_positivity() {
  const BlasiusParams bp;
  const s5::Gas gas = bp.gas();
  const s5::Mesh m64 = make_blasius_mesh(64, 48, bp);
  const s5::Mesh m128 = make_blasius_mesh(128, 64, bp);
  const s5::Mesh m256 = make_blasius_mesh(256, 96, bp);

  const double bl_scale = std::sqrt(2.0 * bp.nu * bp.L / bp.U);
  std::vector<s2::Conservative> u64(static_cast<std::size_t>(m64.n_cells));

  double rho_min = 1e300, rho_max = -1e300;
  double u_min = 1e300, u_max = -1e300;
  double p_min = 1e300, p_max = -1e300;

  for (long long c = 0; c < m64.n_cells; ++c) {
    const double x = m64.centroid[3 * static_cast<std::size_t>(c) + 0];
    const double y = m64.centroid[3 * static_cast<std::size_t>(c) + 1];
    const double x_pos = std::fmax(0.05 * bp.L, x);
    const double delta = 2.0 * bl_scale * std::sqrt(x_pos / bp.L);
    s5::Prim w;
    w.u = bp.U * (0.02 + 0.98 * std::tanh(y / delta));
    w.v = 0.005 * bp.U * (1.0 - std::exp(-y / delta));
    w.w = 0.0;
    w.p = bp.p * (1.0 + 1e-4 * (x / bp.L));
    w.T = bp.T * (1.0 + 0.02 * std::exp(-y / delta));
    w.rho = w.p / (gas.R * w.T);
    w.a = std::sqrt(gas.gamma * w.p / w.rho);
    u64[static_cast<std::size_t>(c)] = s5::conservative(w, gas);
    rho_min = std::fmin(rho_min, w.rho);
    rho_max = std::fmax(rho_max, w.rho);
    u_min = std::fmin(u_min, w.u);
    u_max = std::fmax(u_max, w.u);
    p_min = std::fmin(p_min, w.p);
    p_max = std::fmax(p_max, w.p);
  }

  const std::vector<s2::Conservative> u128 =
      s5::blasius_detail::interpolate_grid_states(m64, 64, 48, u64, m128, 128,
                                                  64, gas);
  const std::vector<s2::Conservative> u256 =
      s5::blasius_detail::interpolate_grid_states(m128, 128, 64, u128, m256,
                                                  256, 96, gas);

  auto verify_grid = [&](const s5::Mesh& mesh, int nx, int ny,
                         const std::vector<s2::Conservative>& states) {
    CHECK(states.size() == static_cast<std::size_t>(nx) * ny);
    const s2::IdealGas ideal = gas.ideal();
    s2::Diagnostics diag;
    for (int i = 0; i < nx; ++i) {
      double prev_u = -1.0;
      for (int j = 0; j < ny; ++j) {
        const std::size_t c =
            static_cast<std::size_t>(i) +
            static_cast<std::size_t>(nx) * static_cast<std::size_t>(j);
        CHECK(s2::validate_conservative(states[c], ideal, diag,
                                        static_cast<long long>(c)));
        const s5::Prim w = s5::primitive(states[c], gas);
        CHECK(w.rho >= rho_min * (1.0 - 1e-14) &&
              w.rho <= rho_max * (1.0 + 1e-14));
        CHECK(w.u >= u_min * (1.0 - 1e-14) && w.u <= u_max * (1.0 + 1e-14));
        CHECK(w.p >= p_min * (1.0 - 1e-14) && w.p <= p_max * (1.0 + 1e-14));
        if (j > 0) CHECK(w.u >= prev_u - 1e-14 * bp.U);
        prev_u = w.u;
      }
    }
    (void)mesh;
  };

  verify_grid(m128, 128, 64, u128);
  verify_grid(m256, 256, 96, u256);
}

void test_64x48_to_128x64_bilinear_exactness_and_clamping() {
  const BlasiusParams bp;
  const s5::Gas gas = bp.gas();
  const s5::Mesh coarse = make_blasius_mesh(64, 48, bp);
  const s5::Mesh fine = make_blasius_mesh(128, 64, bp);

  const double xc_min = coarse.centroid[0];
  const double xc_max = coarse.centroid[3 * 63 + 0];
  const double yc_min = coarse.centroid[1];
  const double yc_max = coarse.centroid[3 * (64 * 47) + 1];

  auto analytic = [&](double x, double y) {
    s5::Prim w;
    w.rho = bp.rho * (1.0 + 0.08 * (x / bp.L) + 0.05 * (y / yc_max));
    w.u = bp.U * (0.2 + 0.3 * (x / bp.L) + 0.6 * (y / yc_max));
    w.v = 0.05 * bp.U * (0.5 + (x / bp.L) - 0.3 * (y / yc_max));
    w.w = 0.01 * bp.U * ((x / bp.L) + (y / yc_max));
    w.p = bp.p * (1.0 - 0.04 * (x / bp.L) + 0.03 * (y / yc_max));
    w.T = w.p / (gas.R * w.rho);
    w.a = std::sqrt(gas.gamma * w.p / w.rho);
    return w;
  };

  std::vector<s2::Conservative> coarse_states(
      static_cast<std::size_t>(coarse.n_cells));
  for (long long c = 0; c < coarse.n_cells; ++c) {
    const double x = coarse.centroid[3 * static_cast<std::size_t>(c) + 0];
    const double y = coarse.centroid[3 * static_cast<std::size_t>(c) + 1];
    coarse_states[static_cast<std::size_t>(c)] =
        s5::conservative(analytic(x, y), gas);
  }

  const std::vector<s2::Conservative> fine_states =
      s5::blasius_detail::interpolate_grid_states(
          coarse, 64, 48, coarse_states, fine, 128, 64, gas);

  int clamped_count = 0;
  int interior_count = 0;
  for (long long c = 0; c < fine.n_cells; ++c) {
    const double x = fine.centroid[3 * static_cast<std::size_t>(c) + 0];
    const double y = fine.centroid[3 * static_cast<std::size_t>(c) + 1];
    const double xc = std::fmin(xc_max, std::fmax(xc_min, x));
    const double yc = std::fmin(yc_max, std::fmax(yc_min, y));
    if (xc != x || yc != y) {
      ++clamped_count;
    } else {
      ++interior_count;
    }
    const s5::Prim expected = analytic(xc, yc);
    const s5::Prim actual =
        s5::primitive(fine_states[static_cast<std::size_t>(c)], gas);
    CHECK_NEAR(actual.rho, expected.rho, 1e-12);
    CHECK_NEAR(actual.u, expected.u, 1e-12);
    CHECK_NEAR(actual.v, expected.v, 1e-12);
    CHECK_NEAR(actual.w, expected.w, 1e-12);
    CHECK_NEAR(actual.p, expected.p, 1e-12);
  }
  CHECK(clamped_count > 0);
  CHECK(interior_count > 0);
}

void test_invalid_inputs_rejected() {
  const BlasiusParams bp;
  const s5::Gas gas = bp.gas();
  const s5::Mesh coarse = make_blasius_mesh(8, 6, bp);
  const s5::Mesh fine = make_blasius_mesh(16, 8, bp);

  s5::Prim q0;
  q0.rho = bp.rho;
  q0.u = bp.U;
  q0.p = bp.p;
  q0.T = bp.T;
  q0.a = std::sqrt(bp.gamma * bp.p / bp.rho);
  const s2::Conservative u0 = s5::conservative(q0, gas);

  bool caught_count = false;
  try {
    (void)s5::blasius_detail::interpolate_grid_states(
        coarse, 8, 6, std::vector<s2::Conservative>(10, u0), fine, 16, 8, gas);
  } catch (const s5::S5Error&) {
    caught_count = true;
  }
  CHECK(caught_count);

  std::vector<s2::Conservative> bad_states(
      static_cast<std::size_t>(coarse.n_cells), u0);
  bad_states[0].rho = -1.0;
  bool caught_nonpos = false;
  try {
    (void)s5::blasius_detail::interpolate_grid_states(
        coarse, 8, 6, bad_states, fine, 16, 8, gas);
  } catch (const s5::S5Error&) {
    caught_nonpos = true;
  }
  CHECK(caught_nonpos);
}

void test_blasius_similarity_table_properties() {
  double f0 = 1.0, fp0 = 1.0, gv0 = 1.0;
  s5::blasius_detail::eval_blasius_similarity(0.0, f0, fp0, gv0);
  CHECK(f0 == 0.0 && fp0 == 0.0 && gv0 == 0.0);

  double f_eps = 0.0, fp_eps = 0.0, gv_eps = 0.0;
  s5::blasius_detail::eval_blasius_similarity(0.002, f_eps, fp_eps, gv_eps);
  CHECK_NEAR(fp_eps / 0.002, 0.46959998836, 1e-6);

  double prev_f = -1.0, prev_fp = -1.0, prev_gv = -1.0;
  for (int k = 0; k <= 500; ++k) {
    const double eta = 0.1 * static_cast<double>(k);
    double f = 0.0, fp = 0.0, gv = 0.0;
    s5::blasius_detail::eval_blasius_similarity(eta, f, fp, gv);
    CHECK(std::isfinite(f) && std::isfinite(fp) && std::isfinite(gv));
    CHECK(f >= prev_f);
    CHECK(fp >= prev_fp && fp <= 1.0);
    CHECK(gv >= prev_gv);
    prev_f = f;
    prev_fp = fp;
    prev_gv = gv;
  }

  double f_far = 0.0, fp_far = 0.0, gv_far = 0.0;
  s5::blasius_detail::eval_blasius_similarity(50.0, f_far, fp_far, gv_far);
  CHECK_NEAR(fp_far, 1.0, 1e-12);
  CHECK_NEAR(gv_far, 1.2167806, 1e-5);
}

void test_blasius_profile_initialization() {
  const BlasiusParams bp;
  const s5::Gas gas = bp.gas();
  const s2::IdealGas ideal = gas.ideal();

  s5::Prim q0;
  q0.rho = bp.rho;
  q0.u = bp.U;
  q0.v = 0.0;
  q0.w = 0.0;
  q0.p = bp.p;
  q0.T = bp.T;
  q0.a = std::sqrt(bp.gamma * bp.p / bp.rho);
  const s2::Conservative u_inf = s5::conservative(q0, gas);

  const double T_aw =
      bp.T + std::sqrt(gas.Pr) * (0.5 * bp.U * bp.U / gas.cp());

  const int grids[4][3] = {{64, 48, 0}, {128, 64, 0}, {256, 96, 0}, {64, 48, 3}};
  for (int gi = 0; gi < 4; ++gi) {
    const int nx = grids[gi][0];
    const int ny = grids[gi][1];
    s5::FlatPlateSpec spec;
    spec.nx = nx;
    spec.ny = ny;
    spec.nz = 1;
    spec.x_min = -0.2549 * bp.L;
    spec.L = bp.L;
    spec.U = bp.U;
    spec.nu = bp.nu;
    spec.x_cluster = static_cast<double>(grids[gi][2]);
    spec.eta = s5::blasius_detail::blasius_eta_nodes(ny);
    const s5::Mesh mesh = s5::make_flat_plate_mesh(spec);

    const std::vector<s2::Conservative> states =
        s5::blasius_detail::initialize_blasius_profile_states(
            mesh, bp.p, bp.T, bp.U, bp.nu, gas);
    CHECK(states.size() == static_cast<std::size_t>(mesh.n_cells));

    s2::Diagnostics diag;
    int upstream_count = 0;
    int plate_count = 0;
    double u_wall_first = -1.0;
    double u_wall_last = -1.0;

    for (int i = 0; i < nx; ++i) {
      const double xc = mesh.centroid[3 * static_cast<std::size_t>(i) + 0];
      double prev_u = -1.0;
      for (int j = 0; j < ny; ++j) {
        const std::size_t c =
            static_cast<std::size_t>(i) +
            static_cast<std::size_t>(nx) * static_cast<std::size_t>(j);
        CHECK(s2::validate_conservative(states[c], ideal, diag,
                                        static_cast<long long>(c)));
        const s5::Prim w = s5::primitive(states[c], gas);
        CHECK_NEAR(w.p, bp.p, 1e-13);
        CHECK(w.w == 0.0);
        if (xc <= 0.0) {
          ++upstream_count;
          CHECK(bitwise_equal(states[c], u_inf));
        } else {
          ++plate_count;
          CHECK(w.u >= 0.0 && w.u <= bp.U * (1.0 + 1e-14));
          CHECK(w.v >= 0.0 && w.v < 0.25 * bp.U);
          CHECK(w.T >= bp.T * (1.0 - 1e-14) && w.T <= T_aw * (1.0 + 1e-14));
          if (j > 0) CHECK(w.u >= prev_u - 1e-14 * bp.U);
          prev_u = w.u;
          if (j == 0) {
            CHECK(w.u < bp.U);
            if (xc >= 0.05 * bp.L) CHECK(w.u < 0.25 * bp.U);
            CHECK(w.v < 0.01 * bp.U);
            if (u_wall_first < 0.0) u_wall_first = w.u;
            u_wall_last = w.u;
          }
          if (j == ny - 1) {
            CHECK_NEAR(w.u, bp.U, 1e-12);
            CHECK_NEAR(w.T, bp.T, 1e-12);
          }
        }
      }
    }
    CHECK(upstream_count > 0);
    CHECK(plate_count > 0);
    // Boundary layer thickens downstream, so near-wall u at constant y_0 drops.
    CHECK(u_wall_last < u_wall_first);
  }

  bool caught_bad_u = false;
  try {
    const s5::Mesh m = make_blasius_mesh(8, 6, bp);
    (void)s5::blasius_detail::initialize_blasius_profile_states(
        m, bp.p, bp.T, -1.0, bp.nu, gas);
  } catch (const s5::S5Error&) {
    caught_bad_u = true;
  }
  CHECK(caught_bad_u);
}

}  // namespace

int main() {
  test_uniform_freestream_preservation();
  test_boundary_layer_monotonicity_and_positivity();
  test_64x48_to_128x64_bilinear_exactness_and_clamping();
  test_invalid_inputs_rejected();
  test_blasius_similarity_table_properties();
  test_blasius_profile_initialization();
  if (failures != 0) {
    std::printf("%d Blasius sequencing checks failed\n", failures);
    return 1;
  }
  std::puts("ALL PASS");
  return 0;
}
