// S5 fixed-geometry cache regression tests. Expected gradients and wall
// derivatives use the pre-cache least-squares and wall reconstruction paths.
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

#include "s3_reconstruct.hpp"
#include "s5_kernel.hpp"
#include "s5_navier.hpp"
#include "s5_geometry_cache.hpp"

#define CHECK(cond) ::s5cachetest::check((cond), #cond, __FILE__, __LINE__)

namespace s5cachetest {

int failures = 0;

void check(bool ok, const char* expr, const char* file, int line) {
  if (!ok) {
    ++failures;
    std::printf("FAIL %s:%d: %s\n", file, line, expr);
  }
}

bool same_double(double a, double b) {
  if (std::memcmp(&a, &b, sizeof(double)) == 0) return true;
  return a == 0.0 && b == 0.0;
}

s5::Gas make_gas() {
  s5::Gas gas;
  gas.gamma = 1.4;
  gas.R = 287.05;
  gas.mu = 1.8e-5;
  gas.Pr = 0.72;
  gas.kappa = gas.mu * gas.cp() / gas.Pr;
  return gas;
}

struct LegacyAdjacency {
  long long other = -1;
  double d[3] = {0.0, 0.0, 0.0};
};

std::vector<std::vector<LegacyAdjacency>> legacy_adjacency(
    const s5::Mesh& mesh) {
  std::vector<std::vector<LegacyAdjacency>> adjacency(
      static_cast<std::size_t>(mesh.n_cells));
  for (std::size_t fi = 0; fi < mesh.faces.size(); ++fi) {
    const s2::FaceGeometry& face = mesh.faces[fi];
    if (face.neighbour < 0) continue;
    LegacyAdjacency forward;
    forward.other = face.neighbour;
    for (int k = 0; k < 3; ++k)
      forward.d[k] = mesh.centroid[3 * static_cast<std::size_t>(face.neighbour) +
                                   static_cast<std::size_t>(k)] -
                     mesh.centroid[3 * static_cast<std::size_t>(face.owner) +
                                   static_cast<std::size_t>(k)];
    adjacency[static_cast<std::size_t>(face.owner)].push_back(forward);
    LegacyAdjacency reverse;
    reverse.other = face.owner;
    for (int k = 0; k < 3; ++k) reverse.d[k] = -forward.d[k];
    adjacency[static_cast<std::size_t>(face.neighbour)].push_back(reverse);
  }
  for (const s5::PeriodicPair& pair : mesh.periodic) {
    if (pair.cell_a == pair.cell_b) continue;
    const std::size_t f3a = static_cast<std::size_t>(3 * pair.face_a);
    const std::size_t f3b = static_cast<std::size_t>(3 * pair.face_b);
    const std::size_t c3a = static_cast<std::size_t>(3 * pair.cell_a);
    const std::size_t c3b = static_cast<std::size_t>(3 * pair.cell_b);
    LegacyAdjacency forward;
    forward.other = pair.cell_b;
    LegacyAdjacency reverse;
    reverse.other = pair.cell_a;
    for (int k = 0; k < 3; ++k) {
      forward.d[k] = (mesh.face_centroid[f3a + static_cast<std::size_t>(k)] -
                      mesh.centroid[c3a + static_cast<std::size_t>(k)]) +
                     (mesh.centroid[c3b + static_cast<std::size_t>(k)] -
                      mesh.face_centroid[f3b + static_cast<std::size_t>(k)]);
      reverse.d[k] = -forward.d[k];
    }
    adjacency[static_cast<std::size_t>(pair.cell_a)].push_back(forward);
    adjacency[static_cast<std::size_t>(pair.cell_b)].push_back(reverse);
  }
  return adjacency;
}

template <typename ValueOf>
std::array<double, 3> legacy_gradient(
    const std::vector<LegacyAdjacency>& neighbors,
    const std::vector<s5::Prim>& primitive, long long cell, ValueOf value_of,
    int* rank_out) {
  std::vector<std::array<double, 3>> offsets;
  std::vector<double> dq;
  offsets.reserve(neighbors.size());
  dq.reserve(neighbors.size());
  const double center = value_of(primitive[static_cast<std::size_t>(cell)]);
  for (const LegacyAdjacency& neighbor : neighbors) {
    offsets.push_back({neighbor.d[0], neighbor.d[1], neighbor.d[2]});
    dq.push_back(value_of(primitive[static_cast<std::size_t>(neighbor.other)]) -
                 center);
  }
  return s3::detail::least_squares_gradient(offsets, dq, rank_out);
}

s5::Mesh periodic_mesh(const std::vector<double>& x,
                       const std::vector<double>& y) {
  s5::BoxSpec spec;
  spec.nx = static_cast<int>(x.size()) - 1;
  spec.ny = static_cast<int>(y.size()) - 1;
  spec.nz = 1;
  spec.x = x;
  spec.y = y;
  spec.z = {0.0, 1.0};
  spec.side.fill(s5::BcType::Periodic);
  return s5::make_box_mesh(spec);
}

std::vector<s2::Conservative> varying_states(const s5::Mesh& mesh,
                                              const s5::Gas& gas,
                                              int variant) {
  std::vector<s2::Conservative> states;
  states.reserve(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t c3 = 3 * static_cast<std::size_t>(c);
    const double x = mesh.centroid[c3];
    const double y = mesh.centroid[c3 + 1];
    s5::Prim q;
    q.rho = 1.1 + 0.07 * x + 0.05 * y + 0.01 * variant * x * y;
    q.u = 7.0 + 2.0 * x - 3.0 * y + variant * (0.4 * x * y + 0.2 * y);
    q.v = -1.0 + 0.5 * x + 1.25 * y + variant * (0.3 * x - 0.15 * y * y);
    q.w = 0.2 - 0.7 * x + 0.8 * y + variant * (0.1 * x * y);
    q.T = 280.0 + 35.0 * x + 70.0 * y + variant * (4.0 * x * y + 2.0 * y);
    q.p = q.rho * gas.R * q.T;
    q.a = std::sqrt(gas.gamma * q.p / q.rho);
    states.push_back(s5::conservative(q, gas));
  }
  return states;
}

void compare_cached_gradients(s5::Operator& op, const s5::Mesh& mesh,
                              const s5::Gas& gas,
                              const std::vector<s2::Conservative>& states,
                              int expected_rank) {
  s2::Diagnostics diag;
  (void)op.residual(states, diag);
  const auto adjacency = legacy_adjacency(mesh);
  std::vector<s5::Prim> primitive;
  primitive.reserve(states.size());
  for (const s2::Conservative& state : states)
    primitive.push_back(s5::primitive(state, gas));

  for (long long c = 0; c < mesh.n_cells; ++c) {
    int ranks[4] = {-1, -1, -1, -1};
    const std::array<double, 3> expected[4] = {
        legacy_gradient(adjacency[static_cast<std::size_t>(c)], primitive, c,
                        [](const s5::Prim& q) { return q.u; }, &ranks[0]),
        legacy_gradient(adjacency[static_cast<std::size_t>(c)], primitive, c,
                        [](const s5::Prim& q) { return q.v; }, &ranks[1]),
        legacy_gradient(adjacency[static_cast<std::size_t>(c)], primitive, c,
                        [](const s5::Prim& q) { return q.w; }, &ranks[2]),
        legacy_gradient(adjacency[static_cast<std::size_t>(c)], primitive, c,
                        [](const s5::Prim& q) { return q.T; }, &ranks[3])};
    double gu[3], gv[3], gw[3], gT[3];
    op.cell_gradient(c, gu, gv, gw, gT);
    const double* actual[4] = {gu, gv, gw, gT};
    for (int field = 0; field < 4; ++field) {
      CHECK(ranks[field] == expected_rank);
      for (int k = 0; k < 3; ++k)
        CHECK(same_double(actual[field][k],
                          expected[field][static_cast<std::size_t>(k)]));
    }
  }
}

void test_least_squares_cache_reuses_geometry_not_values() {
  const s5::Gas gas = make_gas();
  const s5::Mesh mesh = periodic_mesh({0.0, 0.12, 0.39, 0.72, 1.0},
                                      {0.0, 0.2, 0.63, 1.0});
  CHECK(!mesh.periodic.empty());
  s5::Options options;
  options.gas = gas;
  options.recon = s3::Reconstruction::FirstOrder;
  s5::Operator op(mesh, gas, options);

  // The same operator is evaluated with distinct states: fixed geometry may be
  // reused, but every field's neighbor-value accumulation must be refreshed.
  compare_cached_gradients(op, mesh, gas, varying_states(mesh, gas, 1), 2);
  compare_cached_gradients(op, mesh, gas, varying_states(mesh, gas, 3), 2);
}

void test_least_squares_cache_preserves_rank_deficiency() {
  const s5::Gas gas = make_gas();
  const s5::Mesh line = periodic_mesh({0.0, 0.1, 0.32, 0.7, 1.0},
                                      {0.0, 1.0});
  s5::Options options;
  options.gas = gas;
  options.recon = s3::Reconstruction::FirstOrder;
  s5::Operator line_op(line, gas, options);
  compare_cached_gradients(line_op, line, gas, varying_states(line, gas, 2), 1);

  const s5::Mesh isolated = periodic_mesh({0.0, 1.0}, {0.0, 1.0});
  s5::Operator isolated_op(isolated, gas, options);
  compare_cached_gradients(isolated_op, isolated, gas,
                           varying_states(isolated, gas, 1), 0);
}

s5::Mesh wall_mesh(int ny) {
  s5::BoxSpec spec;
  spec.nx = 1;
  spec.ny = ny;
  spec.nz = 1;
  spec.x = {0.0, 1.0};
  spec.y = ny == 3 ? std::vector<double>{0.0, 0.08, 0.27, 0.66}
                   : (ny == 2 ? std::vector<double>{0.0, 0.11, 0.57}
                              : std::vector<double>{0.0, 0.19});
  spec.z = {0.0, 1.0};
  spec.side = {s5::BcType::Periodic, s5::BcType::Periodic,
               s5::BcType::NoSlipWall, s5::BcType::SlipWall,
               s5::BcType::Periodic, s5::BcType::Periodic};
  spec.wall[2] = 0;
  s5::Mesh mesh = s5::make_box_mesh(spec);
  s5::WallGroup wall;
  wall.name = "cache-test-wall";
  wall.isothermal = true;
  wall.T_wall = 295.0;
  mesh.walls.push_back(wall);
  return mesh;
}

std::vector<s2::Conservative> wall_states(const s5::Mesh& mesh,
                                           const s5::Gas& gas, int variant) {
  std::vector<s2::Conservative> states;
  states.reserve(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const double y = mesh.centroid[3 * static_cast<std::size_t>(c) + 1];
    s5::Prim q;
    q.rho = 1.2;
    q.u = 1.0 + 0.4 * y;
    q.v = -0.2 + 0.15 * y;
    q.w = 0.05 * y;
    q.T = 300.0 + 80.0 * y + 100.0 * y * y - 20.0 * y * y * y +
          variant * (3.0 * y + y * y);
    q.p = q.rho * gas.R * q.T;
    q.a = std::sqrt(gas.gamma * q.p / q.rho);
    states.push_back(s5::conservative(q, gas));
  }
  return states;
}

long long legacy_wall_second(const s5::Mesh& mesh,
                             const std::vector<std::vector<LegacyAdjacency>>& adj,
                             long long face, long long first) {
  const s2::FaceGeometry& f = mesh.faces[static_cast<std::size_t>(face)];
  const double n[3] = {-f.s[0] / f.area, -f.s[1] / f.area, -f.s[2] / f.area};
  double best = -1.0;
  long long pick = -1;
  for (const LegacyAdjacency& a : adj[static_cast<std::size_t>(first)]) {
    const double len = std::sqrt(a.d[0] * a.d[0] + a.d[1] * a.d[1] +
                                 a.d[2] * a.d[2]);
    if (!(len > 0.0)) continue;
    const double alignment =
        (a.d[0] * n[0] + a.d[1] * n[1] + a.d[2] * n[2]) / len;
    if (alignment > best) {
      best = alignment;
      pick = a.other;
    }
  }
  return best > 0.75 ? pick : -1;
}

long long legacy_wall_third(const s5::Mesh& mesh,
                            const std::vector<std::vector<LegacyAdjacency>>& adj,
                            long long face, long long first) {
  const long long second = legacy_wall_second(mesh, adj, face, first);
  if (second < 0) return -1;
  const s2::FaceGeometry& f = mesh.faces[static_cast<std::size_t>(face)];
  const double n[3] = {-f.s[0] / f.area, -f.s[1] / f.area, -f.s[2] / f.area};
  double best = -1.0;
  long long pick = -1;
  for (const LegacyAdjacency& a : adj[static_cast<std::size_t>(second)]) {
    if (a.other == first) continue;
    const double len = std::sqrt(a.d[0] * a.d[0] + a.d[1] * a.d[1] +
                                 a.d[2] * a.d[2]);
    if (!(len > 0.0)) continue;
    const double alignment =
        (a.d[0] * n[0] + a.d[1] * n[1] + a.d[2] * n[2]) / len;
    if (alignment > best) {
      best = alignment;
      pick = a.other;
    }
  }
  return best > 0.75 ? pick : -1;
}

double legacy_wall_heat_flux(const s5::Mesh& mesh, const s5::Gas& gas,
                             const std::vector<s2::Conservative>& states,
                             const std::vector<std::vector<LegacyAdjacency>>& adj,
                             long long face) {
  const s2::FaceGeometry& f = mesh.faces[static_cast<std::size_t>(face)];
  const long long first = f.owner;
  const long long second = legacy_wall_second(mesh, adj, face, first);
  const long long third = legacy_wall_third(mesh, adj, face, first);
  const double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
  double d1 = 0.0;
  for (int k = 0; k < 3; ++k)
    d1 += (mesh.face_centroid[3 * static_cast<std::size_t>(face) +
                              static_cast<std::size_t>(k)] -
           mesh.centroid[3 * static_cast<std::size_t>(first) +
                         static_cast<std::size_t>(k)]) *
          n[k];
  double d2 = 0.0;
  if (second >= 0) {
    double distance = 0.0;
    for (int k = 0; k < 3; ++k)
      distance += (mesh.centroid[3 * static_cast<std::size_t>(second) +
                                 static_cast<std::size_t>(k)] -
                   mesh.centroid[3 * static_cast<std::size_t>(first) +
                                 static_cast<std::size_t>(k)]) *
                  (-n[k]);
    d2 = d1 + distance;
  }
  double d3 = 0.0;
  if (second >= 0 && third >= 0) {
    double distance = 0.0;
    for (int k = 0; k < 3; ++k)
      distance += (mesh.centroid[3 * static_cast<std::size_t>(third) +
                                 static_cast<std::size_t>(k)] -
                   mesh.centroid[3 * static_cast<std::size_t>(second) +
                                 static_cast<std::size_t>(k)]) *
                  (-n[k]);
    d3 = d2 + distance;
  }
  std::vector<s5::Prim> primitive;
  primitive.reserve(states.size());
  for (const s2::Conservative& state : states)
    primitive.push_back(s5::primitive(state, gas));
  const double t1 = primitive[static_cast<std::size_t>(first)].T;
  const double t2 = second >= 0 ? primitive[static_cast<std::size_t>(second)].T
                                 : t1;
  const double t3 = third >= 0 ? primitive[static_cast<std::size_t>(third)].T
                               : t2;
  const double derivative =
      third >= 0 ? s5::detail::wall_derivative_avg(
                       295.0, t1, d1, t2, d2, t3, d3)
                 : s5::detail::wall_derivative(295.0, t1, d1, t2, d2,
                                               second >= 0);
  return gas.kappa * derivative;
}

void test_wall_cache_preserves_reconstruction_and_missing_cell_fallbacks() {
  const s5::Gas gas = make_gas();
  for (int ny : {3, 2, 1}) {
    const s5::Mesh mesh = wall_mesh(ny);
    s5::Options options;
    options.gas = gas;
    options.recon = s3::Reconstruction::FirstOrder;
    s5::Operator op(mesh, gas, options);
    const auto states = wall_states(mesh, gas, 1);
    s2::Diagnostics diag;
    (void)op.residual(states, diag);
    const auto adjacency = legacy_adjacency(mesh);
    CHECK(op.wall_measures().size() == 1);
    const s5::WallMeasure& measure = op.wall_measures().front();
    const long long second = legacy_wall_second(mesh, adjacency, measure.face,
                                                mesh.faces[static_cast<std::size_t>(measure.face)].owner);
    const long long third = legacy_wall_third(mesh, adjacency, measure.face,
                                              mesh.faces[static_cast<std::size_t>(measure.face)].owner);
    CHECK((ny == 3 && second >= 0 && third >= 0) ||
          (ny == 2 && second >= 0 && third < 0) ||
          (ny == 1 && second < 0 && third < 0));
    const double expected =
        legacy_wall_heat_flux(mesh, gas, states, adjacency, measure.face);
    if (!same_double(measure.Q_w, expected))
      std::printf("wall ny=%d Q_cached=%.17g Q_legacy=%.17g\n", ny,
                  measure.Q_w, expected);
    CHECK(same_double(measure.Q_w, expected));
  }
}

void check_cached_g2(const s5::detail::WallReconstructionCache& geometry,
                     double wall, double first, double second, bool has_second) {
  const double expected = s5::detail::wall_derivative(
      wall, first, geometry.d1, second, geometry.d2, has_second);
  const double actual = s5::detail::wall_derivative(
      geometry, wall, first, second, has_second);
  CHECK(same_double(actual, expected));
}

void check_cached_g3(const s5::detail::WallReconstructionCache& geometry,
                     double wall, double first, double second, double third) {
  const double expected = s5::detail::wall_derivative_avg(
      wall, first, geometry.d1, second, geometry.d2, third, geometry.d3);
  const double actual = s5::detail::wall_derivative_avg(
      geometry, wall, first, second, third);
  CHECK(same_double(actual, expected));
}

void test_cached_wall_coefficients_keep_value_dependent_fallbacks() {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const s5::detail::WallReconstructionCache geometry =
      s5::detail::make_wall_reconstruction_cache(0.05, 0.18, 0.4);
  check_cached_g2(geometry, 295.0, 301.0, 314.0, true);
  check_cached_g2(geometry, 295.0, 301.0, 0.0, false);
  check_cached_g2(geometry, 295.0, 301.0, nan, true);
  check_cached_g3(geometry, 295.0, 301.0, 314.0, 335.0);
  check_cached_g3(geometry, 295.0, 301.0, 314.0, nan);
  check_cached_g3(geometry, 295.0, 301.0, inf, 335.0);

  const s5::detail::WallReconstructionCache invalid_cubic_width =
      s5::detail::make_wall_reconstruction_cache(0.1, 0.4, 0.5);
  check_cached_g3(invalid_cubic_width, 295.0, 301.0, 314.0, 335.0);

  const s5::detail::WallReconstructionCache tiny_geometry =
      s5::detail::make_wall_reconstruction_cache(1e-110, 3e-110, 7e-110);
  check_cached_g2(tiny_geometry, 295.0, 301.0, 314.0, true);
  check_cached_g3(tiny_geometry, 295.0, 301.0, 314.0, 335.0);

  bool old_threw = false;
  bool cached_threw = false;
  s5::ErrCode old_code = s5::ErrCode::InvalidGas;
  s5::ErrCode cached_code = s5::ErrCode::InvalidGas;
  std::string old_context;
  std::string cached_context;
  try {
    (void)s5::detail::wall_derivative_avg(295.0, nan, 0.05, 314.0, 0.18,
                                          335.0, 0.4);
  } catch (const s5::S5Error& error) {
    old_threw = true;
    old_code = error.code;
    old_context = error.context;
  }
  try {
    (void)s5::detail::wall_derivative_avg(geometry, 295.0, nan, 314.0, 335.0);
  } catch (const s5::S5Error& error) {
    cached_threw = true;
    cached_code = error.code;
    cached_context = error.context;
  }
  CHECK(old_threw);
  CHECK(cached_threw == old_threw);
  CHECK(cached_code == old_code);
  CHECK(cached_context == old_context);
}

}  // namespace s5cachetest

int main() {
  s5cachetest::test_least_squares_cache_reuses_geometry_not_values();
  s5cachetest::test_least_squares_cache_preserves_rank_deficiency();
  s5cachetest::test_wall_cache_preserves_reconstruction_and_missing_cell_fallbacks();
  s5cachetest::test_cached_wall_coefficients_keep_value_dependent_fallbacks();
  if (s5cachetest::failures == 0) {
    std::printf("ALL PASS s5_cache_tests\n");
    return 0;
  }
  std::printf("%d FAILURE(S) s5_cache_tests\n", s5cachetest::failures);
  return 1;
}
