// S3 residual assembly, geometry adapter and CFL step-size tests.
#include <cmath>
#include <cstdio>
#include <vector>

#include "s2_flux.hpp"
#include "s2_state.hpp"
#include "s2_test_util.hpp"
#include "s3_euler.hpp"

using namespace s3;

namespace {

s2::IdealGas air() { return s2::IdealGas{1.4, 287.05}; }

s2::Conservative uniform(const s2::IdealGas& gas) {
  s2::Primitive q;
  q.rho = 1.225;
  q.u = 30.0;
  q.v = 0.0;
  q.w = 0.0;
  q.p = 101325.0;
  s2::Conservative u;
  s2::Diagnostics d;
  s2::primitive_to_conservative(q, gas, u, d);
  return u;
}

bool zero_flux(const s2::Flux& f) {
  return f.mass == 0.0 && f.mx == 0.0 && f.my == 0.0 && f.mz == 0.0 &&
         f.energy == 0.0;
}

double max_abs(const s2::Flux& f) {
  return std::fmax(std::fmax(std::fabs(f.mass), std::fabs(f.mx)),
                   std::fmax(std::fmax(std::fabs(f.my), std::fabs(f.mz)),
                             std::fabs(f.energy)));
}

CartesianSpec all_periodic(int nx, int ny, int nz) {
  CartesianSpec s;
  s.nx = nx;
  s.ny = ny;
  s.nz = nz;
  s.periodic_x = true;
  s.periodic_y = true;
  s.periodic_z = true;
  return s;
}

void test_bundle_census() {
  MeshBundle b = make_cartesian_bundle(all_periodic(4, 4, 1));
  CHECK_EQ(b.view.n_cells, (long long)16);
  CHECK_EQ(b.view.interior_faces, (long long)24);
  CHECK_EQ(b.view.boundary_faces, (long long)48);
  CHECK_EQ((long long)b.bc.periodic.size(), (long long)24);
  double vsum = 0;
  for (double v : b.geom.volume) vsum += v;
  CHECK_NEAR(vsum, 1.0, 1e-15);
  CHECK_NEAR(b.geom.volume[0], 1.0 / 16.0, 1e-15);

  MeshBundle wall = make_cartesian_bundle(CartesianSpec{2, 1, 1, 2.0, 1.0, 1.0,
                                                        false, false, false});
  CHECK_EQ((long long)wall.bc.periodic.size(), (long long)0);
  CHECK_EQ(wall.view.boundary_faces, (long long)10);
  CHECK_EQ(wall.view.interior_faces, (long long)1);
  CHECK_NEAR(wall.geom.volume[0], 1.0, 1e-15);
}

void test_uniform_residual_exact() {
  const s2::IdealGas gas = air();
  const s2::Conservative U = uniform(gas);
  MeshBundle b = make_cartesian_bundle(all_periodic(4, 4, 2));
  std::vector<s2::Conservative> states(
      static_cast<std::size_t>(b.view.n_cells), U);
  FluxParams params;
  s2::Diagnostics diag;
  for (FluxScheme s : {FluxScheme::Rusanov, FluxScheme::Roe}) {
    const std::vector<s2::Flux> r =
        assemble_residual(b.view, states, gas, s, params, b.bc, diag);
    CHECK_EQ((long long)r.size(), (long long)states.size());
    bool exact = true;
    for (const s2::Flux& f : r)
      if (!zero_flux(f)) exact = false;
    CHECK(exact);
  }
  // Central is a diagnostic baseline, not a validation scheme; it is also
  // exactly zero here (same algebra), which is why it cannot discriminate.
  const std::vector<s2::Flux> rc = assemble_residual(
      b.view, states, gas, FluxScheme::Central, params, b.bc, diag);
  for (const s2::Flux& f : rc) CHECK(zero_flux(f));
}

void test_quiescent_walls() {
  const s2::IdealGas gas = air();
  s2::Primitive q;
  q.rho = 1.225;
  q.u = q.v = q.w = 0.0;
  q.p = 101325.0;
  s2::Conservative U;
  s2::Diagnostics diag;
  s2::primitive_to_conservative(q, gas, U, diag);
  CartesianSpec spec;
  spec.nx = spec.ny = spec.nz = 1;
  spec.periodic_x = spec.periodic_y = spec.periodic_z = false;
  MeshBundle b = make_cartesian_bundle(spec);
  FluxParams params;
  for (FluxScheme s : {FluxScheme::Rusanov, FluxScheme::Roe}) {
    const std::vector<s2::Flux> r =
        assemble_residual(b.view, {U}, gas, s, params, b.bc, diag);
    CHECK_EQ(r[0].mass, 0.0);
    CHECK_EQ(r[0].energy, 0.0);
    double sx = 0, sy = 0, sz = 0;
    for (const s2::FaceGeometry& f : b.view.faces) {
      CHECK_EQ(f.neighbour, (long long)-1);
      sx += f.s[0];
      sy += f.s[1];
      sz += f.s[2];
    }
    CHECK(std::fabs(r[0].mx - q.p * sx) <= 1e-9);
    CHECK(std::fabs(r[0].my - q.p * sy) <= 1e-9);
    CHECK(std::fabs(r[0].mz - q.p * sz) <= 1e-9);
    CHECK(std::fabs(sx) <= 1e-12);
    CHECK(std::fabs(sy) <= 1e-12);
    CHECK(std::fabs(sz) <= 1e-12);
  }
}

void test_stable_dt() {
  const s2::IdealGas gas = air();
  const s2::Conservative U = uniform(gas);
  MeshBundle b = make_cartesian_bundle(all_periodic(8, 8, 1));
  std::vector<s2::Conservative> states(
      static_cast<std::size_t>(b.view.n_cells), U);
  s2::Diagnostics diag;
  double dt_r = 0, dt_roe = 0;
  dt_r = stable_dt(b.view, states, gas, b.geom, b.bc, FluxScheme::Rusanov,
                   0.5, diag);
  dt_roe = stable_dt(b.view, states, gas, b.geom, b.bc, FluxScheme::Roe, 0.5,
                     diag);
  CHECK(dt_r > 0.0);
  CHECK(dt_r == dt_roe);  // same physical spectral radius estimate
  CHECK(std::isfinite(dt_r));
}

void test_error_paths() {
  const s2::IdealGas gas = air();
  const s2::Conservative U = uniform(gas);
  MeshBundle b = make_cartesian_bundle(all_periodic(4, 4, 1));
  FluxParams params;
  s2::Diagnostics diag;

  // Unsupported/missing boundary plan.
  BcPlan empty = b.bc;
  empty.boundary_kind.clear();
  bool threw = false;
  try {
    (void)assemble_residual(b.view, std::vector<s2::Conservative>(
                                         static_cast<std::size_t>(b.view.n_cells),
                                         U),
                            gas, FluxScheme::Rusanov, params, empty, diag);
  } catch (const S3Error& e) {
    threw = e.code == S3ErrCode::UnsupportedBc;
  }
  CHECK(threw);

  // State/cell count mismatch.
  threw = false;
  try {
    (void)assemble_residual(b.view, {U}, gas, FluxScheme::Rusanov, params, b.bc,
                            diag);
  } catch (const S3Error& e) {
    threw = e.code == S3ErrCode::CountMismatch;
  }
  CHECK(threw);

  // Periodic partner with wrong owner/area is rejected.
  MeshBundle p = make_cartesian_bundle(all_periodic(4, 1, 1));
  BcPlan bad = p.bc;
  bad.periodic[0].face_b = bad.periodic[1].face_b;
  threw = false;
  try {
    (void)assemble_residual(p.view, std::vector<s2::Conservative>(
                                        static_cast<std::size_t>(p.view.n_cells),
                                        U),
                            gas, FluxScheme::Rusanov, params, bad, diag);
  } catch (const S3Error& e) {
    threw = e.code == S3ErrCode::PeriodicPairMismatch;
  }
  CHECK(threw);

  // Non-positive volume in stable_dt.
  CellGeometry bad_geom = b.geom;
  bad_geom.volume[0] = 0.0;
  threw = false;
  try {
    (void)stable_dt(b.view,
                    std::vector<s2::Conservative>(
                        static_cast<std::size_t>(b.view.n_cells), U),
                    gas, bad_geom, b.bc, FluxScheme::Rusanov, 0.5, diag);
  } catch (const S3Error& e) {
    threw = e.code == S3ErrCode::InvalidParameter;
  }
  CHECK(threw);
}

void test_unit_cube(const char* path) {
  MeshBundle b = make_unit_cube_bundle(path);
  CHECK_EQ(b.view.n_cells, (long long)1);
  CHECK_EQ(b.view.boundary_faces, (long long)6);
  CHECK_EQ(b.view.interior_faces, (long long)0);
  CHECK_NEAR(b.geom.volume[0], 1.0, 1e-12);
  CHECK_EQ((long long)b.bc.boundary_kind.size(), (long long)6);
  for (BcKind k : b.bc.boundary_kind) CHECK(k == BcKind::SlipWall);
  CHECK_EQ((long long)b.bc.periodic.size(), (long long)0);
}

}  // namespace

int main(int argc, char** argv) {
  test_bundle_census();
  test_uniform_residual_exact();
  test_quiescent_walls();
  test_stable_dt();
  test_error_paths();
  if (argc > 1) test_unit_cube(argv[1]);
  else {
    std::printf("note: no unit-cube fixture argument; box test skipped\n");
    ++s2test::failures;
  }
  s2test::summary("s3_residual_tests");
  return s2test::failures == 0 ? 0 : 1;
}
