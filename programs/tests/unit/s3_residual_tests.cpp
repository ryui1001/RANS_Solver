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

s2::Conservative make_state(const s2::IdealGas& gas, double rho, double u,
                            double v, double w, double p) {
  s2::Primitive q;
  q.rho = rho;
  q.u = u;
  q.v = v;
  q.w = w;
  q.p = p;
  s2::Conservative out;
  s2::Diagnostics diag;
  s2::primitive_to_conservative(q, gas, out, diag);
  return out;
}

bool flux_near(const s2::Flux& a, const s2::Flux& b, double rel) {
  const double sa = max_abs(a);
  const double sb = max_abs(b);
  const double scale = std::fmax(sa, sb);
  if (scale == 0.0)
    return std::fabs(a.mass - b.mass) == 0.0 &&
           std::fabs(a.mx - b.mx) == 0.0 && std::fabs(a.my - b.my) == 0.0 &&
           std::fabs(a.mz - b.mz) == 0.0 &&
           std::fabs(a.energy - b.energy) == 0.0;
  return std::fabs(a.mass - b.mass) <= rel * scale &&
         std::fabs(a.mx - b.mx) <= rel * scale &&
         std::fabs(a.my - b.my) <= rel * scale &&
         std::fabs(a.mz - b.mz) <= rel * scale &&
         std::fabs(a.energy - b.energy) <= rel * scale;
}

// A genuinely non-uniform periodic state; no symmetry that could hide a
// transposed stencil or a swapped owner/neighbour flux.
std::vector<s2::Conservative> nonuniform_states(const s2::IdealGas& gas,
                                                long long ncell) {
  std::vector<s2::Conservative> states;
  states.reserve(static_cast<std::size_t>(ncell));
  for (long long i = 0; i < ncell; ++i) {
    const double x = static_cast<double>(i) / static_cast<double>(ncell);
    states.push_back(make_state(
        gas, 1.225 * (1.0 + 0.08 * std::sin(6.283185307179586 * x)),
        25.0 + 5.0 * std::cos(6.283185307179586 * x),
        3.0 * std::sin(6.283185307179586 * x),
        -2.0 * std::cos(6.283185307179586 * x),
        101325.0 * (1.0 + 0.04 * std::sin(6.283185307179586 * x))));
  }
  return states;
}

// FirstOrder must reproduce the plain point-state flux exactly, i.e. the
// publicly validated numerical_flux applied with the documented accounting.
void test_first_order_matches_public_flux() {
  const s2::IdealGas gas = air();
  MeshBundle b = make_cartesian_bundle(all_periodic(4, 2, 1));
  const long long nc = b.view.n_cells;
  const std::vector<s2::Conservative> states = nonuniform_states(gas, nc);

  auto add = [](std::vector<s2::Flux>& r, long long cell, const s2::Flux& f,
                double sign) {
    r[static_cast<std::size_t>(cell)].mass += sign * f.mass;
    r[static_cast<std::size_t>(cell)].mx += sign * f.mx;
    r[static_cast<std::size_t>(cell)].my += sign * f.my;
    r[static_cast<std::size_t>(cell)].mz += sign * f.mz;
    r[static_cast<std::size_t>(cell)].energy += sign * f.energy;
  };

  for (FluxScheme scheme : {FluxScheme::Rusanov, FluxScheme::Roe}) {
    FluxParams params;
    params.recon = Reconstruction::FirstOrder;
    s2::Diagnostics diag;
    const std::vector<s2::Flux> got =
        assemble_residual(b.view, states, gas, scheme, params, b.bc, diag);

    std::vector<s2::Flux> hand(static_cast<std::size_t>(nc));
    for (const s2::FaceGeometry& face : b.view.faces) {
      if (face.neighbour < 0) continue;
      const s2::Flux f =
          numerical_flux(scheme, states[static_cast<std::size_t>(face.owner)],
                         states[static_cast<std::size_t>(face.neighbour)], face,
                         gas, params, diag);
      add(hand, face.owner, f, +1.0);
      add(hand, face.neighbour, f, -1.0);
    }
    for (const PeriodicExchange& ex : b.bc.periodic) {
      const s2::Flux f = numerical_flux(
          scheme, states[static_cast<std::size_t>(ex.cell_a)],
          states[static_cast<std::size_t>(ex.cell_b)],
          b.view.faces[static_cast<std::size_t>(ex.face_a)], gas, params, diag);
      add(hand, ex.cell_a, f, +1.0);
      add(hand, ex.cell_b, f, -1.0);
    }
    for (long long c = 0; c < nc; ++c)
      CHECK(flux_near(got[static_cast<std::size_t>(c)],
                      hand[static_cast<std::size_t>(c)], 1e-14));
  }
}

// A hand-written Rusanov formula (documented Eq. 25-27) must reproduce the
// assembled residual. This bypasses every internal kernel; only the public
// s2::physical_flux is reused, with the same expression order the kernel uses.
void test_hand_rusanov_flux_balance() {
  const s2::IdealGas gas = air();
  MeshBundle b = make_cartesian_bundle(all_periodic(4, 1, 1));
  const long long nc = b.view.n_cells;
  const std::vector<s2::Conservative> states = nonuniform_states(gas, nc);

  const auto hand_rusanov = [&](const s2::Conservative& L,
                                const s2::Conservative& R,
                                const s2::FaceGeometry& face) {
    s2::Diagnostics diag;
    s2::Primitive wL;
    s2::Primitive wR;
    s2::conservative_to_primitive(L, gas, wL, diag);
    s2::conservative_to_primitive(R, gas, wR, diag);
    const double n0 = face.s[0] / face.area;
    const double n1 = face.s[1] / face.area;
    const double n2 = face.s[2] / face.area;
    const double unL = wL.u * n0 + wL.v * n1 + wL.w * n2;
    const double unR = wR.u * n0 + wR.v * n1 + wR.w * n2;
    const double wave =
        std::fmax(std::fabs(unL) + wL.a, std::fabs(unR) + wR.a);
    const s2::Flux fL = s2::physical_flux(L, face.s, gas, diag);
    const s2::Flux fR = s2::physical_flux(R, face.s, gas, diag);
    const double scale = 0.5 * face.area * wave;
    s2::Flux f;
    f.mass = 0.5 * (fL.mass + fR.mass) - scale * (R.rho - L.rho);
    f.mx = 0.5 * (fL.mx + fR.mx) - scale * (R.rho_u - L.rho_u);
    f.my = 0.5 * (fL.my + fR.my) - scale * (R.rho_v - L.rho_v);
    f.mz = 0.5 * (fL.mz + fR.mz) - scale * (R.rho_w - L.rho_w);
    f.energy = 0.5 * (fL.energy + fR.energy) - scale * (R.rho_E - L.rho_E);
    return f;
  };

  FluxParams params;
  params.recon = Reconstruction::FirstOrder;
  s2::Diagnostics diag;
  const std::vector<s2::Flux> got = assemble_residual(
      b.view, states, gas, FluxScheme::Rusanov, params, b.bc, diag);

  std::vector<s2::Flux> hand(static_cast<std::size_t>(nc));
  auto add = [](std::vector<s2::Flux>& r, long long cell, const s2::Flux& f,
                double sign) {
    r[static_cast<std::size_t>(cell)].mass += sign * f.mass;
    r[static_cast<std::size_t>(cell)].mx += sign * f.mx;
    r[static_cast<std::size_t>(cell)].my += sign * f.my;
    r[static_cast<std::size_t>(cell)].mz += sign * f.mz;
    r[static_cast<std::size_t>(cell)].energy += sign * f.energy;
  };
  for (const s2::FaceGeometry& face : b.view.faces) {
    if (face.neighbour < 0) continue;
    const s2::Flux f = hand_rusanov(states[static_cast<std::size_t>(face.owner)],
                                    states[static_cast<std::size_t>(face.neighbour)],
                                    face);
    add(hand, face.owner, f, +1.0);
    add(hand, face.neighbour, f, -1.0);
  }
  for (const PeriodicExchange& ex : b.bc.periodic) {
    if (ex.cell_a == ex.cell_b) continue;  // self-pair contributes exactly zero
    const s2::Flux f = hand_rusanov(
        states[static_cast<std::size_t>(ex.cell_a)],
        states[static_cast<std::size_t>(ex.cell_b)],
        b.view.faces[static_cast<std::size_t>(ex.face_a)]);
    add(hand, ex.cell_a, f, +1.0);
    add(hand, ex.cell_b, f, -1.0);
  }
  double worst = 0.0;
  for (long long c = 0; c < nc; ++c) {
    CHECK(flux_near(got[static_cast<std::size_t>(c)],
                    hand[static_cast<std::size_t>(c)], 1e-14));
    worst = std::fmax(worst, max_abs(hand[static_cast<std::size_t>(c)]));
  }
  CHECK(worst > 0.0);  // the test state really is non-uniform
  // Global conservation: every flux enters one cell with +F and one with -F.
  s2::Flux total;
  for (const s2::Flux& f : got) {
    total.mass += f.mass;
    total.mx += f.mx;
    total.my += f.my;
    total.mz += f.mz;
    total.energy += f.energy;
  }
  const double bound = 1e-12 * worst * static_cast<double>(nc);
  CHECK(std::fabs(total.mass) <= bound);
  CHECK(std::fabs(total.mx) <= bound);
  CHECK(std::fabs(total.my) <= bound);
  CHECK(std::fabs(total.mz) <= bound);
  CHECK(std::fabs(total.energy) <= bound);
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
  test_first_order_matches_public_flux();
  test_hand_rusanov_flux_balance();
  test_error_paths();
  if (argc > 1) test_unit_cube(argv[1]);
  else {
    std::printf("note: no unit-cube fixture argument; box test skipped\n");
    ++s2test::failures;
  }
  s2test::summary("s3_residual_tests");
  return s2test::failures == 0 ? 0 : 1;
}
