// S2 residual/conservation tests on synthetic interior-face meshes.
#include <cmath>
#include <cstdio>

#include "s2_flux.hpp"
#include "s2_state.hpp"
#include "s2_test_util.hpp"

using namespace s2;

namespace {

IdealGas air() { return IdealGas{1.4, 287.05}; }

Conservative make(double rho, double u, double v, double w, double p,
                  const IdealGas& gas) {
  Primitive s;
  s.rho = rho;
  s.u = u;
  s.v = v;
  s.w = w;
  s.p = p;
  Conservative c;
  Diagnostics d;
  primitive_to_conservative(s, gas, c, d);
  CHECK(d.ok());
  return c;
}

FaceGeometry face(long long o, long long n, double sx, double sy, double sz) {
  FaceGeometry f;
  f.owner = o;
  f.neighbour = n;
  f.s[0] = sx;
  f.s[1] = sy;
  f.s[2] = sz;
  f.area = std::hypot(std::hypot(sx, sy), sz);
  return f;
}

MeshView ring(int cells) {
  MeshView v;
  v.n_cells = cells;
  if (cells == 3) {
    v.faces = {face(0, 1, 1.0, 0.0, 0.0), face(1, 2, 0.0, 1.0, 0.0),
               face(0, 2, 0.0, 0.0, 1.0)};
    v.interior_faces = 3;
  } else if (cells == 2) {
    v.faces = {face(0, 1, 1.0, 0.0, 0.0)};
    v.interior_faces = 1;
  }
  return v;
}

void test_pair_exact() {
  const IdealGas gas = air();
  const MeshView view = ring(2);
  const std::vector<Conservative> states = {
      make(1.2, 25.0, -5.0, 3.0, 101325.0, gas),
      make(0.9, -10.0, 7.0, -2.0, 85000.0, gas)};
  Diagnostics diag;
  const std::vector<Flux> r = assemble_residual(view, states, gas, diag);
  const Flux total = sum_flux(r);
  CHECK_EQ(total.mass, 0.0);
  CHECK_EQ(total.mx, 0.0);
  CHECK_EQ(total.my, 0.0);
  CHECK_EQ(total.mz, 0.0);
  CHECK_EQ(total.energy, 0.0);
}

void test_boundary_skipped() {
  const IdealGas gas = air();
  MeshView view;
  view.n_cells = 2;
  view.faces = {face(0, -1, 1.0, 0.0, 0.0), face(1, -1, -1.0, 2.0, 0.0)};
  view.boundary_faces = 2;
  const std::vector<Conservative> states = {
      make(1.2, 25.0, -5.0, 3.0, 101325.0, gas),
      make(0.9, -10.0, 7.0, -2.0, 85000.0, gas)};
  Diagnostics diag;
  const std::vector<Flux> r = assemble_residual(view, states, gas, diag);
  CHECK_EQ(r.size(), (std::size_t)2);
  for (const Flux& f : r) {
    CHECK_EQ(f.mass, 0.0);
    CHECK_EQ(f.mx, 0.0);
    CHECK_EQ(f.my, 0.0);
    CHECK_EQ(f.mz, 0.0);
    CHECK_EQ(f.energy, 0.0);
  }
}

void test_ring_conservation() {
  const IdealGas gas = air();
  const MeshView view = ring(3);
  const std::vector<Conservative> states = {
      make(1.2, 25.0, -5.0, 3.0, 101325.0, gas),
      make(0.9, -10.0, 7.0, -2.0, 85000.0, gas),
      make(1.0, 3.0, 11.0, -7.0, 95000.0, gas)};
  Diagnostics diag;
  const std::vector<Flux> r = assemble_residual(view, states, gas, diag);
  const Flux total = sum_flux(r);

  Diagnostics d2;
  double abs_flux = 0.0;
  for (const FaceGeometry& f : view.faces) {
    const Flux fl = central_flux(states[static_cast<std::size_t>(f.owner)],
                                 states[static_cast<std::size_t>(f.neighbour)],
                                 f, gas, d2);
    abs_flux += flux_l1(fl);
  }
  CHECK(abs_flux > 0.0);
  const double residual_l1 = flux_l1(total);
  CHECK(residual_l1 <= 1e-12 * abs_flux);
}

void test_invalid_counts() {
  const IdealGas gas = air();
  const MeshView view = ring(3);
  Conservative bad_density = make(1.2, 25.0, -5.0, 3.0, 101325.0, gas);
  bad_density.rho = -1.0;
  Conservative bad_pressure;
  bad_pressure.rho = 1.0;
  bad_pressure.rho_E = 0.0;  // p = 0
  const std::vector<Conservative> states = {
      bad_density,
      bad_pressure,
      make(1.0, 3.0, 11.0, -7.0, 95000.0, gas)};
  Diagnostics diag;
  bool caught = false;
  try {
    (void)assemble_residual(view, states, gas, diag);
  } catch (const S2Error& e) {
    caught = true;
    CHECK(e.code == ErrCode::NonPositiveDensity);
    CHECK(diag.first_cell == 0);
  }
  CHECK(caught);
  CHECK_EQ(diag.nonpositive_density, (long long)1);
  CHECK_EQ(diag.nonpositive_pressure, (long long)1);
  CHECK_EQ(states[0].rho, -1.0);  // unchanged, no clipping
}

void test_count_and_gas_errors() {
  const IdealGas gas = air();
  const MeshView view = ring(3);
  const std::vector<Conservative> two = {
      make(1.2, 0.0, 0.0, 0.0, 101325.0, gas),
      make(0.9, 0.0, 0.0, 0.0, 85000.0, gas)};
  Diagnostics diag;
  bool caught = false;
  try {
    (void)assemble_residual(view, two, gas, diag);
  } catch (const S2Error& e) {
    caught = true;
    CHECK(e.code == ErrCode::CountMismatch);
  }
  CHECK(caught);

  IdealGas bad_gas = gas;
  bad_gas.gamma = 1.0;
  const std::vector<Conservative> three(3);
  diag.reset();
  caught = false;
  try {
    (void)assemble_residual(view, three, bad_gas, diag);
  } catch (const S2Error& e) {
    caught = true;
    CHECK(e.code == ErrCode::InvalidGas);
  }
  CHECK(caught);
}

void test_bad_owner_order() {
  const IdealGas gas = air();
  MeshView view;
  view.n_cells = 2;
  view.faces = {face(1, 0, 1.0, 0.0, 0.0)};
  view.interior_faces = 1;
  const std::vector<Conservative> states = {make(1.2, 0.0, 0.0, 0.0, 101325.0, gas),
                                            make(1.1, 0.0, 0.0, 0.0, 90000.0, gas)};
  Diagnostics diag;
  bool caught = false;
  try {
    (void)assemble_residual(view, states, gas, diag);
  } catch (const S2Error& e) {
    caught = true;
    CHECK(e.code == ErrCode::FaceGeometry);
  }
  CHECK(caught);
}

}  // namespace

int main() {
  test_pair_exact();
  test_boundary_skipped();
  test_ring_conservation();
  test_invalid_counts();
  test_count_and_gas_errors();
  test_bad_owner_order();
  s2test::summary("s2_residual_tests");
  return s2test::failures == 0 ? 0 : 1;
}
