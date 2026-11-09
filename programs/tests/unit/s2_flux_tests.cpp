// S2 flux unit/property tests. Exact identities are checked exactly; proposed
// relative tolerances are not approved criteria.
#include <cmath>
#include <cstdio>
#include <limits>

#include "s2_flux.hpp"
#include "s2_state.hpp"
#include "s2_test_util.hpp"

using namespace s2;

namespace {

IdealGas air() { return IdealGas{1.4, 287.05}; }

Conservative make(const Primitive& w, const IdealGas& gas) {
  Conservative u;
  Diagnostics d;
  primitive_to_conservative(w, gas, u, d);
  CHECK(d.ok());
  return u;
}

Primitive state(double rho, double u, double v, double w, double p) {
  Primitive s;
  s.rho = rho;
  s.u = u;
  s.v = v;
  s.w = w;
  s.p = p;
  return s;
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

bool same(const Flux& a, const Flux& b) {
  return a.mass == b.mass && a.mx == b.mx && a.my == b.my && a.mz == b.mz &&
         a.energy == b.energy;
}

void test_quiescent() {
  const IdealGas gas = air();
  const Conservative u = make(state(1.225, 0.0, 0.0, 0.0, 101325.0), gas);
  Primitive w;
  Diagnostics diag;
  conservative_to_primitive(u, gas, w, diag);
  const double s[3] = {0.2, -0.3, 0.5};
  const Flux f = physical_flux(u, s, gas, diag);
  CHECK_EQ(f.mass, 0.0);
  CHECK_EQ(f.energy, 0.0);
  CHECK_EQ(f.mx, w.p * s[0]);
  CHECK_EQ(f.my, w.p * s[1]);
  CHECK_EQ(f.mz, w.p * s[2]);
}

void test_uniform_central() {
  const IdealGas gas = air();
  const Conservative u = make(state(1.2, 25.0, -5.0, 3.0, 101325.0), gas);
  const FaceGeometry f = face(0, 1, 0.2, -0.3, 0.5);
  Diagnostics diag;
  const Flux physical = physical_flux(u, f.s, gas, diag);
  const Flux central = central_flux(u, u, f, gas, diag);
  CHECK(same(physical, central));
}

void test_swap_symmetry_and_reversal() {
  const IdealGas gas = air();
  const Conservative a = make(state(1.2, 25.0, -5.0, 3.0, 101325.0), gas);
  const Conservative b = make(state(0.9, -10.0, 7.0, -2.0, 85000.0), gas);
  const FaceGeometry f = face(0, 1, 0.2, -0.3, 0.5);
  Diagnostics diag;
  const Flux ab = central_flux(a, b, f, gas, diag);
  const Flux ba = central_flux(b, a, f, gas, diag);
  CHECK(same(ab, ba));

  const double ns[3] = {-f.s[0], -f.s[1], -f.s[2]};
  const Flux fwd = physical_flux(a, f.s, gas, diag);
  const Flux rev = physical_flux(a, ns, gas, diag);
  CHECK_EQ(rev.mass, -fwd.mass);
  CHECK_EQ(rev.mx, -fwd.mx);
  CHECK_EQ(rev.my, -fwd.my);
  CHECK_EQ(rev.mz, -fwd.mz);
  CHECK_EQ(rev.energy, -fwd.energy);
}

void test_area_scaling() {
  const IdealGas gas = air();
  const Conservative a = make(state(1.2, 25.0, -5.0, 3.0, 101325.0), gas);
  const Conservative b = make(state(0.9, -10.0, 7.0, -2.0, 85000.0), gas);
  const FaceGeometry f = face(0, 1, 0.2, -0.3, 0.5);
  const FaceGeometry f2 = face(0, 1, 0.4, -0.6, 1.0);
  Diagnostics diag;
  const Flux f1 = central_flux(a, b, f, gas, diag);
  const Flux f4 = central_flux(a, b, f2, gas, diag);
  CHECK_EQ(f4.mass, 2.0 * f1.mass);
  CHECK_EQ(f4.mx, 2.0 * f1.mx);
  CHECK_EQ(f4.my, 2.0 * f1.my);
  CHECK_EQ(f4.mz, 2.0 * f1.mz);
  CHECK_EQ(f4.energy, 2.0 * f1.energy);
}

void test_residual_sign() {
  const IdealGas gas = air();
  const Conservative u = make(state(1.2, 25.0, -5.0, 3.0, 101325.0), gas);
  const FaceGeometry f = face(0, 1, 0.2, -0.3, 0.5);
  Diagnostics diag;
  const Flux flux = central_flux(u, u, f, gas, diag);
  std::vector<Flux> residual(2);
  add_face_residual(f, flux, residual);
  const Flux total = sum_flux(residual);
  CHECK_EQ(total.mass, 0.0);
  CHECK_EQ(total.mx, 0.0);
  CHECK_EQ(total.my, 0.0);
  CHECK_EQ(total.mz, 0.0);
  CHECK_EQ(total.energy, 0.0);
  CHECK_EQ(residual[0].mass, flux.mass);
  CHECK_EQ(residual[1].mass, -flux.mass);
}

void test_bad_geometry() {
  const IdealGas gas = air();
  const Conservative u = make(state(1.2, 25.0, -5.0, 3.0, 101325.0), gas);
  Diagnostics diag;
  try {
    FaceGeometry f = face(0, -1, 0.2, -0.3, 0.5);
    (void)central_flux(u, u, f, gas, diag);
    CHECK(false);
  } catch (const S2Error& e) {
    CHECK(e.code == ErrCode::FaceGeometry);
    CHECK_EQ(diag.bad_face_geometry, (long long)1);
  }
  diag.reset();
  try {
    FaceGeometry f = face(0, 1, 0.2, -0.3, 0.5);
    f.area = 0.0;
    (void)central_flux(u, u, f, gas, diag);
    CHECK(false);
  } catch (const S2Error& e) {
    CHECK(e.code == ErrCode::FaceGeometry);
    CHECK_EQ(diag.bad_face_geometry, (long long)1);
  }
  diag.reset();
  try {
    const double s[3] = {std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0};
    (void)physical_flux(u, s, gas, diag);
    CHECK(false);
  } catch (const S2Error& e) {
    CHECK(e.code == ErrCode::FaceGeometry);
    CHECK_EQ(diag.bad_face_geometry, (long long)1);
  }
}

}  // namespace

int main() {
  test_quiescent();
  test_uniform_central();
  test_swap_symmetry_and_reversal();
  test_area_scaling();
  test_residual_sign();
  test_bad_geometry();
  s2test::summary("s2_flux_tests");
  return s2test::failures == 0 ? 0 : 1;
}
