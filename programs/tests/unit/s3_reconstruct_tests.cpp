// S3 face reconstruction / contact-sensor unit tests.
//
// reconstruct_face is internal (detail) but numerically part of the S3 result:
// every smooth-face flux uses it. These tests pin the move to s3_reconstruct.hpp
// to the old behaviour: uniform fields are bitwise unchanged, linear fields hit
// the analytic face value, the 4-point stencil is exact through degree 3, the
// contact sensor falls back to point states, and finish_primitive agrees with
// the validated conversion.
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

#include "s2_state.hpp"
#include "s2_test_util.hpp"
#include "s3_euler.hpp"
#include "s3_reconstruct.hpp"

using namespace s3;

namespace {

s2::IdealGas air() { return s2::IdealGas{1.4, 287.05}; }

s2::Primitive prim(double rho, double u, double v, double w, double p,
                   const s2::IdealGas& gas) {
  s2::Primitive q;
  q.rho = rho;
  q.u = u;
  q.v = v;
  q.w = w;
  q.p = p;
  detail::finish_primitive(q, gas);
  return q;
}

bool same_prim(const s2::Primitive& a, const s2::Primitive& b) {
  return a.rho == b.rho && a.u == b.u && a.v == b.v && a.w == b.w &&
         a.p == b.p && a.T == b.T && a.a == b.a;
}

void reconstruct(const s2::Primitive& q0, const s2::Primitive& qm1,
                 const s2::Primitive& qm2, const s2::Primitive& qp0,
                 const s2::Primitive& qp1, const s2::Primitive& qp2,
                 s2::Primitive& wL, s2::Primitive& wR,
                 const s2::IdealGas& gas) {
  detail::reconstruct_face(q0, qm1, qm2, qp0, qp1, qp2, wL, wR, gas);
}

// A uniform field must acquire no face-value roundoff at all.
void test_uniform_bitwise() {
  const s2::IdealGas gas = air();
  const s2::Primitive q = prim(1.225, 30.0, 0.0, 0.0, 101325.0, gas);
  s2::Primitive wL, wR;
  reconstruct(q, q, q, q, q, q, wL, wR, gas);
  CHECK(same_prim(wL, q));
  CHECK(same_prim(wR, q));
}

// Centers are at -5/2,-3/2,-1/2,+1/2,+3/2,+5/2 with the face at x=0. For a
// linear field the increment form must give exactly f(0) on both sides.
void test_linear_analytic_face() {
  const s2::IdealGas gas = air();
  const auto val = [](double c, double m, double x) { return c + m * x; };
  const double xs[6] = {-2.5, -1.5, -0.5, 0.5, 1.5, 2.5};
  s2::Primitive q[6];
  for (int i = 0; i < 6; ++i) {
    q[i] = prim(val(1.225, 0.001, xs[i]), val(30.0, 0.01, xs[i]),
                val(-5.0, 0.002, xs[i]), val(3.0, 0.003, xs[i]),
                val(101325.0, 50.0, xs[i]), gas);
  }
  s2::Primitive wL, wR;
  // q0/qm1/qm2 are the cells behind the x=0 face, qp0.. are those ahead.
  reconstruct(q[2], q[1], q[0], q[3], q[4], q[5], wL, wR, gas);
  CHECK_NEAR(wL.rho, 1.225, 1e-15);
  CHECK_NEAR(wR.rho, 1.225, 1e-15);
  CHECK_NEAR(wL.u, 30.0, 1e-15);
  CHECK_NEAR(wR.u, 30.0, 1e-15);
  CHECK_NEAR(wL.v, -5.0, 1e-15);
  CHECK_NEAR(wR.v, -5.0, 1e-15);
  CHECK_NEAR(wL.w, 3.0, 1e-15);
  CHECK_NEAR(wR.w, 3.0, 1e-15);
  CHECK_NEAR(wL.p, 101325.0, 1e-15);
  CHECK_NEAR(wR.p, 101325.0, 1e-15);
}

// The one-sided 4-point stencil is exact for polynomials up to degree 3.
void test_quadratic_and_cubic_exact() {
  const s2::IdealGas gas = air();
  const double xs[6] = {-2.5, -1.5, -0.5, 0.5, 1.5, 2.5};
  for (int degree = 2; degree <= 3; ++degree) {
    const double c2 = degree >= 2 ? 1.0e-4 : 0.0;
    const double c3 = degree >= 3 ? 1.0e-5 : 0.0;
    const auto f = [&](double c0, double c1, double x) {
      return c0 + c1 * x + c2 * x * x + c3 * x * x * x;
    };
    s2::Primitive q[6];
    for (int i = 0; i < 6; ++i) {
      q[i] = prim(f(1.225, 0.001, xs[i]), f(30.0, 0.01, xs[i]),
                  f(-5.0, 0.002, xs[i]), f(3.0, 0.003, xs[i]),
                  f(101325.0, 50.0, xs[i]), gas);
    }
    s2::Primitive wL, wR;
    reconstruct(q[2], q[1], q[0], q[3], q[4], q[5], wL, wR, gas);
    CHECK_NEAR(wL.rho, f(1.225, 0.001, 0.0), 1e-14);
    CHECK_NEAR(wR.rho, f(1.225, 0.001, 0.0), 1e-14);
    CHECK_NEAR(wL.u, f(30.0, 0.01, 0.0), 1e-14);
    CHECK_NEAR(wR.u, f(30.0, 0.01, 0.0), 1e-14);
    CHECK_NEAR(wL.v, f(-5.0, 0.002, 0.0), 1e-14);
    CHECK_NEAR(wR.v, f(-5.0, 0.002, 0.0), 1e-14);
    CHECK_NEAR(wL.w, f(3.0, 0.003, 0.0), 1e-14);
    CHECK_NEAR(wR.w, f(3.0, 0.003, 0.0), 1e-14);
    CHECK_NEAR(wL.p, f(101325.0, 50.0, 0.0), 1e-14);
    CHECK_NEAR(wR.p, f(101325.0, 50.0, 0.0), 1e-14);
  }
}

// A density jump of 50% with no pressure jump is a contact: point states.
void test_contact_sensor_point_states() {
  const s2::IdealGas gas = air();
  const s2::Primitive q0 = prim(1.0, 30.0, 0.0, 0.0, 101325.0, gas);
  const s2::Primitive qp0 = prim(2.0, 30.0, 0.0, 0.0, 101325.0, gas);
  const s2::Primitive q = prim(1.0, 30.0, 0.0, 0.0, 101325.0, gas);
  s2::Primitive wL, wR;
  reconstruct(q0, q, q, qp0, q, q, wL, wR, gas);
  CHECK(same_prim(wL, q0));
  CHECK(same_prim(wR, qp0));
}

// A smooth isentropic compression also has drho > 2%, but dp/drho ~ gamma, so
// the sensor must NOT classify it as a contact; the stencil stays active.
void test_isentropic_jump_uses_reconstruction() {
  const s2::IdealGas gas = air();
  const double rho0 = 1.0;
  const double rho1 = 1.0309;  // (rho1-rho0)/rho1 = 0.03
  const double p0 = 101325.0;
  const double p1 = p0 * std::pow(rho1 / rho0, 1.4);
  s2::Primitive q[6];
  q[0] = prim(0.9382, 30.0, 0.0, 0.0, p0 * std::pow(0.9382, 1.4), gas);
  q[1] = prim(0.9691, 30.0, 0.0, 0.0, p0 * std::pow(0.9691, 1.4), gas);
  q[2] = prim(rho0, 30.0, 0.0, 0.0, p0, gas);
  q[3] = prim(rho1, 30.0, 0.0, 0.0, p1, gas);
  q[4] = prim(1.0618, 30.0, 0.0, 0.0, p0 * std::pow(1.0618, 1.4), gas);
  q[5] = prim(1.0927, 30.0, 0.0, 0.0, p0 * std::pow(1.0927, 1.4), gas);
  s2::Primitive wL, wR;
  reconstruct(q[2], q[1], q[0], q[3], q[4], q[5], wL, wR, gas);
  CHECK(wL.rho != q[2].rho);
  CHECK(wR.rho != q[3].rho);
  // Linear density data -> the face value is the midpoint, not a point state.
  CHECK_NEAR(wL.rho, 0.5 * (rho0 + rho1), 1e-14);
  CHECK_NEAR(wR.rho, 0.5 * (rho0 + rho1), 1e-14);
}

// A face state with non-positive pressure or a non-finite value must abort,
// never be clipped/floored. This is the run-level guard against a silently
// admissible-looking state produced by the 4th-order stencil.
void test_reconstruction_rejects_bad_face_state() {
  const s2::IdealGas gas = air();
  const s2::Primitive q = prim(1.0, 30.0, 0.0, 0.0, 101325.0, gas);
  s2::Primitive wL, wR;

  // Negative pressure at the reconstructed left face.
  s2::Primitive qp0 = prim(1.0, 30.0, 0.0, 0.0, 101325.0, gas);
  qp0.p = -1.0e6;  // (5/16)(qp0.p - p0) drives the left face value below zero
  bool threw = false;
  try {
    reconstruct(q, q, q, qp0, q, q, wL, wR, gas);
  } catch (const S3Error&) {
    threw = true;
  }
  CHECK(threw);

  // Non-finite density in the stencil.
  s2::Primitive qm2 = q;
  qm2.rho = std::numeric_limits<double>::quiet_NaN();
  threw = false;
  try {
    reconstruct(q, q, qm2, q, q, q, wL, wR, gas);
  } catch (const S3Error&) {
    threw = true;
  }
  CHECK(threw);

  // A zero pressure reconstructed face must also be rejected (p > 0 required).
  const s2::Primitive qz = prim(1.0, 30.0, 0.0, 0.0, 0.0, gas);
  threw = false;
  try {
    reconstruct(qz, qz, qz, qz, qz, qz, wL, wR, gas);
  } catch (const S3Error&) {
    threw = true;
  }
  CHECK(threw);
}

// finish_primitive must agree with the validated conversion path.
void test_finish_primitive_matches_validated() {
  const s2::IdealGas gas = air();
  s2::Primitive w;
  w.rho = 1.2;
  w.u = 25.0;
  w.v = -5.0;
  w.w = 3.0;
  w.p = 90000.0;
  w.T = -1.0;
  w.a = -1.0;
  detail::finish_primitive(w, gas);
  s2::Diagnostics diag;
  s2::Conservative u;
  s2::primitive_to_conservative(w, gas, u, diag);
  s2::Primitive w2;
  s2::conservative_to_primitive(u, gas, w2, diag);
  CHECK_EQ(w.T, w2.T);
  CHECK_EQ(w.a, w2.a);
}

}  // namespace

int main() {
  test_uniform_bitwise();
  test_linear_analytic_face();
  test_quadratic_and_cubic_exact();
  test_contact_sensor_point_states();
  test_isentropic_jump_uses_reconstruction();
  test_reconstruction_rejects_bad_face_state();
  test_finish_primitive_matches_validated();
  s2test::summary("s3_reconstruct_tests");
  return s2test::failures == 0 ? 0 : 1;
}
