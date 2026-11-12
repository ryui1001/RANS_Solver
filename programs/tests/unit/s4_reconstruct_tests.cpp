// S4 least-squares gradient / MUSCL2 / Venkatakrishnan limiter unit tests.
//
// These tests pin the algebraic identities used by the S4 verification harness:
// uniform fields reconstruct exactly, least-squares gradients are exact for a
// linear field, the limiter is bounded and returns zero for non-positive input,
// the contact sensor still falls back to point states, and an inadmissible face
// state is rejected instead of clipped.
#include <array>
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

bool same_flux(const s2::Flux& a, const s2::Flux& b) {
  return a.mass == b.mass && a.mx == b.mx && a.my == b.my && a.mz == b.mz &&
         a.energy == b.energy;
}

std::array<double, 3> vec(double x, double y, double z) { return {x, y, z}; }

s2::Conservative cons(double rho, double u, double v, double w, double p,
                      const s2::IdealGas& gas) {
  s2::Primitive q = prim(rho, u, v, w, p, gas);
  s2::Conservative out;
  s2::Diagnostics diag;
  s2::primitive_to_conservative(q, gas, out, diag);
  return out;
}

CartesianSpec all_periodic(int nx, int ny, int nz) {
  CartesianSpec spec;
  spec.nx = nx;
  spec.ny = ny;
  spec.nz = nz;
  spec.periodic_x = true;
  spec.periodic_y = true;
  spec.periodic_z = true;
  return spec;
}

detail::PrimitiveGradient constant_gradient(double x, double y, double z) {
  const std::array<double, 3> g = vec(x, y, z);
  detail::PrimitiveGradient out;
  out.rho = out.u = out.v = out.w = out.p = g;
  return out;
}

// A uniform field must acquire no face-value roundoff at all.
void test_uniform_bitwise() {
  const s2::IdealGas gas = air();
  const s2::Primitive q = prim(1.225, 30.0, -5.0, 3.0, 101325.0, gas);
  const detail::PrimitiveGradient zero;
  const std::array<double, 3> dL = vec(0.125, 0.0, 0.0);
  const std::array<double, 3> dR = vec(-0.125, 0.0, 0.0);
  const double n[3] = {1.0, 0.0, 0.0};
  s2::Primitive wL, wR;
  detail::reconstruct_face_muscl2(q, q, zero, zero, nullptr, nullptr, dL, dR,
                                  n, wL, wR, gas);
  CHECK(same_prim(wL, q));
  CHECK(same_prim(wR, q));
}

// The least-squares gradient must reproduce a linear field exactly. Uses
// binary-friendly offsets so the assertion can be exact rather than a fitted
// tolerance.
void test_linear_gradient_exact() {
  const double h = 0.25;
  const std::vector<std::array<double, 3>> offsets = {vec(-h, 0, 0),
                                                       vec(h, 0, 0)};
  const std::vector<double> dq = {-h, h};  // q(x)=x, q(0)=0
  int rank = 0;
  const std::array<double, 3> g =
      detail::least_squares_gradient(offsets, dq, &rank);
  CHECK_EQ(rank, 1);
  CHECK_EQ(g[0], 1.0);
  CHECK_EQ(g[1], 0.0);
  CHECK_EQ(g[2], 0.0);
}

// The face value of a linear field is the analytic face value on both sides.
void test_linear_face_exact() {
  const s2::IdealGas gas = air();
  const s2::Primitive qL0 = prim(1.125, 0.0, 0.0, 0.0, 1.125, gas);
  const s2::Primitive qR0 = prim(1.375, 0.0, 0.0, 0.0, 1.375, gas);
  const s2::Primitive qLup = prim(0.875, 0.0, 0.0, 0.0, 0.875, gas);
  const s2::Primitive qRup = prim(1.625, 0.0, 0.0, 0.0, 1.625, gas);
  detail::PrimitiveGradient gL;
  detail::PrimitiveGradient gR;
  gL.rho = gR.rho = vec(1.0, 0.0, 0.0);
  gL.p = gR.p = vec(1.0, 0.0, 0.0);
  const std::array<double, 3> dL = vec(0.125, 0.0, 0.0);
  const std::array<double, 3> dR = vec(-0.125, 0.0, 0.0);
  const double n[3] = {1.0, 0.0, 0.0};
  s2::Primitive wL, wR;
  detail::reconstruct_face_muscl2(qL0, qR0, gL, gR, &qLup, &qRup, dL, dR, n,
                                  wL, wR, gas);
  CHECK_EQ(wL.rho, 1.25);
  CHECK_EQ(wR.rho, 1.25);
  CHECK_EQ(wL.p, 1.25);
  CHECK_EQ(wR.p, 1.25);
}

// Venkatakrishnan limiter: finite, non-negative, and phi(2)=1 (linear fields).
// The smooth function approaches 1 from above for r>2; the face increment
// (phi(r)/r)*(q_neighbour-q_cell) remains a convex combination because
// phi(r)/r = (r+2)/(r^2+r+2) <= 1. The proposal bounds phi by [0, inf).
void test_limiter_range() {
  for (double r : {1.0e-8, 0.25, 1.0, 2.0, 10.0, 1.0e6}) {
    const double phi = detail::venkatakrishnan_limiter(r);
    CHECK(std::isfinite(phi));
    CHECK(phi >= 0.0);
  }
  CHECK_EQ(detail::venkatakrishnan_limiter(2.0), 1.0);
  CHECK_EQ(detail::venkatakrishnan_limiter(0.0), 0.0);
}

// Non-positive ratios must map to zero (no sign-preserving extrapolation).
void test_limiter_negative() {
  CHECK_EQ(detail::venkatakrishnan_limiter(-1.0), 0.0);
  CHECK_EQ(detail::venkatakrishnan_limiter(-1.0e-12), 0.0);
  CHECK_EQ(detail::venkatakrishnan_limiter(
               -std::numeric_limits<double>::infinity()),
           0.0);
}

// The S3 contact sensor is retained by MUSCL2: point states are returned even
// when non-zero gradients are supplied.
void test_contact_sensor() {
  const s2::IdealGas gas = air();
  const s2::Primitive q0 = prim(1.0, 30.0, 0.0, 0.0, 101325.0, gas);
  const s2::Primitive qp0 = prim(2.0, 30.0, 0.0, 0.0, 101325.0, gas);
  const detail::PrimitiveGradient grad = constant_gradient(100.0, -20.0, 5.0);
  const std::array<double, 3> dL = vec(0.125, 0.0, 0.0);
  const std::array<double, 3> dR = vec(-0.125, 0.0, 0.0);
  const double n[3] = {1.0, 0.0, 0.0};
  s2::Primitive wL, wR;
  detail::reconstruct_face_muscl2(q0, qp0, grad, grad, nullptr, nullptr, dL,
                                  dR, n, wL, wR, gas);
  CHECK(same_prim(wL, q0));
  CHECK(same_prim(wR, qp0));
}

// An inadmissible face state is rejected; no clipping or flooring is allowed.
void test_inadmissible() {
  s2::Primitive bad;
  bad.rho = 1.0;
  bad.u = bad.v = bad.w = 0.0;
  bad.p = -1.0;
  bad.T = -1.0;
  bad.a = -1.0;
  bool threw = false;
  try {
    detail::validate_face_state(bad, "owner");
  } catch (const S3Error&) {
    threw = true;
  }
  CHECK(threw);

  s2::Primitive nan = bad;
  nan.p = 1.0;
  nan.a = std::numeric_limits<double>::quiet_NaN();
  threw = false;
  try {
    detail::validate_face_state(nan, "neighbour");
  } catch (const S3Error&) {
    threw = true;
  }
  CHECK(threw);
}

// A cell with no usable gradient stencil is ineligible for MUSCL2 and the
// assembler falls back to first-order point states. A one-cell wall-bounded
// box has no neighbours, so both reconstructions must produce identical fluxes.
void test_firstorder_fallback() {
  const s2::IdealGas gas = air();
  CartesianSpec spec;
  spec.nx = spec.ny = spec.nz = 1;
  spec.periodic_x = spec.periodic_y = spec.periodic_z = false;
  MeshBundle b = make_cartesian_bundle(spec);

  s2::Primitive q;
  q.rho = 1.225;
  q.u = 30.0;
  q.v = -5.0;
  q.w = 3.0;
  q.p = 101325.0;
  s2::Conservative U;
  s2::Diagnostics diag;
  s2::primitive_to_conservative(q, gas, U, diag);

  FluxParams muscl;
  muscl.recon = Reconstruction::MUSCL2;
  muscl.limiter = Limiter::VenkatakrishnanEps;
  FluxParams first;
  first.recon = Reconstruction::FirstOrder;
  const std::vector<s2::Flux> a =
      assemble_residual(b.view, b.geom, {U}, gas, FluxScheme::Roe, muscl, b.bc,
                        diag);
  const std::vector<s2::Flux> c =
      assemble_residual(b.view, b.geom, {U}, gas, FluxScheme::Roe, first, b.bc,
                        diag);
  CHECK_EQ(a.size(), c.size());
  CHECK(same_flux(a[0], c[0]));
}

// The assembler must actually compute the per-cell least-squares gradients
// before entering the MUSCL2 reconstruction. A smooth non-uniform periodic
// field has usable stencils on every cell, so the MUSCL2 residual must be
// finite and differ from the first-order residual.
void test_muscl2_assembler_computes_gradients() {
  const s2::IdealGas gas = air();
  MeshBundle b = make_cartesian_bundle(all_periodic(4, 1, 1));
  const long long nc = b.view.n_cells;
  std::vector<s2::Conservative> states;
  states.reserve(static_cast<std::size_t>(nc));
  for (long long i = 0; i < nc; ++i) {
    const double x = static_cast<double>(i) / static_cast<double>(nc);
    const double s = std::sin(6.283185307179586 * x);
    states.push_back(cons(1.0 + 0.01 * s, 20.0 + 2.0 * s, 1.0 - s,
                          0.5 + 0.25 * s, 101325.0 * (1.0 + 0.01 * s), gas));
  }

  FluxParams muscl;
  muscl.recon = Reconstruction::MUSCL2;
  muscl.limiter = Limiter::VenkatakrishnanEps;
  FluxParams first;
  first.recon = Reconstruction::FirstOrder;
  s2::Diagnostics d1;
  s2::Diagnostics d2;
  const std::vector<s2::Flux> rm =
      assemble_residual(b.view, b.geom, states, gas, FluxScheme::Roe, muscl,
                        b.bc, d1);
  const std::vector<s2::Flux> rf =
      assemble_residual(b.view, b.geom, states, gas, FluxScheme::Roe, first,
                        b.bc, d2);
  CHECK_EQ(rm.size(), rf.size());

  bool finite = true;
  bool differs = false;
  for (std::size_t i = 0; i < rm.size(); ++i) {
    const s2::Flux& a = rm[i];
    const s2::Flux& c = rf[i];
    finite = finite && std::isfinite(a.mass) && std::isfinite(a.mx) &&
             std::isfinite(a.my) && std::isfinite(a.mz) &&
             std::isfinite(a.energy);
    const double scale = std::fmax(1.0, std::fabs(c.mass) + std::fabs(c.mx) +
                                           std::fabs(c.my) + std::fabs(c.mz) +
                                           std::fabs(c.energy));
    differs = differs ||
              std::fabs(a.mass - c.mass) > 1e-12 * scale ||
              std::fabs(a.mx - c.mx) > 1e-12 * scale ||
              std::fabs(a.my - c.my) > 1e-12 * scale ||
              std::fabs(a.mz - c.mz) > 1e-12 * scale ||
              std::fabs(a.energy - c.energy) > 1e-12 * scale;
  }
  CHECK(finite);
  CHECK(differs);
}

// Accuracy-preserving VK-eps properties from criteria §15.2.
void test_eps_limiter_phi2() {
  for (double eta2 : {0.0, 1e-12, 1e-3, 1e3, 1e12})
    CHECK_EQ(detail::venkatakrishnan_limiter_eps(2.0, eta2), 1.0);
}

void test_eps_limiter_range() {
  for (double r : {-10.0, -1.0, -1e-12, 0.0, 0.25, 1.0, 2.0, 10.0})
    for (double eta2 : {0.0, 1e-12, 1e-3, 1e3, 1e12}) {
      const double phi = detail::venkatakrishnan_limiter_eps(r, eta2);
      CHECK(std::isfinite(phi));
      CHECK(phi >= 0.0);
      CHECK(phi <= 1.0);
    }
}

void test_eps_limiter_zero_matches_strict() {
  CHECK_EQ(detail::venkatakrishnan_limiter_eps(-1.0, 0.0), 0.0);
  CHECK_EQ(detail::venkatakrishnan_limiter_eps(0.0, 0.0), 0.0);
  for (double r : {1e-8, 0.25, 1.0, 2.0})
    CHECK_EQ(detail::venkatakrishnan_limiter_eps(r, 0.0),
             detail::venkatakrishnan_limiter(r));
  // Strict phi exceeds 1 for r>2; the revised limiter clamps to [0,1].
  CHECK_EQ(detail::venkatakrishnan_limiter_eps(10.0, 0.0), 1.0);
}

void test_eps_limiter_large_eta() {
  CHECK_EQ(detail::venkatakrishnan_limiter_eps(
               0.0, std::numeric_limits<double>::infinity()),
           1.0);
  CHECK(detail::venkatakrishnan_limiter_eps(0.0, 1e12) > 1.0 - 1e-9);
}

void test_eps_limiter_nan_throws() {
  bool threw = false;
  try {
    (void)detail::venkatakrishnan_limiter_eps(
        std::numeric_limits<double>::quiet_NaN(), 1.0);
  } catch (const S3Error& e) {
    threw = (e.code == S3ErrCode::InvalidParameter &&
             std::string(e.what()) == "non-finite limiter ratio");
  }
  CHECK(threw);
  threw = false;
  try {
    (void)detail::venkatakrishnan_limiter_eps(
        1.0, std::numeric_limits<double>::quiet_NaN());
  } catch (const S3Error& e) {
    threw = (e.code == S3ErrCode::InvalidParameter &&
             std::string(e.what()) == "non-finite limiter ratio");
  }
  CHECK(threw);
}

}  // namespace

int main() {
  test_uniform_bitwise();
  test_linear_gradient_exact();
  test_linear_face_exact();
  test_limiter_range();
  test_limiter_negative();
  test_eps_limiter_phi2();
  test_eps_limiter_range();
  test_eps_limiter_zero_matches_strict();
  test_eps_limiter_large_eta();
  test_eps_limiter_nan_throws();
  test_contact_sensor();
  test_inadmissible();
  test_firstorder_fallback();
  test_muscl2_assembler_computes_gradients();
  s2test::summary("s4_reconstruct_tests");
  return s2test::failures == 0 ? 0 : 1;
}
