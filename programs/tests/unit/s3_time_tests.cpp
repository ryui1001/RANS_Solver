// S3 SSP-RK2 time integration tests (order, invariance, abort, last step).
#include <cmath>
#include <cstdio>
#include <vector>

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

CartesianSpec periodic(int nx, int ny, int nz) {
  CartesianSpec s;
  s.nx = nx;
  s.ny = ny;
  s.nz = nz;
  return s;
}

bool identical(const std::vector<s2::Conservative>& a,
               const std::vector<s2::Conservative>& b) {
  if (a.size() != b.size()) return false;
  for (std::size_t i = 0; i < a.size(); ++i)
    if (a[i].rho != b[i].rho || a[i].rho_u != b[i].rho_u ||
        a[i].rho_v != b[i].rho_v || a[i].rho_w != b[i].rho_w ||
        a[i].rho_E != b[i].rho_E)
      return false;
  return true;
}

void test_temporal_order() {
  const double lambda = -1.0;
  const double e1 =
      std::fabs(ssprk2_scalar(1.0, lambda, 1.0, 25) - std::exp(lambda));
  const double e2 =
      std::fabs(ssprk2_scalar(1.0, lambda, 1.0, 50) - std::exp(lambda));
  const double e3 =
      std::fabs(ssprk2_scalar(1.0, lambda, 1.0, 100) - std::exp(lambda));
  const double p1 = std::log(e1 / e2) / std::log(2.0);
  const double p2 = std::log(e2 / e3) / std::log(2.0);
  CHECK(p1 >= 1.8 && p1 <= 2.2);
  CHECK(p2 >= 1.8 && p2 <= 2.2);
}

void test_uniform_invariance() {
  const s2::IdealGas gas = air();
  MeshBundle b = make_cartesian_bundle(periodic(4, 4, 2));
  std::vector<s2::Conservative> states(
      static_cast<std::size_t>(b.view.n_cells), uniform(gas));
  const std::vector<s2::Conservative> before = states;
  s2::Diagnostics diag;
  const double dt0 = stable_dt(b.view, states, gas, b.geom, b.bc,
                               FluxScheme::Rusanov, 0.5, diag);
  StepControl c;
  c.cfl = 0.5;
  c.t_final = 0.02;
  c.fixed_dt = dt0;
  FluxParams params;
  for (FluxScheme s : {FluxScheme::Rusanov, FluxScheme::Roe}) {
    std::vector<s2::Conservative> st = before;
    StepReport rep = advance_ssprk2(st, b.view, gas, b.geom, b.bc, s, params,
                                    c, diag);
    CHECK(!rep.aborted);
    CHECK(rep.steps >= 2);
    CHECK_NEAR(rep.final_time, c.t_final, 1e-15);
    CHECK(identical(st, before));  // residual is exactly zero -> U unchanged
  }
}

void test_last_step_adjustment() {
  const s2::IdealGas gas = air();
  MeshBundle b = make_cartesian_bundle(periodic(4, 4, 2));
  std::vector<s2::Conservative> states(
      static_cast<std::size_t>(b.view.n_cells), uniform(gas));
  s2::Diagnostics diag;
  const double dt0 = stable_dt(b.view, states, gas, b.geom, b.bc,
                               FluxScheme::Roe, 0.5, diag);
  StepControl c;
  c.cfl = 0.5;
  c.t_final = 1.5 * dt0;
  c.fixed_dt = dt0;
  FluxParams params;
  StepReport rep = advance_ssprk2(states, b.view, gas, b.geom, b.bc,
                                  FluxScheme::Roe, params, c, diag);
  CHECK(!rep.aborted);
  CHECK_EQ(rep.steps, (long long)2);
  CHECK(rep.last_step_adjusted);
  CHECK_NEAR(rep.last_dt, 0.5 * dt0, 1e-15);
  CHECK_NEAR(rep.final_time, c.t_final, 1e-15);
}

void test_invalid_abort_no_clip() {
  const s2::IdealGas gas = air();
  MeshBundle b = make_cartesian_bundle(periodic(4, 4, 1));
  s2::Conservative bad = uniform(gas);
  bad.rho = -1.0;
  std::vector<s2::Conservative> states(
      static_cast<std::size_t>(b.view.n_cells), bad);
  const std::vector<s2::Conservative> before = states;
  s2::Diagnostics diag;
  StepControl c;
  c.cfl = 0.5;
  c.t_final = 0.01;
  c.fixed_dt = 1e-6;
  FluxParams params;
  StepReport rep = advance_ssprk2(states, b.view, gas, b.geom, b.bc,
                                  FluxScheme::Rusanov, params, c, diag);
  CHECK(rep.aborted);
  CHECK_EQ(rep.abort_step, (long long)0);
  CHECK_EQ(rep.abort_cell, (long long)0);
  CHECK(identical(states, before));  // no repair/clipping/substitution
  CHECK_EQ(rep.steps, (long long)0);
}

void test_stage_abort() {
  // A deliberately huge fixed dt makes stage 1 inadmissible; the run aborts
  // and the last assigned state (the initial one) is preserved unchanged.
  const s2::IdealGas gas = air();
  CartesianSpec spec;
  spec.nx = 2;
  spec.ny = spec.nz = 1;
  spec.periodic_x = spec.periodic_y = spec.periodic_z = false;
  MeshBundle b = make_cartesian_bundle(spec);
  s2::Primitive q0, q1;
  q0.rho = q1.rho = 1.225;
  q0.u = q0.v = q0.w = q1.u = q1.v = q1.w = 0.0;
  q0.p = 101325.0;
  q1.p = 1.0;
  s2::Diagnostics d;
  s2::Conservative U0, U1;
  s2::primitive_to_conservative(q0, gas, U0, d);
  s2::primitive_to_conservative(q1, gas, U1, d);
  std::vector<s2::Conservative> states = {U0, U1};
  const std::vector<s2::Conservative> before = states;
  StepControl c;
  c.cfl = 0.5;
  c.t_final = 1.0;
  c.fixed_dt = 1.0;
  FluxParams params;
  StepReport rep = advance_ssprk2(states, b.view, gas, b.geom, b.bc,
                                  FluxScheme::Roe, params, c, d);
  CHECK(rep.aborted);
  CHECK_EQ(rep.abort_step, (long long)0);
  CHECK(rep.abort_cell >= 0);
  CHECK(rep.abort_detail.find("stage 1") != std::string::npos);
  CHECK(identical(states, before));
}

void test_control_validation() {
  s2::IdealGas gas = air();
  MeshBundle b = make_cartesian_bundle(periodic(2, 1, 1));
  std::vector<s2::Conservative> states(
      static_cast<std::size_t>(b.view.n_cells), uniform(gas));
  s2::Diagnostics d;
  FluxParams params;
  StepControl c;
  c.cfl = 0.5;
  c.t_final = 0.0;
  bool threw = false;
  try {
    (void)advance_ssprk2(states, b.view, gas, b.geom, b.bc, FluxScheme::Rusanov,
                         params, c, d);
  } catch (const S3Error& e) {
    threw = e.code == S3ErrCode::InvalidParameter;
  }
  CHECK(threw);
}

}  // namespace

int main() {
  test_temporal_order();
  test_uniform_invariance();
  test_last_step_adjustment();
  test_invalid_abort_no_clip();
  test_stage_abort();
  test_control_validation();
  s2test::summary("s3_time_tests");
  return s2test::failures == 0 ? 0 : 1;
}
