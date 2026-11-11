// S3 stable-step tests for the cached internal ResidualAssembler.
//
// The member stable_dt was added for performance (no per-step allocations). It
// must reproduce the public free function exactly and must not swallow an
// inadmissible state through to_primitive_unchecked + std::fmax. The
// fixed_dt=0 case exercises the member path through advance_ssprk2, which the
// verification harness never does (it always supplies a fixed dt).
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

#include "s2_state.hpp"
#include "s2_test_util.hpp"
#include "s3_assembly.hpp"
#include "s3_euler.hpp"

using namespace s3;

namespace {

s2::IdealGas air() { return s2::IdealGas{1.4, 287.05}; }

s2::Conservative make(double rho, double u, double v, double w, double p,
                      const s2::IdealGas& gas) {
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

CartesianSpec periodic(int nx, int ny, int nz) {
  CartesianSpec s;
  s.nx = nx;
  s.ny = ny;
  s.nz = nz;
  s.periodic_x = true;
  s.periodic_y = true;
  s.periodic_z = true;
  return s;
}

std::vector<s2::Conservative> smooth_states(const s2::IdealGas& gas,
                                            long long ncell) {
  std::vector<s2::Conservative> states(static_cast<std::size_t>(ncell));
  for (long long i = 0; i < ncell; ++i) {
    const double x = static_cast<double>(i) / static_cast<double>(ncell);
    states[static_cast<std::size_t>(i)] =
        make(1.225 * (1.0 + 0.05 * std::sin(6.283185307179586 * x)),
             30.0 * (1.0 + 0.01 * std::cos(6.283185307179586 * x)), -5.0, 3.0,
             101325.0 * (1.0 + 0.02 * std::cos(6.283185307179586 * x)), gas);
  }
  return states;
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

void test_member_matches_free() {
  const s2::IdealGas gas = air();
  MeshBundle b = make_cartesian_bundle(periodic(8, 8, 1));
  const std::vector<s2::Conservative> states =
      smooth_states(gas, b.view.n_cells);
  detail::ResidualAssembler assembler(b.view, b.bc, gas);
  s2::Diagnostics d1, d2;
  const double dm =
      assembler.stable_dt(states, b.geom, 0.5, d1);
  const double df =
      stable_dt(b.view, states, gas, b.geom, b.bc, FluxScheme::Roe, 0.5, d2);
  CHECK(dm > 0.0);
  CHECK_EQ(dm, df);
}

void test_member_matches_free_walls() {
  const s2::IdealGas gas = air();
  CartesianSpec spec;
  spec.nx = 3;
  spec.ny = 2;
  spec.nz = 1;
  spec.periodic_x = spec.periodic_y = spec.periodic_z = false;
  MeshBundle b = make_cartesian_bundle(spec);
  const std::vector<s2::Conservative> states =
      smooth_states(gas, b.view.n_cells);
  detail::ResidualAssembler assembler(b.view, b.bc, gas);
  s2::Diagnostics d1, d2;
  const double dm = assembler.stable_dt(states, b.geom, 0.5, d1);
  const double df =
      stable_dt(b.view, states, gas, b.geom, b.bc, FluxScheme::Roe, 0.5, d2);
  CHECK_EQ(dm, df);
}

void test_nonpositive_pressure_throws() {
  const s2::IdealGas gas = air();
  MeshBundle b = make_cartesian_bundle(periodic(4, 4, 1));
  std::vector<s2::Conservative> states(
      static_cast<std::size_t>(b.view.n_cells),
      make(1.225, 30.0, 0.0, 0.0, 101325.0, gas));
  states[0] = make(1.225, 0.0, 0.0, 0.0, 101325.0, gas);
  states[0].rho_E = 0.0;  // p = (gamma-1)(rhoE - rho*|u|^2/2) < 0

  detail::ResidualAssembler assembler(b.view, b.bc, gas);
  s2::Diagnostics d1;
  bool member_threw = false;
  try {
    (void)assembler.stable_dt(states, b.geom, 0.5, d1);
  } catch (const s2::S2Error&) {
    member_threw = true;
  }
  CHECK(member_threw);

  s2::Diagnostics d2;
  bool free_threw = false;
  try {
    (void)stable_dt(b.view, states, gas, b.geom, b.bc, FluxScheme::Roe, 0.5,d2);
  } catch (const s2::S2Error&) {
    free_threw = true;
  }
  CHECK(free_threw);
}

void test_nonfinite_state_throws() {
  const s2::IdealGas gas = air();
  MeshBundle b = make_cartesian_bundle(periodic(4, 4, 1));
  std::vector<s2::Conservative> states(
      static_cast<std::size_t>(b.view.n_cells),
      make(1.225, 30.0, 0.0, 0.0, 101325.0, gas));
  states[0].rho_u = std::numeric_limits<double>::quiet_NaN();

  detail::ResidualAssembler assembler(b.view, b.bc, gas);
  s2::Diagnostics d1;
  bool member_threw = false;
  try {
    (void)assembler.stable_dt(states, b.geom, 0.5, d1);
  } catch (const s2::S2Error&) {
    member_threw = true;
  }
  CHECK(member_threw);
}

void test_fixed_dt_zero_uses_member_path() {
  const s2::IdealGas gas = air();
  MeshBundle b = make_cartesian_bundle(periodic(4, 4, 1));
  std::vector<s2::Conservative> states(
      static_cast<std::size_t>(b.view.n_cells),
      make(1.225, 30.0, 0.0, 0.0, 101325.0, gas));
  const std::vector<s2::Conservative> before = states;
  s2::Diagnostics diag;
  FluxParams params;
  StepControl c;
  c.cfl = 0.5;
  c.t_final = 0.01;
  c.fixed_dt = 0.0;  // deliberately exercise assembler.stable_dt
  StepReport rep = advance_ssprk2(states, b.view, gas, b.geom, b.bc,
                                  FluxScheme::Roe, params, c, diag);
  CHECK(!rep.aborted);
  CHECK(rep.steps >= 1);
  CHECK(rep.dt_min > 0.0);
  CHECK(rep.dt_max > 0.0);
  CHECK_NEAR(rep.final_time, c.t_final, 1e-15);
  CHECK(identical(states, before));  // uniform flow: residual is exactly zero
}

}  // namespace

int main() {
  test_member_matches_free();
  test_member_matches_free_walls();
  test_nonpositive_pressure_throws();
  test_nonfinite_state_throws();
  test_fixed_dt_zero_uses_member_path();
  s2test::summary("s3_stable_dt_tests");
  return s2test::failures == 0 ? 0 : 1;
}
