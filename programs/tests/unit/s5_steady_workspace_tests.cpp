// Independent allocation/abort regression: repeated steps must reuse buffers.
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>
#include <vector>

#include "s5_navier.hpp"

namespace {
std::size_t watched_bytes = 0;
std::size_t allocations = 0;
bool watching = false;
int failures = 0;
void check(bool value, const char* message) {
  if (!value) { ++failures; std::printf("FAIL: %s\n", message); }
}
}

void* operator new(std::size_t n) {
  if (watching && n == watched_bytes) ++allocations;
  if (void* p = std::malloc(n ? n : 1)) return p;
  throw std::bad_alloc();
}
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }

namespace {
s5::Gas gas() {
  s5::Gas g;
  g.gamma = 1.4; g.R = 287.05; g.Pr = .72;
  g.mu = 1.8e-5;
  g.kappa = g.mu * g.cp() / g.Pr;
  return g;
}
s5::Mesh mesh() {
  std::array<s5::BcType, 6> bc;
  bc.fill(s5::BcType::Periodic);
  return s5::make_box_mesh(s5::uniform_box(8, 4, 1, 1., 1., 1., bc));
}
std::vector<s2::Conservative> initial(const s5::Mesh& m, const s5::Gas& g) {
  std::vector<s2::Conservative> u(m.n_cells);
  for (std::size_t c = 0; c < u.size(); ++c) {
    s5::Prim w;
    w.rho = 1. + .01 * std::sin(6.283185307179586 * m.centroid[3*c]);
    w.u = 10.; w.v = .1; w.w = 0.; w.p = 100000.;
    w.T = w.p / (w.rho * g.R);
    w.a = std::sqrt(g.gamma * w.p / w.rho);
    u[c] = s5::conservative(w, g);
  }
  return u;
}
std::size_t solve_allocations(long long steps) {
  auto m = mesh(); auto g = gas(); auto u = initial(m, g);
  s5::Options opt;
  opt.recon = s3::Reconstruction::FirstOrder;
  s5::Operator op(m, g, opt);
  s5::StepControl ctl;
  ctl.cfl = .1; ctl.max_steps = steps; ctl.residual_tol = 1e-30;
  s2::Diagnostics diag;
  watched_bytes = u.size() * sizeof(s2::Flux);
  allocations = 0;
  watching = true;
  const auto rep = s5::steady_solve(u, op, ctl, diag);
  watching = false;
  check(!rep.aborted && rep.steps == steps, "bounded solve must finish all requested steps");
  return allocations;
}
void abort_preserves_state() {
  auto m = mesh(); auto g = gas(); auto u = initial(m, g);
  const auto before = u;
  int calls = 0;
  s5::Options opt;
  opt.recon = s3::Reconstruction::FirstOrder;
  opt.source = [&](long long c, const s2::Conservative&) {
    if (c == 0 && ++calls == 2)
      throw s5::S5Error(s5::ErrCode::InvalidParameter, "injected post-step source failure");
    return s2::Flux{};
  };
  s5::Operator op(m, g, opt);
  s5::StepControl ctl;
  ctl.cfl = .1; ctl.max_steps = 4; ctl.residual_tol = 1e-30;
  s2::Diagnostics diag;
  const auto rep = s5::steady_solve(u, op, ctl, diag);
  check(rep.aborted && rep.steps == 0, "post-step failure must abort before commit");
  for (std::size_t c = 0; c < u.size(); ++c) {
    check(u[c].rho == before[c].rho && u[c].rho_u == before[c].rho_u &&
          u[c].rho_v == before[c].rho_v && u[c].rho_w == before[c].rho_w &&
          u[c].rho_E == before[c].rho_E, "failed step must preserve every state component");
  }
}
void abort_preserves_last_committed_state() {
  auto m = mesh(); auto g = gas(); auto u = initial(m, g);
  auto expected = u;
  s5::Options ref_opt;
  ref_opt.recon = s3::Reconstruction::FirstOrder;
  s5::Operator ref_op(m, g, ref_opt);
  s5::StepControl ctl;
  ctl.cfl = .1; ctl.max_steps = 1; ctl.residual_tol = 1e-30;
  s2::Diagnostics ref_diag;
  const auto ref_rep = s5::steady_solve(expected, ref_op, ctl, ref_diag);
  check(!ref_rep.aborted && ref_rep.steps == 1, "reference must commit one step");
  int calls = 0;
  s5::Options opt = ref_opt;
  opt.source = [&](long long c, const s2::Conservative&) {
    if (c == 0 && ++calls == 3)
      throw s5::S5Error(s5::ErrCode::InvalidParameter, "failure after one committed step");
    return s2::Flux{};
  };
  s5::Operator op(m, g, opt);
  ctl.max_steps = 4;
  s2::Diagnostics diag;
  const auto rep = s5::steady_solve(u, op, ctl, diag);
  check(rep.aborted && rep.steps == 1, "second step must fail after first commit");
  for (std::size_t c = 0; c < u.size(); ++c) {
    check(u[c].rho == expected[c].rho && u[c].rho_u == expected[c].rho_u &&
          u[c].rho_v == expected[c].rho_v && u[c].rho_w == expected[c].rho_w &&
          u[c].rho_E == expected[c].rho_E,
          "failed reused-buffer step must retain last committed state");
  }
}
}
int main() {
  const auto one = solve_allocations(1);
  const auto four = solve_allocations(4);
  std::printf("state/residual-sized allocations: one=%zu four=%zu\n", one, four);
  check(one == four, "state/residual-sized buffer allocations must not grow with step count");
  abort_preserves_state();
  abort_preserves_last_committed_state();
  if (failures) return 1;
  std::puts("ALL PASS");
}
