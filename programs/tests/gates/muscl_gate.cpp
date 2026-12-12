// ============================================================================
// ① 役割 (Role):
//    S4 高次再構成部品（MUSCL2、最小二乗勾配、Venkatakrishnan / VanAlbada 制限関数、Roe 流束、
//    SSP-RK2）の線形再現性・極値有界性・空間2次精度の統合 Gate テスト。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - MusclReconstructor, NoLimiter, VenkatakrishnanLimiter, VanAlbadaLimiter
//    - RoeFlux, InviscidTerm, UniformTimeTerm, SspRk2Integrator
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3, §8
//    - docs/refactoring_implementation_plan.md Task 2
// ============================================================================
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/time/ssprk2_integrator.hpp"

#define GATE_CHECK(cond)                                                     \
  do {                                                                       \
    if (!(cond)) {                                                           \
      std::cerr << "FAIL at " << __FILE__ << ":" << __LINE__ << ": " #cond   \
                << "\n";                                                     \
      std::exit(1);                                                          \
    }                                                                        \
  } while (0)

namespace {

class MusclGateSystem final : public rans::ResidualEvaluator {
 public:
  MusclGateSystem(std::unique_ptr<rans::InviscidTerm> inv,
                  rans::BoundarySet bcs,
                  std::unique_ptr<rans::TimeTerm> time_term)
      : inv_(std::move(inv)), bcs_(std::move(bcs)), time_(std::move(time_term)) {}

  void evaluate(const rans::Mesh& mesh, const rans::IdealGas& gas,
                const rans::StateField& states, rans::ResidualWorkspace& ws) override {
    ws.clear();
    gas.to_primitive_batch(states, prim_);
    inv_->accumulate(mesh, gas, states, prim_, ws);
    bcs_.apply_inviscid(mesh, gas, inv_->flux(), prim_, states, ws);
    (void)time_->accumulate_rhs_and_diag(mesh, gas, states, ws);
  }

  bool is_local_time() const override { return time_->is_local_time(); }

 private:
  std::unique_ptr<rans::InviscidTerm> inv_;
  rans::BoundarySet bcs_;
  std::unique_ptr<rans::TimeTerm> time_;
  std::vector<rans::Primitive> prim_;
};

double run_acoustic_error(int nx, const rans::IdealGas& gas, bool use_van_albada = false) {
  using namespace rans;
  BoxSpec spec;
  spec.nx = nx;
  spec.ny = 1;
  spec.nz = 1;
  spec.lx = 1.0;
  spec.ly = 0.1;
  spec.lz = 0.1;
  spec.periodic_axes = {true, true, true};
  Mesh mesh = BoxMeshGenerator(spec).build();

  const double rho0 = 1.225, p0 = 101325.0;
  const double a0 = std::sqrt(gas.gamma() * p0 / rho0);
  const double eps = 1e-5;
  const double t_final = 0.25 / a0;

  auto init_state = [&](double x, double t) {
    const double phase = 2.0 * M_PI * (x - a0 * t);
    const double s = std::sin(phase);
    const double rho = rho0 * (1.0 + eps * s);
    const double u = a0 * eps * s;
    const double p = p0 * (1.0 + gas.gamma() * eps * s);
    return gas.to_conservative(Primitive{rho, u, 0.0, 0.0, p, 0.0, 0.0});
  };

  StateField states(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    states[static_cast<std::size_t>(c)] =
        init_state(mesh.cell_centroid[3 * static_cast<std::size_t>(c)], 0.0);
  }

  BoundarySet bcs;
  bcs.validate_against_mesh(mesh);
  const double dx = 1.0 / static_cast<double>(nx);
  const double dt_fixed = 0.2 * dx / a0;
  const long long n_steps = static_cast<long long>(std::llround(t_final / dt_fixed));
  const double dt = t_final / static_cast<double>(n_steps);

  std::unique_ptr<SlopeLimiter> limiter;
  if (use_van_albada) {
    limiter = std::make_unique<VanAlbadaLimiter>(1.0);
  } else {
    limiter = std::make_unique<VenkatakrishnanLimiter>(1.0);
  }
  MusclGateSystem sys(
      std::make_unique<InviscidTerm>(
          std::make_unique<MusclReconstructor>(std::move(limiter)),
          std::make_unique<RoeFlux>()),
      std::move(bcs), std::make_unique<UniformTimeTerm>(0.2, dt));

  ResidualWorkspace ws;
  ws.resize(mesh.n_cells, static_cast<long long>(mesh.faces.size()));
  SspRk2Integrator rk2;
  for (long long s = 0; s < n_steps; ++s) {
    StepStatus st = rk2.step(mesh, gas, sys, states, ws);
    GATE_CHECK(!st.aborted);
  }

  double err2 = 0.0, vol_sum = 0.0;
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const double x = mesh.cell_centroid[3 * static_cast<std::size_t>(c)];
    const Conservative ex = init_state(x, t_final);
    const double diff = states[static_cast<std::size_t>(c)].rho - ex.rho;
    const double v = mesh.cell_volume[static_cast<std::size_t>(c)];
    err2 += v * diff * diff;
    vol_sum += v;
  }
  return std::sqrt(err2 / vol_sum);
}

}  // namespace

int main() {
  using namespace rans;
  IdealGas gas(1.4, 287.05, 0.72);

  // 1. Linear profile reconstruction is exact on interior cells
  BoxSpec lspec;
  lspec.nx = 8;
  lspec.ny = 1;
  lspec.nz = 1;
  lspec.lx = 1.0;
  lspec.ly = 0.1;
  lspec.lz = 0.1;
  lspec.periodic_axes = {false, true, true};
  Mesh lmesh = BoxMeshGenerator(lspec).build();
  StateField lstates(static_cast<std::size_t>(lmesh.n_cells));
  for (long long c = 0; c < lmesh.n_cells; ++c) {
    const double x = lmesh.cell_centroid[3 * static_cast<std::size_t>(c)];
    lstates[static_cast<std::size_t>(c)] =
        gas.to_conservative(Primitive{1.0 + 0.5 * x, 20.0 + 10.0 * x, 0.0, 0.0,
                                      100000.0 + 2000.0 * x, 0.0, 0.0});
  }
  MusclReconstructor muscl_vk(std::make_unique<VenkatakrishnanLimiter>(1.0));
  GATE_CHECK(muscl_vk.kappa() == 0.0);
  std::vector<Conservative> qL, qR;
  std::vector<Primitive> lprim, wLf, wRf;
  gas.to_primitive_batch(lstates, lprim);
  muscl_vk.reconstruct_faces(lmesh, gas, lstates, lprim, qL, qR, wLf, wRf);
  for (long long fi = 0; fi < lmesh.n_interior_faces; ++fi) {
    const FaceGeom& f = lmesh.faces[static_cast<std::size_t>(fi)];
    if (f.owner == 0 || f.neighbour == lmesh.n_cells - 1) continue;  // skip boundary-adjacent cells
    const Primitive wL = gas.to_primitive(qL[static_cast<std::size_t>(fi)]);
    const Primitive wR = gas.to_primitive(qR[static_cast<std::size_t>(fi)]);
    const double xf = f.centroid[0];
    GATE_CHECK(std::fabs(wL.rho - (1.0 + 0.5 * xf)) < 1e-13);
    GATE_CHECK(std::fabs(wR.rho - (1.0 + 0.5 * xf)) < 1e-13);
    GATE_CHECK(std::fabs(wL.u - (20.0 + 10.0 * xf)) < 1e-12);
    GATE_CHECK(std::fabs(wR.p - (100000.0 + 2000.0 * xf)) < 1e-9);
  }
  for (const double kappa_val : {1.0 / 3.0, 1.0, -1.0}) {
    MusclReconstructor muscl_k(std::make_unique<VenkatakrishnanLimiter>(1.0), kappa_val);
    GATE_CHECK(std::fabs(muscl_k.kappa() - kappa_val) < 1e-15);
    muscl_k.reconstruct_faces(lmesh, gas, lstates, lprim, qL, qR, wLf, wRf);
    for (long long fi = 0; fi < lmesh.n_interior_faces; ++fi) {
      const FaceGeom& f = lmesh.faces[static_cast<std::size_t>(fi)];
      if (f.owner == 0 || f.neighbour == lmesh.n_cells - 1) continue;
      const Primitive wL = gas.to_primitive(qL[static_cast<std::size_t>(fi)]);
      const Primitive wR = gas.to_primitive(qR[static_cast<std::size_t>(fi)]);
      const double xf = f.centroid[0];
      GATE_CHECK(std::fabs(wL.rho - (1.0 + 0.5 * xf)) < 1e-13);
      GATE_CHECK(std::fabs(wR.rho - (1.0 + 0.5 * xf)) < 1e-13);
      GATE_CHECK(std::fabs(wL.u - (20.0 + 10.0 * xf)) < 1e-12);
      GATE_CHECK(std::fabs(wR.p - (100000.0 + 2000.0 * xf)) < 1e-9);
    }
  }

  for (const double kappa_val : {0.0, 1.0 / 3.0, 1.0, -1.0}) {
    MusclReconstructor muscl_va(std::make_unique<VanAlbadaLimiter>(1.0), kappa_val);
    GATE_CHECK(std::fabs(muscl_va.kappa() - kappa_val) < 1e-15);
    muscl_va.reconstruct_faces(lmesh, gas, lstates, lprim, qL, qR, wLf, wRf);
    for (long long fi = 0; fi < lmesh.n_interior_faces; ++fi) {
      const FaceGeom& f = lmesh.faces[static_cast<std::size_t>(fi)];
      if (f.owner == 0 || f.neighbour == lmesh.n_cells - 1) continue;
      const Primitive wL = gas.to_primitive(qL[static_cast<std::size_t>(fi)]);
      const Primitive wR = gas.to_primitive(qR[static_cast<std::size_t>(fi)]);
      const double xf = f.centroid[0];
      GATE_CHECK(std::fabs(wL.rho - (1.0 + 0.5 * xf)) < 1e-13);
      GATE_CHECK(std::fabs(wR.rho - (1.0 + 0.5 * xf)) < 1e-13);
      GATE_CHECK(std::fabs(wL.u - (20.0 + 10.0 * xf)) < 1e-12);
      GATE_CHECK(std::fabs(wR.p - (100000.0 + 2000.0 * xf)) < 1e-9);
    }
  }

  // 2. Step jump boundedness: strict limiter(0.0) gives 0 new extrema; eps=1.0 keeps overshoot O(h^3)
  auto run_jump = [&](double k_val, double tol, bool use_van_albada) {
    BoxSpec jspec;
    jspec.nx = 16;
    jspec.ny = 1;
    jspec.nz = 1;
    jspec.lx = 1.0;
    jspec.ly = 0.1;
    jspec.lz = 0.1;
    jspec.periodic_axes = {true, true, true};
    Mesh jmesh = BoxMeshGenerator(jspec).build();
    StateField jstates(static_cast<std::size_t>(jmesh.n_cells));
    for (long long c = 0; c < jmesh.n_cells; ++c) {
      const double x = jmesh.cell_centroid[3 * static_cast<std::size_t>(c)];
      const double rho = (x > 0.25 && x < 0.75) ? 2.0 : 1.0;
      jstates[static_cast<std::size_t>(c)] =
          gas.to_conservative(Primitive{rho, 10.0, 0.0, 0.0, 101325.0, 0.0, 0.0});
    }
    BoundarySet jbcs;
    jbcs.validate_against_mesh(jmesh);
    std::unique_ptr<SlopeLimiter> jlim;
    if (use_van_albada) {
      jlim = std::make_unique<VanAlbadaLimiter>(k_val);
    } else {
      jlim = std::make_unique<VenkatakrishnanLimiter>(k_val);
    }
    MusclGateSystem jsys(
        std::make_unique<InviscidTerm>(
            std::make_unique<MusclReconstructor>(std::move(jlim)),
            std::make_unique<RoeFlux>()),
        std::move(jbcs), std::make_unique<UniformTimeTerm>(0.2));
    ResidualWorkspace jws;
    jws.resize(jmesh.n_cells, static_cast<long long>(jmesh.faces.size()));
    SspRk2Integrator rk2;
    StepStatus jst = rk2.step(jmesh, gas, jsys, jstates, jws);
    GATE_CHECK(!jst.aborted);
    for (long long c = 0; c < jmesh.n_cells; ++c) {
      const double rho = jstates[static_cast<std::size_t>(c)].rho;
      GATE_CHECK(rho >= 1.0 - tol && rho <= 2.0 + tol);
    }
  };
  run_jump(0.0, 1e-14, false);
  run_jump(1.0, 5e-3, false);
  run_jump(0.0, 1e-14, true);
  run_jump(1.0, 5e-3, true);

  // 3. Smooth acoustic wave on N=32, 64 achieves observed L2 order p_obs >= 1.9
  const double e32 = run_acoustic_error(32, gas, false);
  const double e64 = run_acoustic_error(64, gas, false);
  const double p_obs = std::log2(e32 / e64);
  std::cout << "s4_muscl_gate (VK): e32=" << e32 << " e64=" << e64 << " p_obs=" << p_obs << "\n";
  GATE_CHECK(p_obs >= 1.9);

  const double e32_va = run_acoustic_error(32, gas, true);
  const double e64_va = run_acoustic_error(64, gas, true);
  const double p_obs_va = std::log2(e32_va / e64_va);
  std::cout << "s4_muscl_gate (VA): e32=" << e32_va << " e64=" << e64_va
            << " p_obs=" << p_obs_va << "\n";
  GATE_CHECK(p_obs_va >= 1.9);

  std::cout << "s4_muscl_gate: ALL PASS\n";
  return 0;
}
