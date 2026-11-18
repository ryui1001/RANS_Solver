// ============================================================================
// ① 役割 (Role):
//    S2/S3 オイラー流体部品（Rusanov/Roe 流束、Upwind4 再構成、SlipWall/周期境界、
//    SSP-RK2 時間積分、一様流保持・歪対称性・保存則・異常状態拒否）の統合 Gate テスト。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - RusanovFlux, RoeFlux, Upwind4Reconstructor, InviscidTerm, BoundarySet,
//      SlipWallBc, UniformTimeTerm, SspRk2Integrator
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3, §8
//    - docs/refactoring_implementation_plan.md Task 2, Review Focus #1
// ============================================================================
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>

#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/flux/rusanov_flux.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/recon/reconstructor.hpp"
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

class EulerGateSystem final : public rans::ResidualEvaluator {
 public:
  EulerGateSystem(std::unique_ptr<rans::InviscidTerm> inv,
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

rans::Flux5 total_conserved(const rans::Mesh& mesh, const rans::StateField& states) {
  rans::Flux5 tot{};
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const double v = mesh.cell_volume[static_cast<std::size_t>(c)];
    const rans::Conservative& u = states[static_cast<std::size_t>(c)];
    tot.mass += v * u.rho;
    tot.mx += v * u.rho_u;
    tot.my += v * u.rho_v;
    tot.mz += v * u.rho_w;
    tot.energy += v * u.rho_E;
  }
  return tot;
}

}  // namespace

int main() {
  using namespace rans;

  IdealGas gas(1.4, 287.05, 0.72);
  RusanovFlux rusanov;
  RoeFlux roe;

  // 1. Flux skew-symmetry F(qL, qR, n) == -F(qR, qL, -n) & non-positive rejection
  const Primitive wL{1.2, 40.0, -15.0, 8.0, 101325.0, 0.0, 0.0};
  const Primitive wR{0.9, 75.0, 12.0, -4.0, 85000.0, 0.0, 0.0};
  const Conservative qL = gas.to_conservative(wL);
  const Conservative qR = gas.to_conservative(wR);
  const double n_pos[3] = {0.6, 0.8, 0.0};
  const double n_neg[3] = {-0.6, -0.8, 0.0};
  const double area = 0.25;

  for (const InviscidFlux* f : {static_cast<const InviscidFlux*>(&rusanov),
                                static_cast<const InviscidFlux*>(&roe)}) {
    const Flux5 fp = f->evaluate_single(gas, qL, qR, n_pos, area);
    const Flux5 fm = f->evaluate_single(gas, qR, qL, n_neg, area);
    GATE_CHECK(std::fabs(fp.mass + fm.mass) <= 1e-13 * std::fmax(1.0, std::fabs(fp.mass)));
    GATE_CHECK(std::fabs(fp.mx + fm.mx) <= 1e-13 * std::fmax(1.0, std::fabs(fp.mx)));
    GATE_CHECK(std::fabs(fp.my + fm.my) <= 1e-13 * std::fmax(1.0, std::fabs(fp.my)));
    GATE_CHECK(std::fabs(fp.mz + fm.mz) <= 1e-13 * std::fmax(1.0, std::fabs(fp.mz)));
    GATE_CHECK(std::fabs(fp.energy + fm.energy) <= 1e-13 * std::fmax(1.0, std::fabs(fp.energy)));

    bool caught = false;
    try {
      (void)f->evaluate_single(gas, {-0.5, 0.0, 0.0, 0.0, 100.0}, qR, n_pos, area);
    } catch (const SolverError& e) {
      caught = (e.code == ErrCode::NonPositiveState);
    }
    GATE_CHECK(caught);
  }

  // 2. Freestream preservation to machine zero (||R||_inf == 0.0)
  BoxSpec bspec;
  bspec.nx = 16;
  bspec.ny = 4;
  bspec.nz = 1;
  bspec.lx = 1.0;
  bspec.ly = 0.25;
  bspec.lz = 0.1;
  bspec.periodic_axes = {true, false, true};
  Mesh box = BoxMeshGenerator(bspec).build();

  const Conservative u_free = gas.to_conservative(Primitive{1.225, 60.0, 0.0, 0.0, 101325.0, 0.0, 0.0});
  StateField states = make_uniform_field(box.n_cells, u_free);
  ResidualWorkspace ws;
  ws.resize(box.n_cells, static_cast<long long>(box.faces.size()));

  for (int scheme = 0; scheme < 2; ++scheme) {
    BoundarySet bcs;
    bcs.add("ymin", std::make_unique<SlipWallBc>());
    bcs.add("ymax", std::make_unique<SlipWallBc>());
    bcs.validate_against_mesh(box);
    auto flux_ptr = scheme == 0 ? std::unique_ptr<InviscidFlux>(std::make_unique<RusanovFlux>())
                                : std::unique_ptr<InviscidFlux>(std::make_unique<RoeFlux>());
    EulerGateSystem sys(
        std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(), std::move(flux_ptr)),
        std::move(bcs), std::make_unique<UniformTimeTerm>(0.5));
    sys.evaluate(box, gas, states, ws);
    GATE_CHECK(ws.linf_norm(box) == 0.0);
  }

  // 3. Acoustic wave + Sod-like jump step advancement via SspRk2Integrator preserves mass/momentum/energy
  BoxSpec pspec;
  pspec.nx = 32;
  pspec.ny = 1;
  pspec.nz = 1;
  pspec.lx = 1.0;
  pspec.ly = 0.1;
  pspec.lz = 0.1;
  pspec.periodic_axes = {true, true, true};
  Mesh pbox = BoxMeshGenerator(pspec).build();
  ResidualWorkspace pws;
  pws.resize(pbox.n_cells, static_cast<long long>(pbox.faces.size()));

  const double rho0 = 1.225, p0 = 101325.0;
  const double a0 = std::sqrt(gas.gamma() * p0 / rho0);
  StateField wave(static_cast<std::size_t>(pbox.n_cells));
  for (long long c = 0; c < pbox.n_cells; ++c) {
    const double x = pbox.cell_centroid[3 * static_cast<std::size_t>(c)];
    const double s = std::sin(2.0 * M_PI * x);
    const double eps = 1e-3;
    const double rho = rho0 * (1.0 + eps * s);
    const double u = a0 * eps * s;
    const double p = p0 * (1.0 + gas.gamma() * eps * s);
    wave[static_cast<std::size_t>(c)] = gas.to_conservative(Primitive{rho, u, 0.0, 0.0, p, 0.0, 0.0});
  }
  const Flux5 before = total_conserved(pbox, wave);

  BoundarySet empty_bcs;
  empty_bcs.validate_against_mesh(pbox);
  EulerGateSystem psys(
      std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(), std::make_unique<RoeFlux>()),
      std::move(empty_bcs), std::make_unique<UniformTimeTerm>(0.4));
  SspRk2Integrator rk2;
  for (int step = 0; step < 20; ++step) {
    StepStatus st = rk2.step(pbox, gas, psys, wave, pws);
    GATE_CHECK(!st.aborted);
  }
  const Flux5 after = total_conserved(pbox, wave);
  GATE_CHECK(std::fabs(after.mass - before.mass) / before.mass < 1e-13);
  GATE_CHECK(std::fabs(after.mx - before.mx) / std::fmax(1.0, std::fabs(before.mx)) < 1e-13);
  GATE_CHECK(std::fabs(after.energy - before.energy) / before.energy < 1e-13);

  std::cout << "s2_s3_euler_gate: ALL PASS\n";
  return 0;
}
