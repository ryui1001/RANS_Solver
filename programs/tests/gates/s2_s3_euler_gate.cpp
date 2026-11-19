// ============================================================================
// ① 役割 (Role):
//    S2/S3 オイラー流体部品（Rusanov/Roe 流束、Upwind4 再構成、SlipWall/周期境界、
//    SSP-RK2 時間積分、一様流保持・歪対称性・保存則・異常状態拒否）の統合 Gate テスト。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - RusanovFlux, RoeFlux, LowMachRoeFlux, Upwind4Reconstructor, InviscidTerm, BoundarySet,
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
#include "rans/flux/ausm_flux.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/flux/rusanov_flux.hpp"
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
  LowMachRoeFlux l2roe;
  AusmFlux ausm;

  // 1. Flux skew-symmetry F(qL, qR, n) == -F(qR, qL, -n) & non-positive rejection
  const Primitive wL{1.2, 40.0, -15.0, 8.0, 101325.0, 0.0, 0.0};
  const Primitive wR{0.9, 75.0, 12.0, -4.0, 85000.0, 0.0, 0.0};
  const Conservative qL = gas.to_conservative(wL);
  const Conservative qR = gas.to_conservative(wR);
  const double n_pos[3] = {0.6, 0.8, 0.0};
  const double n_neg[3] = {-0.6, -0.8, 0.0};
  const double area = 0.25;

  for (const InviscidFlux* f : {static_cast<const InviscidFlux*>(&rusanov),
                                static_cast<const InviscidFlux*>(&roe),
                                static_cast<const InviscidFlux*>(&l2roe),
                                static_cast<const InviscidFlux*>(&ausm)}) {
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

  // AUSM: 負圧入力は NonPositiveState を送出（負密度は上のループで既存検査・Review Focus 1）
  {
    const Conservative qP = gas.to_conservative(Primitive{1.0, 0.0, 0.0, 0.0, 101325.0, 0.0, 0.0});
    const Conservative qN{1.0, 0.0, 0.0, 0.0, -1.0};  // v=0・ρE<0 → p=(γ-1)ρE<0（to_conservative は p 検証で通らない）
    const double nx[3] = {1.0, 0.0, 0.0};
    bool caught = false;
    try {
      (void)ausm.evaluate_single(gas, qP, qN, nx, 1.0);
    } catch (const SolverError& e) {
      caught = (e.code == ErrCode::NonPositiveState);
    }
    GATE_CHECK(caught);
  }

  // Supersonic Riemann limit: when max(M_L, M_R) >= 1, LowMachRoeFlux == RoeFlux exactly
  const Conservative qSupL = gas.to_conservative(Primitive{1.2, 450.0, 10.0, 0.0, 101325.0, 0.0, 0.0});
  const Conservative qSupR = gas.to_conservative(Primitive{0.8, 300.0, -5.0, 0.0, 60000.0, 0.0, 0.0});
  const Flux5 f_roe_sup = roe.evaluate_single(gas, qSupL, qSupR, n_pos, area);
  const Flux5 f_l2_sup = l2roe.evaluate_single(gas, qSupL, qSupR, n_pos, area);
  GATE_CHECK(std::fabs(f_roe_sup.mass - f_l2_sup.mass) <= 1e-14);
  GATE_CHECK(std::fabs(f_roe_sup.mx - f_l2_sup.mx) <= 1e-13);
  GATE_CHECK(std::fabs(f_roe_sup.energy - f_l2_sup.energy) <= 1e-12);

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

  for (int scheme = 0; scheme < 4; ++scheme) {
    BoundarySet bcs;
    bcs.add("ymin", std::make_unique<SlipWallBc>());
    bcs.add("ymax", std::make_unique<SlipWallBc>());
    bcs.validate_against_mesh(box);
    std::unique_ptr<InviscidFlux> flux_ptr;
    if (scheme == 0) flux_ptr = std::make_unique<RusanovFlux>();
    else if (scheme == 1) flux_ptr = std::make_unique<RoeFlux>();
    else if (scheme == 2) flux_ptr = std::make_unique<LowMachRoeFlux>();
    else flux_ptr = std::make_unique<AusmFlux>();  // scheme 3: 周期面あり box（周期ペア経路込みで厳密 0）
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

  // 4. LowMachRoeFlux: Sod-like Riemann conservation & 2nd-order spatial accuracy on smooth M=0.1 wave
  {
    StateField riemann_st(static_cast<std::size_t>(pbox.n_cells));
    for (long long c = 0; c < pbox.n_cells; ++c) {
      const double x = pbox.cell_centroid[3 * static_cast<std::size_t>(c)];
      const bool left = (x > 0.25 && x < 0.75);
      riemann_st[static_cast<std::size_t>(c)] = gas.to_conservative(
          Primitive{left ? 1.0 : 0.5, 35.0, 0.0, 0.0, left ? 100000.0 : 95000.0, 0.0, 0.0});
    }
    const Flux5 r_before = total_conserved(pbox, riemann_st);
    BoundarySet rbcs;
    rbcs.validate_against_mesh(pbox);
    EulerGateSystem rsys(
        std::make_unique<InviscidTerm>(
            std::make_unique<MusclReconstructor>(std::make_unique<VanAlbadaLimiter>(1.0), 1.0 / 3.0),
            std::make_unique<LowMachRoeFlux>()),
        std::move(rbcs), std::make_unique<UniformTimeTerm>(0.2));
    for (int step = 0; step < 10; ++step) {
      StepStatus st = rk2.step(pbox, gas, rsys, riemann_st, pws);
      GATE_CHECK(!st.aborted);
    }
    const Flux5 r_after = total_conserved(pbox, riemann_st);
    GATE_CHECK(std::fabs(r_after.mass - r_before.mass) / r_before.mass < 1e-13);
    GATE_CHECK(std::fabs(r_after.energy - r_before.energy) / r_before.energy < 1e-13);

    auto l2_advection_err = [&](int nx) {
      BoxSpec aspec;
      aspec.nx = nx;
      aspec.ny = 1;
      aspec.nz = 1;
      aspec.lx = 1.0;
      aspec.ly = 0.1;
      aspec.lz = 0.1;
      aspec.periodic_axes = {true, true, true};
      Mesh amesh = BoxMeshGenerator(aspec).build();
      const double u0 = 0.1 * a0;
      const double t_end = 0.1 / a0;
      const double dx = 1.0 / static_cast<double>(nx);
      const long long nsteps = static_cast<long long>(std::llround(t_end / (0.15 * dx / a0)));
      const double dt = t_end / static_cast<double>(nsteps);
      auto exact = [&](double x, double t) {
        const double rho = rho0 * (1.0 + 0.05 * std::sin(2.0 * M_PI * (x - u0 * t)));
        return gas.to_conservative(Primitive{rho, u0, 0.0, 0.0, p0, 0.0, 0.0});
      };
      StateField ast(static_cast<std::size_t>(amesh.n_cells));
      for (long long c = 0; c < amesh.n_cells; ++c) {
        ast[static_cast<std::size_t>(c)] = exact(amesh.cell_centroid[3 * static_cast<std::size_t>(c)], 0.0);
      }
      BoundarySet abcs;
      abcs.validate_against_mesh(amesh);
      EulerGateSystem asys(
          std::make_unique<InviscidTerm>(
              std::make_unique<MusclReconstructor>(std::make_unique<VenkatakrishnanLimiter>(1.0), 1.0 / 3.0),
              std::make_unique<LowMachRoeFlux>()),
          std::move(abcs), std::make_unique<UniformTimeTerm>(0.15, dt));
      ResidualWorkspace aws;
      aws.resize(amesh.n_cells, static_cast<long long>(amesh.faces.size()));
      for (long long s = 0; s < nsteps; ++s) {
        StepStatus st = rk2.step(amesh, gas, asys, ast, aws);
        GATE_CHECK(!st.aborted);
      }
      double err2 = 0.0;
      for (long long c = 0; c < amesh.n_cells; ++c) {
        const double ex = exact(amesh.cell_centroid[3 * static_cast<std::size_t>(c)], t_end).rho;
        const double d = ast[static_cast<std::size_t>(c)].rho - ex;
        err2 += d * d;
      }
      return std::sqrt(err2 / static_cast<double>(amesh.n_cells));
    };
    const double e32 = l2_advection_err(32);
    const double e64 = l2_advection_err(64);
    const double p_obs = std::log2(e32 / e64);
    std::cout << "s2_s3_euler_gate (LowMachRoeFlux M=0.1): e32=" << e32
              << " e64=" << e64 << " p_obs=" << p_obs << "\n";
    GATE_CHECK(p_obs >= 1.9);
  }

  std::cout << "s2_s3_euler_gate: ALL PASS\n";
  return 0;
}
