// ============================================================================
// ① 役割 (Role):
//    S2/S3 オイラー流体部品（Rusanov/Roe 流束、Upwind4 再構成、SlipWall/周期境界、
//    SSP-RK2 時間積分、一様流保持・歪対称性・保存則・異常状態拒否）の統合 Gate テスト。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - RusanovFlux, RoeFlux, LowMachRoeFlux, AusmFlux(AUSM+-up), ShusFlux(SHUS),
//      SlauFlux(SLAU), Upwind4Reconstructor, InviscidTerm,
//      BoundarySet, SlipWallBc, UniformTimeTerm, SspRk2Integrator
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
#include "rans/flux/shus_flux.hpp"
#include "rans/flux/slau_flux.hpp"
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
  ShusFlux shus;
  SlauFlux slau;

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
                                static_cast<const InviscidFlux*>(&ausm),
                                static_cast<const InviscidFlux*>(&shus),
                                static_cast<const InviscidFlux*>(&slau)}) {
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

  // AUSM/SHUS/SLAU: 負圧入力は NonPositiveState を送出（負密度は上のループで既存検査・Review Focus 1）
  {
    const Conservative qP = gas.to_conservative(Primitive{1.0, 0.0, 0.0, 0.0, 101325.0, 0.0, 0.0});
    const Conservative qN{1.0, 0.0, 0.0, 0.0, -1.0};  // v=0・ρE<0 → p=(γ-1)ρE<0（to_conservative は p 検証で通らない）
    const double nx[3] = {1.0, 0.0, 0.0};
    for (const InviscidFlux* f : {static_cast<const InviscidFlux*>(&ausm),
                                  static_cast<const InviscidFlux*>(&shus),
                                  static_cast<const InviscidFlux*>(&slau)}) {
      bool caught = false;
      try {
        (void)f->evaluate_single(gas, qP, qN, nx, 1.0);
      } catch (const SolverError& e) {
        caught = (e.code == ErrCode::NonPositiveState);
      }
      GATE_CHECK(caught);
    }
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

  for (int scheme = 0; scheme < 6; ++scheme) {
    BoundarySet bcs;
    bcs.add("ymin", std::make_unique<SlipWallBc>());
    bcs.add("ymax", std::make_unique<SlipWallBc>());
    bcs.validate_against_mesh(box);
    std::unique_ptr<InviscidFlux> flux_ptr;
    if (scheme == 0) flux_ptr = std::make_unique<RusanovFlux>();
    else if (scheme == 1) flux_ptr = std::make_unique<RoeFlux>();
    else if (scheme == 2) flux_ptr = std::make_unique<LowMachRoeFlux>();
    else if (scheme == 3) flux_ptr = std::make_unique<AusmFlux>();  // scheme 3: 周期面あり box（周期ペア経路込みで厳密 0）
    else if (scheme == 4) flux_ptr = std::make_unique<ShusFlux>();  // scheme 4: SHUS（同一周期 box・spec Gate 4 訂正により周期 box のみ）
    else flux_ptr = std::make_unique<SlauFlux>();  // scheme 5: SLAU（同一周期 box・mdot の逆対称が厳密成り立つため厳密 0）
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

  // 5. AusmFlux/ShusFlux/SlauFlux definitional properties & accuracy (spec Gate 2a-e/3/5-8/10; 2026-11-20 人間承認の基準訂正は ledger 記録)
  {
    const double nxp[3] = {1.0, 0.0, 0.0};
    const double nxm[3] = {-1.0, 0.0, 0.0};

    // (2a) 完全静止一様: 質量流束は厳密 0、運動量 = p・S（M̄=0 でも f_a 下限で除算安全）
    {
      const Conservative q0 = gas.to_conservative(Primitive{1.225, 0.0, 0.0, 0.0, 101325.0, 0.0, 0.0});
      const Flux5 f = ausm.evaluate_single(gas, q0, q0, nxp, 1.0);
      GATE_CHECK(f.mass == 0.0);
      GATE_CHECK(std::fabs(f.mx - 101325.0) <= 1e-13 * 101325.0);
      GATE_CHECK(f.energy == 0.0 && f.my == 0.0 && f.mz == 0.0);
    }

    // (2b) 一様速度平衡: 亜音速一律 v・Δp=0 → 質量流束 = ρ・v_n・S（低マッハ整合: 連成項は静まり対流厳密）
    {
      const Conservative qu = gas.to_conservative(Primitive{1.225, 30.0, 0.0, 0.0, 101325.0, 0.0, 0.0});
      const Flux5 f = ausm.evaluate_single(gas, qu, qu, nxp, 0.5);
      const double expected = 1.225 * 30.0 * 0.5;
      GATE_CHECK(std::fabs(f.mass - expected) <= 1e-13 * expected);
    }

    // (2c) 静止接触: 面圧 = (p_L+p_R)/2 に連続。質量流束は Liou 2006 圧力拡散の閉形式一致（高圧→低圧）
    {
      const Primitive wl{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
      const Primitive wr{0.125, 0.0, 0.0, 0.0, 0.1, 0.0, 0.0};
      const Conservative ql = gas.to_conservative(wl);
      const Conservative qr = gas.to_conservative(wr);
      const Flux5 f = ausm.evaluate_single(gas, ql, qr, nxp, 1.0);
      const double gm = gas.gamma();
      const double hl = gm / ((gm - 1.0) * wl.rho) * wl.p;
      const double hr = gm / ((gm - 1.0) * wr.rho) * wr.p;
      const double cs = std::sqrt((gm - 1.0) / (gm + 1.0) * (hl + hr));  // v=0 → C = cs
      const double fa = 1e-2 * (2.0 - 1e-2);  // M̄=0 → M_o = M_coaf
      const double mp = -2.0 * 0.25 * (wr.p - wl.p) / (fa * (wl.rho + wr.rho) * cs * cs);
      const double m_exp = cs * wl.rho * mp;  // mp>0 → ρ_up = ρ_L
      GATE_CHECK(f.mass > 0.0 && m_exp > 0.0);
      GATE_CHECK(std::fabs(f.mass - m_exp) <= 1e-12 * m_exp);
      GATE_CHECK(std::fabs(f.mx - 0.5 * (wl.p + wr.p)) <= 1e-15);
      const Flux5 fr = ausm.evaluate_single(gas, qr, ql, nxm, 1.0);
      GATE_CHECK(std::fabs(f.mass + fr.mass) <= 1e-13 * f.mass);
      GATE_CHECK(std::fabs(f.mx + fr.mx) <= 1e-13 * f.mx);
      GATE_CHECK(std::fabs(f.energy + fr.energy) <= 1e-13 * f.energy);
    }

    // (2d) SHUS 静止接触: v=0・pR>pL・ρL≠ρR → 質量流束 = −(pR−pL)/c̄・S（高圧→低圧）、
    //      面圧 = (pL+pR)/2（β±(0)=½・論文 Eq. 4.14-4.16）。
    //      注: AUSM (2c) の連成閉形式とは**別式**。AUSM は Liou 2006 の圧力拡散 Mp∝1/f_a
    //      連成（(2c) の m_exp 参照）だが、SHUS は Eq. 4.17 の数値粘性係数
    //      ½(|M̄+1|+|M̄−1|−2|M̄|) が v=0 で 1 に縮退する FVS 型拡散で、c̄ のみ関与する。
    //      cbar・m_exp は kernel（Eq. 4.17/4.19）と同一順序の式でビット一致を狙う（Task 1 実測 PASS 形）。
    {
      const Primitive wl{0.125, 0.0, 0.0, 0.0, 0.1, 0.0, 0.0};
      const Primitive wr{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0};  // pR > pL・ρL ≠ ρR・v=0
      const Conservative ql = gas.to_conservative(wl);
      const Conservative qr = gas.to_conservative(wr);
      const Flux5 f = shus.evaluate_single(gas, ql, qr, nxp, 1.0);
      const double cbar = std::sqrt(gas.gamma() * (wl.p + wr.p) / (wl.rho + wr.rho));
      const double m_exp = -(wr.p - wl.p) / cbar;
      GATE_CHECK(f.mass < 0.0);  // pR > pL → −n 方向（高圧→低圧）
      GATE_CHECK(std::fabs(f.mass - m_exp) <= 1e-12 * std::fabs(m_exp));
      GATE_CHECK(std::fabs(f.mx - 0.5 * (wl.p + wr.p)) <= 1e-12);  // u=0 → mx = p^{1/2}・S
      std::cout << "s2_s3_euler_gate (ShusFlux stationary contact): m=" << f.mass
                << " m_exp=" << m_exp << " p_face=" << f.mx << "\n";
    }

    // (2e) 相互突合 (i): 一様==物理流束（spec 相互突合 (i)・Task 4 で明示 GATE 検査化）。
    //      一様入力 qL=qR=q（完全静止・亜音速 v≠0（±）・超音速（±）・3 次元斜め面の計 6 点）で
    //      ShusFlux/SlauFlux の面流束が physical_inviscid_flux(q, w, n·S) と相対 1e-13 で一致
    //      （全 5 成分・参考 print ではなく実断言）。両 kernel は一様入力で素朴風上物理流束へ
    //      厳密に縮退する（SHUS: β 混合=β⁺+β⁻≡1・Δρ/ΔV/Δp 散逸項は同一状態でゼロ。
    //      SLAU: Δp=0 で χ 散逸項ゼロ・V̂ 分割の和=|Vn|・β 補正項は恒等式でゼロ）ため、
    //      「独立 2 実装が対流主項を機械精度で共有」の相互突合になる。
    //      物理流束へ渡す w は kernel と同一の to_primitive(q) 往復後値（往復丸みを差し引いた
    //      本来の一致レベルを見るため・§SLAU 節前注と同趣旨）。
    {
      const double n_tilt[3] = {0.6, 0.8, 0.0};
      const double a_ref = std::sqrt(gas.gamma() * 101325.0 / 1.225);  // 静止状態の音速（超音速点の規格化）
      struct UniCase { Primitive w; const double* n; double area; };
      const UniCase ucases[6] = {
          {{1.225, 0.0, 0.0, 0.0, 101325.0, 0.0, 0.0}, nxp, 1.0},             // 完全静止（M̄=0）
          {{1.225, 30.0, 0.0, 0.0, 101325.0, 0.0, 0.0}, nxp, 0.5},            // 亜音速・正方向
          {{1.225, -30.0, 0.0, 0.0, 101325.0, 0.0, 0.0}, nxp, 0.5},           // 亜音速・負方向（風上=R 枝）
          {{1.225, 1.5 * a_ref, 0.0, 0.0, 101325.0, 0.0, 0.0}, nxp, 1.0},     // 超音速 M=1.5
          {{1.225, -2.0 * a_ref, 0.0, 0.0, 101325.0, 0.0, 0.0}, nxp, 0.25},   // 超音速 M=-2（β (0,1) 枝）
          {{0.9, 60.0, -25.0, 12.0, 80000.0, 0.0, 0.0}, n_tilt, 0.37},        // 3 次元・斜め面・亜音速（全成分実行）
      };
      double max_rel = 0.0;
      for (const UniCase& uc : ucases) {
        const Conservative q = gas.to_conservative(uc.w);
        const Primitive w = gas.to_primitive(q);  // kernel が見る往復後値
        const double avec[3] = {uc.n[0] * uc.area, uc.n[1] * uc.area, uc.n[2] * uc.area};
        const Flux5 fp = physical_inviscid_flux(q, w, avec);
        const Flux5 fluxes[2] = {shus.evaluate_single(gas, q, q, uc.n, uc.area),
                                 slau.evaluate_single(gas, q, q, uc.n, uc.area)};
        const double scale[5] = {std::fmax(1.0, std::fabs(fp.mass)), std::fmax(1.0, std::fabs(fp.mx)),
                                 std::fmax(1.0, std::fabs(fp.my)), std::fmax(1.0, std::fabs(fp.mz)),
                                 std::fmax(1.0, std::fabs(fp.energy))};
        for (const Flux5& f : fluxes) {
          const double d[5] = {std::fabs(f.mass - fp.mass), std::fabs(f.mx - fp.mx),
                               std::fabs(f.my - fp.my), std::fabs(f.mz - fp.mz),
                               std::fabs(f.energy - fp.energy)};
          for (int i = 0; i < 5; ++i) {
            GATE_CHECK(d[i] <= 1e-13 * scale[i]);
            max_rel = std::fmax(max_rel, d[i] / scale[i]);
          }
        }
      }
      std::cout << "s2_s3_euler_gate (mutual consistency (i) uniform == physical flux): max rel.err="
                << max_rel << " (6 case x 2 flux x 5 comp / tol 1e-13)\n";
    }

    // (8) 超音速極限: M̄>1 → max(1−σM̄²,0)=0 厳密 → 質量・エネルギー流束が Kp=0（AUSM+ 極限）とビット一致
    {
      const Primitive wl{1.0, 2.5, 0.0, 0.0, 1.0 / 1.4, 0.0, 0.0};  // 局所音速 a=1、M_L=2.5
      const Primitive wr{0.8, 1.8, 0.0, 0.0, 0.8 / 1.4, 0.0, 0.0};  // M_R=1.8 → M̄>1
      const Conservative ql = gas.to_conservative(wl);
      const Conservative qr = gas.to_conservative(wr);
      const AusmFlux ausm_pure{AusmParams{.Kp = 0.0}};
      const Flux5 f_up = ausm.evaluate_single(gas, ql, qr, nxp, 1.0);
      const Flux5 f_ausmp = ausm_pure.evaluate_single(gas, ql, qr, nxp, 1.0);
      GATE_CHECK(f_up.mass == f_ausmp.mass);
      GATE_CHECK(f_up.energy == f_ausmp.energy);
      GATE_CHECK(f_up.mass > 0.0);
    }

    // (SHUS 8a) 超音速 β± 厳密切替: 同一方向超音速で (β⁺,β⁻) が厳密 (1,0)/(0,1)（論文 Eq. 4.15/4.16・
    // spec Gate 8）→ 面圧は完全風上 p_L / p_R と 1e-14（area=1 の mx 差 = 面圧差）。
    // 注（Task 1 Step 5 の読み方）: 計画文の「M+=1.5, M−=−1.5」は混合符号（interpenetrating
    // 超音速・界面から両側が離れる）であり、その場合 Eq. 4.15+4.16 は β⁺(1.5)=1 かつ β⁻(−1.5)=1 →
    // p^{1/2}=p_L+p_R を与え「完全風上 p_L/pR のいずれか」成り立たない。よって spec Gate 8 の
    // (1,0)/(0,1) 定義どおり両状態同一方向の 2 ケースとして実装し、混合符号ケースは第 3 ケースとして
    // 論文式の期待値 p_L+p_R で検査する（根拠: 論文 Eq. 4.13-4.16・博士論文 §4.1.2）。
    {
      const double rl = 1.225, rr = 0.8, pl = 101325.0, pr = 70000.0;
      // gate 側 cbar は kernel と同一順序の式（ビット一致再現のため）
      const double cbar = std::sqrt(gas.gamma() * (pl + pr) / (rl + rr));
      const double gm = gas.gamma();
      const double rhobar = 0.5 * (rl + rr);

      // 質量流束の期待値（kernel の Eq. 4.17 写しを同一順序で再現）
      auto m_expected = [&](double vl, double vr) {
        const double vbar = 0.5 * (vl + vr);
        const double mbar = vbar / cbar;
        return 0.5 * (rl * vl + rr * vr) - std::fabs(vbar) * (rr - rl) -
               0.5 * (std::fabs(mbar + 1.0) - std::fabs(mbar - 1.0)) * rhobar * (vr - vl) -
               0.5 * (std::fabs(mbar + 1.0) + std::fabs(mbar - 1.0) - 2.0 * std::fabs(mbar)) *
                   (pr - pl) / cbar;
      };

      double max_err_closed = 0.0, max_err_cross = 0.0;
      for (double sgn : {1.0, -1.0}) {
        const double v = sgn * 1.5 * cbar;  // M⁺ = M⁻ = ±1.5（同一方向超音速）
        const Primitive wl{rl, v, 0.0, 0.0, pl, 0.0, 0.0};
        const Primitive wr{rr, v, 0.0, 0.0, pr, 0.0, 0.0};
        const Conservative ql = gas.to_conservative(wl);
        const Conservative qr = gas.to_conservative(wr);
        const Flux5 f = shus.evaluate_single(gas, ql, qr, nxp, 1.0);
        const double m_exp = m_expected(v, v);
        // m_closed は kernel の abs 式（Eq. 4.17 の m_expected 逐語写し）に依存しない独立閉形式。
        // Eq. 4.17 の超音速極限（|M̄|>1 で Δp 係数 ½(|M̄+1|+|M̄−1|−2|M̄|)=0・
        // ΔV 係数 ½(|M̄+1|−|M̄−1|)→sgn(V̄) で本入力は ΔV=0・V̄=v）から導出:
        //   m = ½(ρ_L+ρ_R)v − |v|(ρ_R−ρ_L)
        const double m_closed = 0.5 * (rl + rr) * v - std::fabs(v) * (rr - rl);
        GATE_CHECK(std::fabs(f.mass - m_closed) <= 1e-13 * std::fabs(m_closed));
        // 逐語複製版（kernel 式写し）との突合: 一致しなければ転記共倒れ以外の誤りを検出
        GATE_CHECK(std::fabs(m_closed - m_exp) <= 1e-13 * std::fabs(m_exp));
        max_err_closed = std::fmax(max_err_closed, std::fabs(f.mass - m_closed) / std::fabs(m_closed));
        max_err_cross = std::fmax(max_err_cross, std::fabs(m_closed - m_exp) / std::fabs(m_exp));
        const double u_up = v;  // 両状態同一速度のため風上選択に関係なく u_up = v
        const double h_up = (m_exp > 0.0)              // 風上側の全エンタルピ（v2 = v²）
                                ? 0.5 * v * v + gm / ((gm - 1.0) * rl) * pl
                                : 0.5 * v * v + gm / ((gm - 1.0) * rr) * pr;
        const double p_face_exp = (sgn > 0.0) ? pl : pr;  // (β⁺,β⁻) = sgn>0: (1,0) / sgn<0: (0,1)
        GATE_CHECK(sgn > 0.0 ? m_exp > 0.0 : m_exp < 0.0);
        GATE_CHECK(std::fabs(f.mass - m_exp) <= 1e-14 * std::fabs(m_exp));
        // mx = mass·u_up + p^{1/2}·S（S=1）→ 面圧選択の誤差 ≤ 1e-14・p_L
        GATE_CHECK(std::fabs(f.mx - (m_exp * u_up + p_face_exp)) <= 1e-14 * pl);
        GATE_CHECK(std::fabs(f.energy - m_exp * h_up) <= 1e-14 * std::fabs(m_exp * h_up));
        GATE_CHECK(f.my == 0.0 && f.mz == 0.0);
      }
      std::cout << "s2_s3_euler_gate (ShusFlux 8a independent closed-form m): max rel.err "
                   "kernel-vs-closed=" << max_err_closed
                << " closed-vs-verbatim=" << max_err_cross << " (tol 1e-13)\n";

      // 混合符号（M⁺=1.5・M⁻=−1.5 の互い違い超音速）: β⁺=β⁻=1 → p^{1/2}=p_L+p_R（Eq. 4.15/4.16 の逐語解）
      {
        const double vl = 1.5 * cbar, vr = -1.5 * cbar;
        const Primitive wl{rl, vl, 0.0, 0.0, pl, 0.0, 0.0};
        const Primitive wr{rr, vr, 0.0, 0.0, pr, 0.0, 0.0};
        const Conservative ql = gas.to_conservative(wl);
        const Conservative qr = gas.to_conservative(wr);
        const Flux5 f = shus.evaluate_single(gas, ql, qr, nxp, 1.0);
        const double m_exp = m_expected(vl, vr);
        const double u_up = (m_exp > 0.0) ? vl : vr;
        const double h_up = (m_exp > 0.0)
                                ? 0.5 * vl * vl + gm / ((gm - 1.0) * rl) * pl
                                : 0.5 * vr * vr + gm / ((gm - 1.0) * rr) * pr;
        GATE_CHECK(std::fabs(f.mass - m_exp) <= 1e-14 * std::fabs(m_exp));
        GATE_CHECK(std::fabs(f.mx - (m_exp * u_up + (pl + pr))) <= 1e-14 * pl);
        GATE_CHECK(std::fabs(f.energy - m_exp * h_up) <= 1e-14 * std::fabs(m_exp * h_up));
        std::cout << "s2_s3_euler_gate (ShusFlux supersonic beta switch): m(M±=+1.5)="
                  << m_expected(1.5 * cbar, 1.5 * cbar) << " m(M±=-1.5)="
                  << m_expected(-1.5 * cbar, -1.5 * cbar) << " m(mixed)=" << m_exp << "\n";
      }
    }

    // (SHUS 8b) 音速跨ぎ連続: M̄=0.99/1.00/1.01（Δρ・Δvn・Δp とも非ゼロの状態で界面平均を走査）。
    //      質量流束が有限で隣接差が O(ΔM)（|∂m/∂M̄| 上界 × ΔM・M̄=1 で |M̄±1| 形の係数に跳躍がないこと）。
    //      境界で ΔV 係数 → M̄、Δp 係数 → 1−|M̄| → 超音速側 0（Eq. 4.17・いずれも連続）。
    {
      const double rl = 1.0, rr = 1.05, pl = 1.0, pr = 1.1;  // 無次元系（AUSM (8) の前例踏襲）
      const double cbar = std::sqrt(gas.gamma() * (pl + pr) / (rl + rr));  // kernel と同一式
      const double delta = 0.02;  // vn = V̄ ∓ delta（Δvn ≠ 0 で跨ぎ項を実効化）
      const double targets[3] = {0.99, 1.00, 1.01};
      double m_run[3] = {0.0, 0.0, 0.0};
      for (int i = 0; i < 3; ++i) {
        const double vm = targets[i] * cbar;
        const Primitive wl{rl, vm - delta, 0.0, 0.0, pl, 0.0, 0.0};
        const Primitive wr{rr, vm + delta, 0.0, 0.0, pr, 0.0, 0.0};
        const Conservative ql = gas.to_conservative(wl);
        const Conservative qr = gas.to_conservative(wr);
        const Flux5 f = shus.evaluate_single(gas, ql, qr, nxp, 1.0);
        m_run[i] = f.mass;
        GATE_CHECK(std::isfinite(f.mass) && std::isfinite(f.mx) && std::isfinite(f.my) &&
                   std::isfinite(f.mz) && std::isfinite(f.energy));
      }
      const double d1 = m_run[1] - m_run[0], d2 = m_run[2] - m_run[1];
      // |∂m/∂M̄| の上界: 主項 ρ̄c̄ + Δρ 項 c̄ + Δvn 項 ρ̄ + Δp 項 |Δp|/(c̄・ΔM 係数)
      const double rhobar = 0.5 * (rl + rr);
      const double grad = rhobar * cbar + cbar * std::fabs(rr - rl) +
                          rhobar * std::fabs(2.0 * delta) + std::fabs(pr - pl) / cbar;
      std::cout << "s2_s3_euler_gate (ShusFlux sonic crossing Mbar=0.99/1.00/1.01): m="
                << m_run[0] << ", " << m_run[1] << ", " << m_run[2]
                << " diff=" << d1 << ", " << d2 << " bound=" << 1.2 * 0.01 * grad << "\n";
      GATE_CHECK(std::fabs(d1) <= 1.2 * 0.01 * grad);
      GATE_CHECK(std::fabs(d2) <= 1.2 * 0.01 * grad);
    }

    // ==== SLAU 節（Task 3・spec Gate 8「M̄o≥1 で χ 厳密 0」/ Gate 10「補正項ゼロ」/ β± 2 実装式一致）====
    // 注: kernel（evaluate_single 内）が見る原始変数は qL/qR = to_conservative(w) →
    // to_primitive の往復後値（γ−1=0.4 が非厳密な 2 進数なので p に ~ulp(p) の往復丸みに乗る）。
    // ゲート側 replica は**同一の往復後値**を参照し、kernel と式順まで揃えて丸みを一致させる
    // （1e-16 水準のビット級判定は往復ノイズを差し引いてからでないと成立しないため）。

    // (SLAU 3) 静止接触（spec Gate 3a/3b・Task 4 追加・SHUS (2d) 相当の閉形式比較）:
    //      v=0・pR>pL・ρL≠ρR → M̄o = min(1, 0/aF) = 0・χ = (1−0)² = 1.0 厳密 →
    //      mdot = −½(χ/aF)(pR−pL)·S = −(pR−pL)/(2aF)·S（1e-12・符号は高圧→低圧）。
    //      2026-11-21 B案人間承認により期待値を開発者式係数 χ/2aF へ切替（spec 同時改訂）。
    //      面圧 = (pL+pR)/2・ビット級: 第 2 項 ½(β⁺(0)−β⁻(0))(pL−pR) = 0 厳密、第 3 項は
    //      (1−χ) = (1−1) = 0 厳密で補正項ゼロ経由 → 第 1 項 ½(pL+pR) に一致（spec Gate 3a）。
    //      入力値は SHUS (2d) と同一（wl/wr ミラー）だが、SLAU の aF=½(cL+cR) は SHUS の
    //      c̄=√(γ(pL+pR)/(ρL+ρR)) と定義が異なり質量流束の数値は約 4% ずれる
    //      （両流束の本質的な数値差・バグではない。突合対象は各自の閉形式との一致）。
    //      replica は kernel（slau_flux.cpp の slau_kernel と同一式順）の往復後値（(SLAU 8) と同一の流儀）。
    {
      const Primitive wl{0.125, 0.0, 0.0, 0.0, 0.1, 0.0, 0.0};
      const Primitive wr{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0};  // pR > pL・ρL ≠ ρR・v=0
      const Conservative ql = gas.to_conservative(wl);
      const Conservative qr = gas.to_conservative(wr);
      const Flux5 f = slau.evaluate_single(gas, ql, qr, nxp, 1.0);
      const Primitive kl = gas.to_primitive(ql);
      const Primitive kr = gas.to_primitive(qr);

      const double cL = std::sqrt(gas.gamma() * kl.p / kl.rho);
      const double cR = std::sqrt(gas.gamma() * kr.p / kr.rho);
      const double aF = 0.5 * (cL + cR);
      const double Mo = 0.0;  // 全速度 rms = 0 → min(1, 0) 厳密
      const double chi = (1.0 - Mo) * (1.0 - Mo);
      // f_rho = −max(min(0,0),−1)·min(max(0,0),1) = −0・VnMag = 0 → V̂_L = V̂_R = 0
      const double VnMag = (kl.rho * 0.0 + kr.rho * 0.0) / (kl.rho + kr.rho);
      const double m_exp =
          0.5 * (kl.rho * (0.0 + VnMag) + kr.rho * (0.0 - VnMag)) -
          0.5 * (chi / aF) * (kr.p - kl.p);
      GATE_CHECK(chi == 1.0);   // 前提: 静止で χ 厳密 1（Δp 散逸項がフル係数で効く条件）
      GATE_CHECK(f.mass < 0.0);  // pR > pL → −n 方向（高圧→低圧）
      GATE_CHECK(std::fabs(f.mass - m_exp) <= 1e-12 * std::fabs(m_exp));
      GATE_CHECK(std::fabs(f.mx - 0.5 * (kl.p + kr.p)) <= 1e-12);  // area=1・u_up=0 → mx = 面圧
      std::cout << "s2_s3_euler_gate (SlauFlux stationary contact): m=" << f.mass
                << " m_exp=" << m_exp << " p_face=" << f.mx
                << " p_exp=" << 0.5 * (kl.p + kr.p) << "\n";
    }

    // (SLAU 8) χ 極限: 局所**全速度** rms が音速以上なら M̄o=min(1,·) が厳密 1 に張り
    // χ=(1−1)²=0.0 厳密（SU2 L748-749）。mdot の Δp 散逸項 ½(χ/aF)(p_R−p_L) は機械ゼロの
    // 乗算で消える。ゲート側 replica（kernel と同一順序・SU2 L742-760）の移流部 m_adv から
    // χ を復元し 1e-16 を要求（brief Step 4(a)）。|Δp|=1.3986 を大きく取るのは復元式の
    // mdot 丸みノイズ（≈ulp・aF/|Δp|）が許容内に収まるため。
    {
      const Primitive wl{1.0, 2.0, 0.0, 0.0, 1.4, 0.0, 0.0};     // c_L = sqrt(γp/ρ) ≈ 1.4
      const Primitive wr{0.8, 1.6, 0.0, 0.0, 0.0014, 0.0, 0.0};  // 同方向超音速・Δp≠0
      const Conservative ql = gas.to_conservative(wl);
      const Conservative qr = gas.to_conservative(wr);
      const Flux5 f = slau.evaluate_single(gas, ql, qr, nxp, 1.0);
      const Primitive kl = gas.to_primitive(ql);  // kernel が見る往復後値
      const Primitive kr = gas.to_primitive(qr);

      const double cL = std::sqrt(gas.gamma() * kl.p / kl.rho);
      const double cR = std::sqrt(gas.gamma() * kr.p / kr.rho);
      const double aF = 0.5 * (cL + cR);
      const double mL = kl.u / aF;
      const double mR = kr.u / aF;
      const double rms = std::sqrt(0.5 * (kl.u * kl.u + kr.u * kr.u));
      const double Mo = std::min(1.0, rms / aF);
      const double chi_hand = (1.0 - Mo) * (1.0 - Mo);
      const double f_rho = -std::max(std::min(mL, 0.0), -1.0) * std::min(std::max(mR, 0.0), 1.0);
      const double VnMag = (kl.rho * std::fabs(kl.u) + kr.rho * std::fabs(kr.u)) / (kl.rho + kr.rho);
      const double VnL_h = (1.0 - f_rho) * VnMag + f_rho * std::fabs(kl.u);
      const double VnR_h = (1.0 - f_rho) * VnMag + f_rho * std::fabs(kr.u);
      const double m_adv = 0.5 * (kl.rho * (kl.u + VnL_h) + kr.rho * (kr.u - VnR_h));  // Δp 項なし
      // nxp=(1,0,0) なので kernel の内積 vn・v2 は浮動小数で kl.u・kl.u² と厳密一致
      // （×1.0・+0.0・平方和で丸み発生ゼロ）。よって replica は u・u² を直接使う。

      GATE_CHECK(rms >= aF);        // 前提: 局所全速度 ≥ aF（M̄o=1 に張る入力）
      GATE_CHECK(chi_hand == 0.0);  // spec Gate 8: M̄o≥1 で χ 厳密 0
      // mdot − m_adv = −½(χ/aF)(p_R−p_L) → χ 復元（B案係数 χ/2aF に伴い復元に 2 を掛ける）。
      // Δp 項が残存（χ がゼロ化していない）していれば
      // χ_hand に近い値が返る構成で、0 が返ること＝項が機械ゼロで消えている証明になる
      // （項自体の存在は下記の対比で担保）。
      const double chi_rec = 2.0 * (m_adv - f.mass) * aF / (kr.p - kl.p);
      std::cout << "s2_s3_euler_gate (SlauFlux chi limit): chi_hand=" << chi_hand
                << " chi_recovered=" << chi_rec << " m=" << f.mass << "\n";
      GATE_CHECK(std::fabs(chi_rec) <= 1e-16);

      // 対比（項の存在証明・空振り防止）: 同一入力の亜音速版では χ≈0.56>0 で
      // Δp 散逸項が核に存在し、手算 χ 付き閉形式と 1e-14 で一致することを見る。
      const Primitive wl2{1.0, 0.2, 0.0, 0.0, 1.4, 0.0, 0.0};
      const Primitive wr2{0.8, 0.16, 0.0, 0.0, 0.0014, 0.0, 0.0};
      const Conservative ql2 = gas.to_conservative(wl2);
      const Conservative qr2 = gas.to_conservative(wr2);
      const Flux5 f2 = slau.evaluate_single(gas, ql2, qr2, nxp, 1.0);
      const Primitive kl2 = gas.to_primitive(ql2);
      const Primitive kr2 = gas.to_primitive(qr2);
      const double mL2 = kl2.u / aF;  // aF は (ρ,p) のみ依存で往復後値も同一 → 流用可
      const double mR2 = kr2.u / aF;
      const double Mo2 = std::min(1.0, std::sqrt(0.5 * (kl2.u * kl2.u + kr2.u * kr2.u)) / aF);
      const double chi2 = (1.0 - Mo2) * (1.0 - Mo2);
      const double f_rho2 = -std::max(std::min(mL2, 0.0), -1.0) * std::min(std::max(mR2, 0.0), 1.0);
      const double VnMag2 = (kl2.rho * std::fabs(kl2.u) + kr2.rho * std::fabs(kr2.u)) / (kl2.rho + kr2.rho);
      const double m_exp2 =
          0.5 * (kl2.rho * (kl2.u + VnMag2) + kr2.rho * (kr2.u - VnMag2)) -
          0.5 * (chi2 / aF) * (kr2.p - kl2.p);  // f_rho2=−0（左右正）→ V̂_L=V̂_R=VnMag2
      GATE_CHECK(f_rho2 == 0.0 && chi2 > 0.0);
      GATE_CHECK(std::fabs(f2.mass - m_exp2) <= 1e-14 * std::fabs(m_exp2));
      std::cout << "s2_s3_euler_gate (SlauFlux chi>0 counterpart): chi=" << chi2
                << " m=" << f2.mass << " m_exp=" << m_exp2 << "\n";
    }

    // (SLAU 10) 補正項ゼロ: 完全静止一様（v=0・Δp=0）は χ=(1−0)²=1.0・
    // β⁺(0)+β⁻(0)−1 = 0.5+0.5−1.0 = 0.0 が**厳密**成立（β±(0)=½・SU2 L766-772）し、
    // 面圧の 2・3 項目が機械ゼロ → 面圧 == (pL+pR)/2 == p、質量流束厳密 0.0。
    // 演算はべき乗 2 のみ（½・同値和）なので、p の往復丸みを含めても kernel の見る p と
    // ビット級一致を要求して成立する（Task 3 実測）。
    // 滑らか一様亜音速（v≠0・χ≈0.83≠1）では補正項 (1−χ)(β⁺(m)+β⁻(m)−1)·p は
    // 恒等式 β⁺(m)+β⁻(m)≡1（多項式の展開で定数 1・SLAU が自由流保存する理由そのもの）で
    // 丸みノイズのみ → 面圧差を 1e-13（p 相対）で検査。ゲート側に β 関数は複製しない
    // （コントローラー裁定: 第 3 の複製を避け、面圧の閉形式比較を通じた間接確認の形を採る）。
    {
      const Conservative q0 = gas.to_conservative(Primitive{1.225, 0.0, 0.0, 0.0, 101325.0, 0.0, 0.0});
      const Primitive k0 = gas.to_primitive(q0);  // p は往復で ~ulp(101325) を伴う → 同値と比較
      const Flux5 f = slau.evaluate_single(gas, q0, q0, nxp, 1.0);
      GATE_CHECK(f.mass == 0.0);
      GATE_CHECK(f.mx == k0.p);  // 面圧 = (pL+pR)/2・運動量流束 = p・S（S=1）のビット一致
      GATE_CHECK(f.energy == 0.0 && f.my == 0.0 && f.mz == 0.0);

      const Primitive wu{1.225, 30.0, 0.0, 0.0, 101325.0, 0.0, 0.0};
      const Conservative qu = gas.to_conservative(wu);
      const Primitive ku = gas.to_primitive(qu);
      const Flux5 fu = slau.evaluate_single(gas, qu, qu, nxp, 1.0);
      const double m_exp = ku.rho * ku.u;  // f_rho=0・V̂=|Vn| → ½ρ[(v+|v|)+(v−|v|)] = ρv
      GATE_CHECK(std::fabs(fu.mass - m_exp) <= 1e-13 * m_exp);
      const double p_face = fu.mx - fu.mass * ku.u;  // u_up=ku.u・area=1 → 面圧抽出
      std::cout << "s2_s3_euler_gate (SlauFlux uniform subsonic correction term): m="
                << fu.mass << " p_face-p=" << (p_face - ku.p) << "\n";
      GATE_CHECK(std::fabs(p_face - ku.p) <= 1e-13 * ku.p);
    }

    // (SLAU/c) β± の 2 実装式一致（brief Step 4(c)・間接確認形を採択。第 3 の関数複製はしない）:
    // β が既知値になる 4 点で、独立 2 カーネル（SlauFlux / ShusFlux）の面圧が
    // 同一入力・同一期待値と一致することを見る。
    //   静止（m=0）: (β⁺,β⁻)=(½,½) → 面圧=(pL+pR)/2（SHUS 側は (2d) で単独検査済み・ここでは突合）
    //   同一方向超音速: (1,0)/(0,1) → 面圧 = pL/pR の完全風上（SHUS 8a と同一入力・規格化）
    //   混合符号（互い違い超音速）: (1,1) → 面圧 = pL+pR（SHUS 8a 第 3 ケースと同値）
    // SLAU 側は超音速で χ=0 厳密（全速度 ≥ 法線超音速 ≥ aF）なので第 3 項は
    // (1−0)(β⁺+β⁻−1)·½(pL+pR) = 0.0 厳密（β 和が 1）と閉形式が張る。β 多項式分岐（|m|<1）は
    // 上記の静止一様亜音速検査（SLAU 10）で恒等式 β⁺+β⁻≡1 の成立として実走確認している
    //（Task 4 で同じ多項式分岐を m=±0.2〜±0.95 の 8 点へ拡張 — 下記の拡張節を参照）。
    {
      const double rl = 1.225, rr = 0.8, pl = 101325.0, pr = 70000.0;
      const double cbar = std::sqrt(gas.gamma() * (pl + pr) / (rl + rr));  // SHUS 8a と同一規格化
      // 面圧抽出: mx = mass・u_up + p_face・S（S=1）。u_up は kernel と同じ sign(mass) 風上・
      // kernel が風上選択に使う往復後速度を渡す。
      auto p_face_of = [](const Flux5& f, double ul, double ur) {
        const double u_up = (f.mass > 0.0) ? ul : ur;
        return f.mx - f.mass * u_up;
      };
      struct Case { double vl; double vr; double p_exp; };
      const double v_sup = 1.5 * cbar;
      const Case cases[4] = {
          {0.0, 0.0, 0.5 * (pl + pr)},  // 静止接触 β±(0)=½
          {v_sup, v_sup, pl},           // β 完全風上 (1,0)
          {-v_sup, -v_sup, pr},         // β 完全風上 (0,1)
          {v_sup, -v_sup, pl + pr},     // 混合符号 (1,1)
      };
      for (const Case& c : cases) {
        const Primitive wl{rl, c.vl, 0.0, 0.0, pl, 0.0, 0.0};
        const Primitive wr{rr, c.vr, 0.0, 0.0, pr, 0.0, 0.0};
        const Conservative ql = gas.to_conservative(wl);
        const Conservative qr = gas.to_conservative(wr);
        const Primitive kl = gas.to_primitive(ql);
        const Primitive kr = gas.to_primitive(qr);
        const double p_su = p_face_of(slau.evaluate_single(gas, ql, qr, nxp, 1.0), kl.u, kr.u);
        const double p_sh = p_face_of(shus.evaluate_single(gas, ql, qr, nxp, 1.0), kl.u, kr.u);
        std::cout << "s2_s3_euler_gate (SlauFlux/ShusFlux beta cross): vl/vr=" << c.vl << "/"
                  << c.vr << " p_slau=" << p_su << " p_shus=" << p_sh << " p_exp=" << c.p_exp << "\n";
        GATE_CHECK(std::fabs(p_su - c.p_exp) <= 1e-14 * pl);
        GATE_CHECK(std::fabs(p_sh - c.p_exp) <= 1e-14 * pl);
      }

      // —— β 多項式分岐カバレッジ拡張（Task 4・レビュー Minor 対応）——
      // 上の 4 点は m=0 と超音速分岐（|m|≥1）のみで、|m|<1 の多項式分岐を面圧検査として
      // 通す点は SLAU 10 の 1 点（m≈0.088）だけだった。ここに m ∈ {−0.95, −0.8, −0.4,
      // −0.2, 0.2, 0.4, 0.6, 0.95} の 8 点を追加し、多項式分岐の面圧カバレッジを計 9 点
      // 以上へ拡張する
      // （手算 p_exp との 1e-12 一致という上の 4 点と同じパターンを踏襲）。
      // 入力の作り方: 一様媒体（ρL=ρR・pL=pR・vL=vR=m·c）にすると SHUS の
      // c̄ = √(γ(p+p)/(ρ+ρ)) と SLAU の aF = ½(c+c) がビット一致（×2・÷2 は 2 冪の厳密
      // スケーリングで丸み操作と可換）→ 同一 m を**両 kernel で同時実現**できる
      //（下に cbar_u == aF_u の実断言を置く。合わせている量は ρ・p・vn。
      // pL≠pR では c̄ ≠ aF なので同一 m は実現不可 → 下記の 2 流束突合側で扱う）。
      // β 関数はゲート側に複製しない（第 3 の実装を作らない方針は不変・手算 p_exp は
      // 多項式の展開で確認できる恒等式のみを使う）:
      //   SHUS p^{1/2} = (β⁺(m)+β⁻(m))·p = p   （β⁺+β⁻≡1）
      //   SLAU p_face  = p + (1−χ)(β⁺+β⁻−1)·p = p（χ=(1−|m|)²∈(0,1) → 第 3 項は
      //       恒等式でゼロ。多項式分岐は kernel 内部で実際に実行される）
      // p 一様では β⁺/β⁻ の個々の取り分けの誤差は検出できない（和にのみ感度）→
      // その穴は下の pL≠pR 2 流束突合で塞ぐ。
      {
        const double rl_u = 1.225, pl_u = 101325.0;
        const Primitive wk{rl_u, 0.0, 0.0, 0.0, pl_u, 0.0, 0.0};
        const Conservative qk = gas.to_conservative(wk);
        const Primitive k0 = gas.to_primitive(qk);  // 往復後値（kernel が見る値）
        const double cbar_u = std::sqrt(gas.gamma() * (k0.p + k0.p) / (k0.rho + k0.rho));  // SHUS kernel 同式順
        const double c_one = std::sqrt(gas.gamma() * k0.p / k0.rho);
        const double aF_u = 0.5 * (c_one + c_one);  // SLAU kernel 同式順
        GATE_CHECK(cbar_u == aF_u);  // 一様媒体でビット一致 →「両 kernel 同一 m」の根拠
        const double m_targets[8] = {-0.95, -0.8, -0.4, -0.2, 0.2, 0.4, 0.6, 0.95};
        for (const double mt : m_targets) {
          const Primitive wu{rl_u, mt * cbar_u, 0.0, 0.0, pl_u, 0.0, 0.0};
          const Conservative q = gas.to_conservative(wu);
          const Primitive k = gas.to_primitive(q);
          const double m_sh = k.u / cbar_u;  // SHUS のマッハ定義 vn±/c̄
          const double m_sl = k.u / aF_u;    // SLAU のマッハ定義 vn±/aF
          GATE_CHECK(std::fabs(m_sh - mt) <= 1e-12 && std::fabs(m_sl - mt) <= 1e-12);
          GATE_CHECK(std::fabs(m_sh) < 1.0 && std::fabs(m_sl) < 1.0);  // 多項式分岐着地
          const Flux5 f_su = slau.evaluate_single(gas, q, q, nxp, 1.0);
          const Flux5 f_sh = shus.evaluate_single(gas, q, q, nxp, 1.0);
          const double p_su = p_face_of(f_su, k.u, k.u);
          const double p_sh = p_face_of(f_sh, k.u, k.u);
          const double p_exp = k.p;  // 一様 p の閉形式（上の導出）
          std::cout << "s2_s3_euler_gate (beta cross poly branch, uniform p): m=" << mt
                    << " p_slau=" << p_su << " p_shus=" << p_sh << " p_exp=" << p_exp << "\n";
          GATE_CHECK(std::fabs(p_su - p_exp) <= 1e-12 * p_exp);
          GATE_CHECK(std::fabs(p_sh - p_exp) <= 1e-12 * p_exp);
        }

        // 同 m が同時実現できない入力での 2 流束面圧突合（pL≠pR・一様 ρ・vL=vR=m·c̄）。
        // 合わせている量は ρ と vn（同一速度・vL=vR なので kernel 内も mL=mR）。
        // c̄ ≠ aF で両 kernel のマッハは Δm = |v|·|1/c̄ − 1/aF|（この入力で ≲8e-3）だけ
        // ずれるが、各 kernel の面圧は**自分のマッハ定義の元で**閉形式に書ける
        //（Task 4 レビュー Important 対応で各点の 1e-12 閉形式 p_exp 断言を主検査化）。
        // 多項式分岐 |m|<1 で展開により厳密に
        //   β⁺(m) + β⁻(m) ≡ 1，  β⁺(m) − β⁻(m) = (3m − m³)/2
        //（β± = ½ ± (3m−m³)/4）が成立するため、β をゲート側で評価せずに期待面圧が
        // m の多項式で手算できる（この検査は各 kernel の多項式係数が展開恒等式を
        // 満たすこと自体を 1e-12 で検証する。第 3 の β 実装は作っていない）:
        //   SHUS: p_half = β⁺(m)pL + β⁻(m)pR = p̄ + ¼(3m−m³)·Δp      （m = vn/c̄）
        //   SLAU: p_face = p̄ + ½(β⁺−β⁻)Δp + (1−χ)(β⁺+β⁻−1)·p̄
        //       の第 3 項は恒等式で消滅 → 同じ形（m = vn/aF 版）。
        // 丸み要因（β⁺+β⁻ の浮動小数厳密一致ではないこと ~1e-16・p_face 抽出の
        // ulp(m·u)~5e-11）を含めても p̄ 相対で ~1e-15 ≪ 許容 1e-12。
        // 主検査の下に、2 流束間の実測差をマッハ差の Lipschitz 上界で押す追加 bounds を
        // 維持する: |p_shus − p_slau| ≤ sup|dβ⁺/dm|·Δm·|pL−pR| + 丸み、
        // sup|dβ⁺/dm| = ¾(1−m²) ≤ ¾（|m|<1 区間・両側 m は ±0.96 以内）。
        const double pr_u = 70000.0;
        double max_rel_pexp = 0.0;
        for (const double mt : m_targets) {
          const double cbar_raw = std::sqrt(gas.gamma() * (pl_u + pr_u) / (rl_u + rl_u));
          const Primitive wl2{rl_u, mt * cbar_raw, 0.0, 0.0, pl_u, 0.0, 0.0};
          const Primitive wr2{rl_u, mt * cbar_raw, 0.0, 0.0, pr_u, 0.0, 0.0};
          const Conservative ql2 = gas.to_conservative(wl2);
          const Conservative qr2 = gas.to_conservative(wr2);
          const Primitive kl2 = gas.to_primitive(ql2);
          const Primitive kr2 = gas.to_primitive(qr2);
          const double cbar_rt = std::sqrt(gas.gamma() * (kl2.p + kr2.p) / (kl2.rho + kr2.rho));
          const double aF_rt = 0.5 * (std::sqrt(gas.gamma() * kl2.p / kl2.rho) +
                                      std::sqrt(gas.gamma() * kr2.p / kr2.rho));
          const double m_sh = kl2.u / cbar_rt;  // kernel と同一値（nxp で vn=u・ビット一致）
          const double m_sl = kr2.u / aF_rt;
          GATE_CHECK(std::fmax(std::fabs(m_sh), std::fabs(m_sl)) < 1.0);  // 多項式分岐の保証
          const double p_su = p_face_of(slau.evaluate_single(gas, ql2, qr2, nxp, 1.0), kl2.u, kr2.u);
          const double p_sh = p_face_of(shus.evaluate_single(gas, ql2, qr2, nxp, 1.0), kl2.u, kr2.u);
          const double pbar = 0.5 * (kl2.p + kr2.p);
          const double dp = kl2.p - kr2.p;
          const double p_exp_sh = pbar + 0.25 * (3.0 * m_sh - m_sh * m_sh * m_sh) * dp;
          const double p_exp_su = pbar + 0.25 * (3.0 * m_sl - m_sl * m_sl * m_sl) * dp;
          std::cout << "s2_s3_euler_gate (beta cross poly branch, 2-flux cross pL!=pR): m="
                    << mt << " p_slau=" << p_su << " p_exp_su=" << p_exp_su
                    << " p_shus=" << p_sh << " p_exp_sh=" << p_exp_sh
                    << " diff=" << p_sh - p_su << "\n";
          // 主検査: 各 kernel の面圧を、自分のマッハ定義で手算した閉形式 p_exp と 1e-12 突合
          GATE_CHECK(std::fabs(p_sh - p_exp_sh) <= 1e-12 * pbar);
          GATE_CHECK(std::fabs(p_su - p_exp_su) <= 1e-12 * pbar);
          max_rel_pexp = std::fmax(max_rel_pexp, std::fmax(std::fabs(p_sh - p_exp_sh),
                                                           std::fabs(p_su - p_exp_su)) / pbar);
          // 追加 bounds: 2 流束差はマッハ差の寄与のみ（β 係数誤差は上の主検査で別途検出）
          const double dm = std::fabs(kl2.u) * std::fabs(1.0 / cbar_rt - 1.0 / aF_rt);
          const double tol = 1.2 * 0.75 * dm * std::fabs(pl_u - pr_u) + 1e-13 * pl_u;
          GATE_CHECK(std::fabs(p_sh - p_su) <= tol);
        }
        std::cout << "s2_s3_euler_gate (beta cross poly branch, 2-flux p_exp closed-form):"
                  << " max rel.err vs p_exp (pbar scale) = " << max_rel_pexp
                  << " (8 case x 2 flux / tol 1e-12)\n";
      }
    }

    // (5) Sod 型 Riemann 10 step: 質量・エネルギー相対保存 1e-13（§4 と同一ハーネスの AUSM ミラー。
    //     2026-11-20 Task 2: SHUS 走化。2026-11-20 Task 4: SLAU 走化。
    //     dt 包絡は AUSM の既定値（CFL 0.2・固定 dt なし）をそのまま使用）
    {
      for (int scheme : {0, 1, 2}) {
        std::unique_ptr<InviscidFlux> (*fact)();
        const char* sname;
        if (scheme == 0) {
          sname = "AusmFlux";
          fact = [] { return std::unique_ptr<InviscidFlux>(std::make_unique<AusmFlux>()); };
        } else if (scheme == 1) {
          sname = "ShusFlux";
          fact = [] { return std::unique_ptr<InviscidFlux>(std::make_unique<ShusFlux>()); };
        } else {
          sname = "SlauFlux";
          fact = [] { return std::unique_ptr<InviscidFlux>(std::make_unique<SlauFlux>()); };
        }
        StateField a_st(static_cast<std::size_t>(pbox.n_cells));
        for (long long c = 0; c < pbox.n_cells; ++c) {
          const double x = pbox.cell_centroid[3 * static_cast<std::size_t>(c)];
          const bool left = (x > 0.25 && x < 0.75);
          a_st[static_cast<std::size_t>(c)] = gas.to_conservative(
              Primitive{left ? 1.0 : 0.5, 35.0, 0.0, 0.0, left ? 100000.0 : 95000.0, 0.0, 0.0});
        }
        const Flux5 s_before = total_conserved(pbox, a_st);
        BoundarySet sbcs;
        sbcs.validate_against_mesh(pbox);
        EulerGateSystem ssys(
            std::make_unique<InviscidTerm>(
                std::make_unique<MusclReconstructor>(std::make_unique<VanAlbadaLimiter>(1.0), 1.0 / 3.0),
                std::unique_ptr<InviscidFlux>(fact())),
            std::move(sbcs), std::make_unique<UniformTimeTerm>(0.2));
        for (int step = 0; step < 10; ++step) {
          StepStatus st = rk2.step(pbox, gas, ssys, a_st, pws);
          GATE_CHECK(!st.aborted);
        }
        const Flux5 s_after = total_conserved(pbox, a_st);
        const double rel_m = std::fabs(s_after.mass - s_before.mass) / s_before.mass;
        const double rel_e = std::fabs(s_after.energy - s_before.energy) / s_before.energy;
        std::cout << "s2_s3_euler_gate (Sod 10-step conservation, " << sname
                  << "): rel.err mass=" << rel_m << " energy=" << rel_e << "\n";
        GATE_CHECK(rel_m < 1e-13);
        GATE_CHECK(rel_e < 1e-13);
      }
    }

    // (6) 滑らか M=0.1 波: 空間 2 次精度 p_obs >= 1.9（§4 と同一の加密ハーネス。
    //     2026-11-20 Task 2: SHUS 走化。2026-11-20 Task 4: SLAU 走化。
    //     dt は AUSM と同一（CFL 0.15・固定 dt 指定）で包絡変更なし）
    {
      auto l2_smooth_err = [&](int nx, std::unique_ptr<InviscidFlux> (*flux_fact)()) {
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
                std::unique_ptr<InviscidFlux>(flux_fact())),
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
      for (int scheme = 0; scheme < 3; ++scheme) {
        std::unique_ptr<InviscidFlux> (*fact)();
        const char* sname;
        if (scheme == 0) {
          sname = "AusmFlux";
          fact = [] { return std::unique_ptr<InviscidFlux>(std::make_unique<AusmFlux>()); };
        } else if (scheme == 1) {
          sname = "ShusFlux";
          fact = [] { return std::unique_ptr<InviscidFlux>(std::make_unique<ShusFlux>()); };
        } else {
          sname = "SlauFlux";
          fact = [] { return std::unique_ptr<InviscidFlux>(std::make_unique<SlauFlux>()); };
        }
        const double e32a = l2_smooth_err(32, fact);
        const double e64a = l2_smooth_err(64, fact);
        const double p_obs_a = std::log2(e32a / e64a);
        std::cout << "s2_s3_euler_gate (" << sname << " M=0.1): e32=" << e32a << " e64=" << e64a
                  << " p_obs=" << p_obs_a << "\n";
        GATE_CHECK(p_obs_a >= 1.9);
      }
    }

    // (6b) M=0.1 右行単純音波（Upwind4・音響 CFL 0.025・1/4 周期）: 流束感応量の空間 2 次精度。
    //      (6) のエントロピー波は面状態があらゆる流束を同一の素朴 upwind 移流へ帰着させ
    //      AUSM を識別できない（最終レビュー Important-2）。本ケースは p・u・ρ が位相一致で
    //      P± の圧力分割と Mp・Pu 連成項が実際に効く。真解は右行単純波の特性線解
    //      （c=c0+(γ-1)u/2、追走速度 c0+(γ+1)u/2。無衝撃条件 (γ+1)πU・T = 0.19 < 1）で、
    //      線形理論と比較すると非線形歪み ~Mλ が次数測定を汚染するため用いない。
    //      dt は音響 CFL 0.025（実測で決めた安定側の dt 選択・合格基準は非変更）:
    //      AUSM+Upwind4 は CFL 0.05 で e64 が e32 を超え nx≥128 で発散（M=0.02 は全解像度で
    //      発散）、同条件で Roe/L2Roe は正常なので Mp∝1/f_a に起因する AUSM 固有の追加制約
    //      （Gate(7) 実測のエンベロープ CFL ≲ 5·f_a・u→0 の面で f_a = M_coaf(2−M_coaf) ≈
    //      0.02 → 上限 ≈ 0.1 と同系列）。CFL 0.025 では 3 流束とも 32→128 まで安定で
    //      p_obs 1.96〜1.99。MUSCL+VK では極値の制限関数減次で全流束 1.75〜1.9 にとどまる
    //      （流束非依存のハーネス特性）ため、本検査は本番既定の Upwind4 を用いる。
    //      2026-11-20 Task 2: SHUS 走化。dt は音響 CFL 0.025 のまま（AUSM 既定の包絡を使用・
    //      合格基準 p_obs >= 1.9 は非変更）。2026-11-20 Task 4: SLAU 走化（dt・基準とも非変更）
    //      + 相互突合 (ii)「SHUS/SLAU 面流束差の規格化 RMS」参考出力を追加（合否なし）。
    {
      auto l2_ac_err = [&](int nx, std::unique_ptr<InviscidFlux> (*flux_fact)(),
                           StateField* final_out = nullptr,
                           Mesh* mesh_out = nullptr) {
        BoxSpec aspec;
        aspec.nx = nx;
        aspec.ny = 1;
        aspec.nz = 1;
        aspec.lx = 1.0;
        aspec.ly = 0.1;
        aspec.lz = 0.1;
        aspec.periodic_axes = {true, true, true};
        Mesh amesh = BoxMeshGenerator(aspec).build();
        const double gm = gas.gamma();
        const double U = 0.1 * a0;  // 速度振幅（M=0.1）
        const double t_end = 0.25 / a0;
        const double dx = 1.0 / static_cast<double>(nx);
        const long long nsteps = static_cast<long long>(std::llround(t_end / (0.025 * dx / a0)));
        const double dt = t_end / static_cast<double>(nsteps);
        auto state_at = [&](double x0) {
          const double u = U * std::sin(2.0 * M_PI * x0);
          const double c = a0 + 0.5 * (gm - 1.0) * u;
          const double rho = rho0 * std::pow(c / a0, 2.0 / (gm - 1.0));
          const double p = p0 * std::pow(c / a0, 2.0 * gm / (gm - 1.0));
          return gas.to_conservative(Primitive{rho, u, 0.0, 0.0, p, 0.0, 0.0});
        };
        const double off = 0.5 * (gm + 1.0) * U * t_end;  // 特性速度偏移の最大量
        auto foot = [&](double x) {  // x = x0 + (c0+(γ+1)u(x0)/2)T を単調二分法で解く
          double lo = x - a0 * t_end - off, hi = x - a0 * t_end + off;  // g(lo)≤0≤g(hi)・g 単調増加
          for (int it = 0; it < 60; ++it) {
            const double mid = 0.5 * (lo + hi);
            const double s = a0 + 0.5 * (gm + 1.0) * U * std::sin(2.0 * M_PI * mid);
            if (mid + s * t_end - x < 0.0) lo = mid; else hi = mid;
          }
          return 0.5 * (lo + hi);
        };
        StateField ast(static_cast<std::size_t>(amesh.n_cells));
        for (long long c = 0; c < amesh.n_cells; ++c) {
          ast[static_cast<std::size_t>(c)] = state_at(amesh.cell_centroid[3 * static_cast<std::size_t>(c)]);
        }
        BoundarySet abcs;
        abcs.validate_against_mesh(amesh);
        EulerGateSystem asys(
            std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                           std::unique_ptr<InviscidFlux>(flux_fact())),
            std::move(abcs), std::make_unique<UniformTimeTerm>(0.025, dt));
        ResidualWorkspace aws;
        aws.resize(amesh.n_cells, static_cast<long long>(amesh.faces.size()));
        for (long long s = 0; s < nsteps; ++s) {
          StepStatus st = rk2.step(amesh, gas, asys, ast, aws);
          GATE_CHECK(!st.aborted);
        }
        double err2 = 0.0;
        for (long long c = 0; c < amesh.n_cells; ++c) {
          const double x = amesh.cell_centroid[3 * static_cast<std::size_t>(c)];
          const double ex = gas.to_primitive(state_at(foot(x))).rho;
          const double d = ast[static_cast<std::size_t>(c)].rho - ex;
          err2 += d * d;
        }
        if (final_out) *final_out = ast;  // 相互突合 (ii) 用: 音響場最終状態の取り出し（参考・合否なし）
        if (mesh_out) *mesh_out = amesh;
        return std::sqrt(err2 / static_cast<double>(amesh.n_cells));
      };
      for (int scheme = 0; scheme < 3; ++scheme) {
        std::unique_ptr<InviscidFlux> (*fact)();
        const char* sname;
        if (scheme == 0) {
          sname = "AusmFlux";
          fact = [] { return std::unique_ptr<InviscidFlux>(std::make_unique<AusmFlux>()); };
        } else if (scheme == 1) {
          sname = "ShusFlux";
          fact = [] { return std::unique_ptr<InviscidFlux>(std::make_unique<ShusFlux>()); };
        } else {
          sname = "SlauFlux";
          fact = [] { return std::unique_ptr<InviscidFlux>(std::make_unique<SlauFlux>()); };
        }
        const double e32ac = l2_ac_err(32, fact);
        const double e64ac = l2_ac_err(64, fact);
        const double e128ac = l2_ac_err(128, fact);
        const double p_obs_ac = std::log2(e32ac / e64ac);
        const double p_obs_ac2 = std::log2(e64ac / e128ac);
        std::cout << "s2_s3_euler_gate (" << sname << " acoustic M=0.1 Upwind4): e32=" << e32ac
                  << " e64=" << e64ac << " e128=" << e128ac << " p_obs=" << p_obs_ac
                  << " p_obs_128=" << p_obs_ac2 << "\n";
        GATE_CHECK(p_obs_ac >= 1.9);
        GATE_CHECK(p_obs_ac2 >= 1.9);
      }

      // 相互突合 (ii)（参考・合否なし・spec 相互突合 (ii)・Task 4）: (6b) 音響場の最終面状態で
      // ShusFlux と SlauFlux の面流束差を見る。場は nx=64・同一初期条件・同一 dt で SHUS 進行
      // （上ループの SHUS e64 と同一軌道の再走）とし、再構成面状態 qL/qR（両流束で同一の
      // 入力）を Upwind4Reconstructor で作り直して面ごとに evaluate_single する。
      // 差は面局所の ρ̄c̄ΔM スケール（ΔM = 0.1 = (6b) 速度振幅）で規格化して RMS 化。
      // 規格化スケールの単位対応: 質量流束 ρ̄c̄ΔM・運動量流束 ρ̄c̄²ΔM・エネルギー流束 ρ̄c̄ΔM・h̄。
      // RMS 対象面: 内面 + 周期面 face_a（cell_a==cell_b の周期自己ペア面は零ジャンプで
      // 差の情報がないため除く）。
      // 読み方: 独立 2 実装が対流主項を共有し、圧力散逸（SHUS: |M̄±1| 形・SLAU: χ/2aF）の
      // 差のみが相対摂動として現れることの証跡。合否判定はない（各流束の合否は上の p_obs 断言）。
      {
        StateField ac_fin;
        Mesh ac_mesh;
        (void)l2_ac_err(64, [] { return std::unique_ptr<InviscidFlux>(std::make_unique<ShusFlux>()); },
                        &ac_fin, &ac_mesh);
        std::vector<Primitive> prim(static_cast<std::size_t>(ac_mesh.n_cells));
        gas.to_primitive_batch(ac_fin, prim);
        Upwind4Reconstructor recon;
        std::vector<Conservative> fqL, fqR;
        std::vector<Primitive> fwL, fwR;
        recon.reconstruct_faces(ac_mesh, gas, ac_fin, prim, fqL, fqR, fwL, fwR);
        const double gm = gas.gamma();
        const double dM = 0.1;  // = (6b) の速度振幅 U/a0
        double sum2[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
        long long nface = 0;
        auto accumulate_diff = [&](std::size_t idx) {
          const FaceGeom& face = ac_mesh.faces[idx];
          const Flux5 f_sh = shus.evaluate_single(gas, fqL[idx], fqR[idx], face.normal, face.area);
          const Flux5 f_sl = slau.evaluate_single(gas, fqL[idx], fqR[idx], face.normal, face.area);
          const Primitive& wl = fwL[idx];
          const Primitive& wr = fwR[idx];
          const double cbar = 0.5 * (std::sqrt(gm * wl.p / wl.rho) + std::sqrt(gm * wr.p / wr.rho));
          const double rhobar = 0.5 * (wl.rho + wr.rho);
          const double hbar =
              0.5 * (gm / ((gm - 1.0) * wl.rho) * wl.p + 0.5 * (wl.u * wl.u + wl.v * wl.v + wl.w * wl.w) +
                     gm / ((gm - 1.0) * wr.rho) * wr.p + 0.5 * (wr.u * wr.u + wr.v * wr.v + wr.w * wr.w));
          const double s_m = rhobar * cbar * dM;
          const double s[5] = {s_m, s_m * cbar, s_m * cbar, s_m * cbar, s_m * hbar};
          const double d[5] = {f_sl.mass - f_sh.mass, f_sl.mx - f_sh.mx, f_sl.my - f_sh.my,
                               f_sl.mz - f_sh.mz, f_sl.energy - f_sh.energy};
          for (int i = 0; i < 5; ++i) sum2[i] += (d[i] / s[i]) * (d[i] / s[i]);
          ++nface;
        };
        for (long long fi = 0; fi < ac_mesh.n_interior_faces; ++fi) {
          accumulate_diff(static_cast<std::size_t>(fi));
        }
        for (const PeriodicPair& pp : ac_mesh.periodic_pairs) {
          if (pp.cell_a == pp.cell_b) continue;  // 周期自己ペア面（横断方向・零ジャンプ）は対象外
          accumulate_diff(static_cast<std::size_t>(pp.face_a));
        }
        GATE_CHECK(nface > 0);
        const double nf = static_cast<double>(nface);
        std::cout << "s2_s3_euler_gate (ShusFlux/SlauFlux face-flux diff mutual cross-check (ii), ref only):"
                  << " rms_norm mass=" << std::sqrt(sum2[0] / nf)
                  << " mom=" << std::sqrt(sum2[1] / nf) << "/"
                  << std::sqrt(sum2[2] / nf) << "/" << std::sqrt(sum2[3] / nf)
                  << " energy=" << std::sqrt(sum2[4] / nf)
                  << " (scale rho_bar*c_bar*dM・dM=0.1・nx=64・faces=" << nface << ")\n";
      }
    }

    // (7) 低マッハ健全性: M=1e-3 滑らか音波 100 step・非中止・全有限・‖p−p∞‖∞ ≤ 2×初期振幅。
    //     注（AUSM⁺ᵘᵖ の実測性質・docs/s5_implementation.md 記録）: 圧力拡散項 Mp ∝ 1/f_a は
    //     明示 SSP-RK2 で音響 CFL 並みの dt にすると格子規模モードが成長（成長率 ∝ dt/f_a、
    //     2026-11-20 実測: M_coaf=1e-3 で CFL 0.015 発散・CFL 0.005 安定）。dt はその包絡内に固定。
    //     本番のImplicit（LUSGS/Newton）経路では別問題。
    //     2026-11-20 Task 2: SHUS 走化。dt は AUSM の包絡値（CFL 0.005・dx/a0）をそのまま使用。
    //     合否 2 断言（100 step 非中止・全有限 / 振幅 ≤ 2×）は spec Gate 7 の仕様として SHUS でも必須。
    //     2026-11-20 Task 4: SLAU 走化。dt・合否 2 断言は SHUS/AUSM と同一（非変更）。
    {
      BoxSpec lspec;
      lspec.nx = 64;
      lspec.ny = 1;
      lspec.nz = 1;
      lspec.lx = 1.0;
      lspec.ly = 0.1;
      lspec.lz = 0.1;
      lspec.periodic_axes = {true, true, true};
      Mesh lmesh = BoxMeshGenerator(lspec).build();
      const double eps = 1e-3;  // 声学波振幅（速度振幅 = M・a・s）
      // dt=0.005・dx/a0: 圧力拡散項の明示安定エンベロープ（下記注記。CFL 0.015 で発散、
      // CFL 0.005・nx=64・M_coaf=1e-3 で 100 step 非発散。2026-11-20 実測）
      const double dt7 = 0.005 * (1.0 / 64.0) / a0;
      for (int scheme = 0; scheme < 3; ++scheme) {
        std::unique_ptr<InviscidFlux> lflux;
        const char* sname;
        if (scheme == 0) {
          sname = "AusmFlux";
          AusmParams lp;
          lp.M_coaf = 1e-3;  // M̄==M_coaf 境界の連続性も兼ねる
          lflux = std::make_unique<AusmFlux>(lp);
        } else if (scheme == 1) {
          sname = "ShusFlux";
          lflux = std::make_unique<ShusFlux>();
        } else {
          sname = "SlauFlux";
          lflux = std::make_unique<SlauFlux>();
        }
        StateField lst(static_cast<std::size_t>(lmesh.n_cells));
        double p_amp0 = 0.0;
        for (long long c = 0; c < lmesh.n_cells; ++c) {
          const double x = lmesh.cell_centroid[3 * static_cast<std::size_t>(c)];
          const double s = std::sin(2.0 * M_PI * x);
          const double p = p0 * (1.0 + gas.gamma() * eps * s);
          lst[static_cast<std::size_t>(c)] = gas.to_conservative(
              Primitive{rho0 * (1.0 + eps * s), a0 * eps * s, 0.0, 0.0, p, 0.0, 0.0});
          p_amp0 = std::fmax(p_amp0, std::fabs(p - p0));
        }
        BoundarySet lbcs;
        lbcs.validate_against_mesh(lmesh);
        EulerGateSystem lsys(
            std::make_unique<InviscidTerm>(
                std::make_unique<MusclReconstructor>(std::make_unique<VenkatakrishnanLimiter>(1.0), 1.0 / 3.0),
                std::move(lflux)),
            std::move(lbcs), std::make_unique<UniformTimeTerm>(0.5, dt7));
        ResidualWorkspace lws;
        lws.resize(lmesh.n_cells, static_cast<long long>(lmesh.faces.size()));
        for (int step = 0; step < 100; ++step) {
          StepStatus st = rk2.step(lmesh, gas, lsys, lst, lws);
          GATE_CHECK(!st.aborted);
        }
        double p_amp1 = 0.0;
        for (long long c = 0; c < lmesh.n_cells; ++c) {
          const Conservative& u = lst[static_cast<std::size_t>(c)];
          GATE_CHECK(std::isfinite(u.rho) && std::isfinite(u.rho_u) && std::isfinite(u.rho_v) &&
                     std::isfinite(u.rho_w) && std::isfinite(u.rho_E));
          const Primitive w = gas.to_primitive(u);
          p_amp1 = std::fmax(p_amp1, std::fabs(w.p - p0));
        }
        std::cout << "s2_s3_euler_gate (" << sname << " M=1e-3): p_amp0=" << p_amp0
                  << " p_amp1=" << p_amp1 << " ratio=" << p_amp1 / p_amp0 << " dt=" << dt7 << "\n";
        GATE_CHECK(p_amp1 <= 2.0 * p_amp0);
      }
    }

    // (10) 接触線解像度の参考出力（合否なし）: Sod を t≈0.2 s まで SspRk2(CFL 0.4・dt 固定) で進行し
    //      密度断面上の |Δρ|>0.5max のセル帯幅（接触の厚み）を Roe と並べて印字（Task 2: SHUS・Task 4: SLAU も並列印字）
    {
      // dt 基準は最大特性速度 ~sqrt(γ・100000/0.5)+35≈564 m/s（右側状態が最速）に対する CFL 0.2
      const double dt_fix = 0.2 * (1.0 / static_cast<double>(pbox.n_cells)) / 564.0;
      const int nsteps_fix = static_cast<int>(std::llround(0.2 / dt_fix));
      auto sod_band = [&](const char* name, std::unique_ptr<InviscidFlux> (*fact)()) {
        StateField stf(static_cast<std::size_t>(pbox.n_cells));
        for (long long c = 0; c < pbox.n_cells; ++c) {
          const double x = pbox.cell_centroid[3 * static_cast<std::size_t>(c)];
          const bool left = (x > 0.25 && x < 0.75);
          stf[static_cast<std::size_t>(c)] = gas.to_conservative(
              Primitive{left ? 1.0 : 0.5, 35.0, 0.0, 0.0, left ? 100000.0 : 95000.0, 0.0, 0.0});
        }
        BoundarySet bcs2;
        bcs2.validate_against_mesh(pbox);
        EulerGateSystem sys(
            std::make_unique<InviscidTerm>(
                std::make_unique<MusclReconstructor>(std::make_unique<VanAlbadaLimiter>(1.0), 1.0 / 3.0),
                std::unique_ptr<InviscidFlux>(fact())),
            std::move(bcs2), std::make_unique<UniformTimeTerm>(0.4, dt_fix));
        for (int s = 0; s < nsteps_fix; ++s) {
          StepStatus st = rk2.step(pbox, gas, sys, stf, pws);
          GATE_CHECK(!st.aborted);
        }
        const long long nc = pbox.n_cells;
        double gmax = 0.0;
        for (long long c = 0; c < nc; ++c) {
          gmax = std::fmax(gmax, std::fabs(stf[(c + 1) % nc].rho - stf[c].rho));
        }
        int band = 0;
        for (long long c = 0; c < nc; ++c) {
          if (std::fabs(stf[(c + 1) % nc].rho - stf[c].rho) > 0.5 * gmax) ++band;
        }
        std::cout << "s2_s3_euler_gate (contact band, ref only): " << name
                  << " cells(|drho|>0.5max)=" << band << " t=" << nsteps_fix * dt_fix << "\n";
      };
      sod_band("AusmFlux", [] { return std::unique_ptr<InviscidFlux>(std::make_unique<AusmFlux>()); });
      sod_band("ShusFlux", [] { return std::unique_ptr<InviscidFlux>(std::make_unique<ShusFlux>()); });
      sod_band("SlauFlux", [] { return std::unique_ptr<InviscidFlux>(std::make_unique<SlauFlux>()); });
      sod_band("RoeFlux ", [] { return std::unique_ptr<InviscidFlux>(std::make_unique<RoeFlux>()); });
    }
  }

  std::cout << "s2_s3_euler_gate: ALL PASS\n";
  return 0;
}
