// ============================================================================
// ① 役割 (Role):
//    平均流の時間進行部品ファクトリ rans::make_time_integrator の統合 Gate テスト。
//    部品選択（型・前処理の有無・未知モードの例外）と、同一小問題での
//    LUSGS 経路 / LUSGS 予備進行 + Newton 経路の収束差を 1 本のゲートで見る。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - make_time_integrator("lusgs")  → LusgsIntegrator(omega=1)
//      (D+L) D^{-1} (D+U) ΔQ = -R(Q^n)
//    - make_time_integrator("newton") → NewtonKrylovIntegrator + LineSgsPreconditioner
//      (J + D_ptc) D_col P^{-1} y = -S R(Q)、SER・Eisenstat-Walker・線探索
//    - mean_solver_modes() / kDefaultMeanSolver
//    - 判定（24×16 平板・Roe・upwind4・cfl 8・Re_L=787650・同一格子同一境界条件）:
//      ① 両経路の最終状態が有限
//      ② Newton 経路の最終残差 < LUSGS 経路の最終残差 / 100
//      ③ Newton 経路の残差比（予備進行後の残差を基準）< 1e-2
//      ④ 予備進行なし Newton は凍結する（残差比 > 0.9）— 予備進行が必須であることの固定
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.3, §6.2, §7.1
//    - docs/s6_implementation.md 5.19 節（LUSGS の収束速率と Newton 予備進行の実測）
//    - openspec/changes/s6-turbulence-2d/tasks.md 5b（収束解での NS+SA 連成検証の前提）
// ============================================================================
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/flat_plate_generator.hpp"
#include "rans/model/molecular_viscosity.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/integrator_factory.hpp"
#include "rans/time/lusgs_integrator.hpp"
#include "rans/time/newton_krylov_integrator.hpp"

#define GATE_CHECK(cond)                                                       \
  do {                                                                         \
    if (!(cond)) {                                                             \
      std::cerr << "FAIL at " << __FILE__ << ":" << __LINE__ << ": " #cond     \
                << "\n";                                                       \
      std::exit(1);                                                            \
    }                                                                          \
  } while (0)

namespace {

using namespace rans;

// flat_plate_main と同じ部品構成の平板問題を組み立てる（Factory の交換対象は
// 時間進行部品だけなので、残りは両経路で完全に同一にする）。
struct PlateProblem {
  IdealGas gas{1.4, 287.05, 0.72};
  double p_inf = 101325.0;
  double T_inf = 300.0;
  double U_inf = 39.5326;
  double mu0 = 1.8e-5;
  double rho_inf = 101325.0 / (287.05 * 300.0);
  double nu_inf = 1.8e-5 / (101325.0 / (287.05 * 300.0));
  Mesh mesh;

  explicit PlateProblem(int nx, int ny)
      : mesh(FlatPlateGenerator({.nx = nx,
                                 .ny = ny,
                                 .nz = 1,
                                 .L = 0.3048,
                                 .U = U_inf,
                                 .nu = nu_inf})
                 .build()) {}

  EquationSystem make_eq(double cfl) const {
    const FreestreamState fs{p_inf, T_inf, U_inf, 0.0, 0.0};
    BoundarySet bcs;
    bcs.add("inflow", std::make_unique<SubsonicInflowBc>(fs));
    bcs.add("outflow", std::make_unique<SubsonicOutflowBc>(p_inf));
    bcs.add("farfield", std::make_unique<FarfieldBc>(fs));
    bcs.add("symmetry", std::make_unique<SlipWallBc>());
    bcs.add("plate", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
    return EquationSystem(
        std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                       std::make_unique<RoeFlux>()),
        std::make_unique<ViscousTerm>(
            std::make_unique<LeastSquaresGradient>(mesh),
            std::make_unique<ConstantViscosity>(mu0), std::make_unique<LaminarModel>()),
        nullptr, std::move(bcs), std::make_unique<SteadyLocalTimeTerm>(cfl));
  }

  StateField initial_states() const {
    return make_uniform_field(
        mesh.n_cells,
        gas.to_conservative(Primitive{rho_inf, U_inf, 0.0, 0.0, p_inf, T_inf, 0.0}));
  }
};

bool all_finite(const StateField& states) {
  for (const Conservative& w : states) {
    if (!std::isfinite(w.rho) || !std::isfinite(w.rho_u) || !std::isfinite(w.rho_v) ||
        !std::isfinite(w.rho_w) || !std::isfinite(w.rho_E)) {
      return false;
    }
  }
  return true;
}

}  // namespace

int main() {
  // 1. 部品選択の契約（型・前処理・既定値・未知モード）
  const std::vector<std::string> modes = mean_solver_modes();
  GATE_CHECK(modes.size() == 2);
  GATE_CHECK(modes[0] == "lusgs");
  GATE_CHECK(modes[1] == "newton");
  GATE_CHECK(std::string(kDefaultMeanSolver) == "lusgs");  // 既定は従来経路

  {
    std::unique_ptr<TimeIntegrator> it = make_time_integrator("lusgs");
    LusgsIntegrator* lu = dynamic_cast<LusgsIntegrator*>(it.get());
    GATE_CHECK(lu != nullptr);
    GATE_CHECK(lu->omega() == 1.0);
  }
  {
    std::unique_ptr<TimeIntegrator> it = make_time_integrator("newton");
    NewtonKrylovIntegrator* nk = dynamic_cast<NewtonKrylovIntegrator*>(it.get());
    GATE_CHECK(nk != nullptr);
    // Line-SGS 前処理が付きなければ S5 で検証した構成と違う（GMRES が前処理なしになる）。
    GATE_CHECK(nk->preconditioner() != nullptr);
  }
  {
    bool threw = false;
    try {
      const std::unique_ptr<TimeIntegrator> bad = make_time_integrator("rk3");
      (void)bad;
    } catch (const SolverError& e) {
      threw = true;
      GATE_CHECK(e.code == ErrCode::InvalidParameter);
    }
    GATE_CHECK(threw);
  }

  // 2. 同一小問題での収束差（時間進行部品だけが差になるよう揃える）
  const PlateProblem prob(24, 16);
  const double cfl = 8.0;
  const long long warm_steps = 200;
  const long long mean_steps = 200;

  // 2a. 従来経路（LUSGS のみ）
  double lusgs_final = 0.0;
  {
    StateField states = prob.initial_states();
    Solver solver(prob.mesh, prob.gas, prob.make_eq(cfl), make_time_integrator("lusgs"));
    const StepReport rep =
        solver.run(states, {.max_steps = mean_steps, .residual_tol = 1e-30});
    lusgs_final = rep.final_residual_l2;
    GATE_CHECK(!rep.aborted);
    GATE_CHECK(all_finite(states));
  }

  // 2b. 予備進行なし Newton（凍結の再現 — 予備進行が必須であることの固定）
  double nk_nowarm_ratio = 0.0;
  {
    StateField states = prob.initial_states();
    Solver solver(prob.mesh, prob.gas, prob.make_eq(cfl), make_time_integrator("newton"));
    const StepReport rep =
        solver.run(states, {.max_steps = mean_steps, .residual_tol = 1e-30});
    nk_nowarm_ratio = rep.final_residual_l2 / rep.initial_residual_l2;
    GATE_CHECK(!rep.aborted);
    GATE_CHECK(all_finite(states));
  }

  // 2c. 本番の newton 経路と同じ手順（LUSGS 予備進行 → Newton）
  double nk_warm_init = 0.0;
  double nk_final = 0.0;
  {
    StateField states = prob.initial_states();
    {
      Solver wsolver(prob.mesh, prob.gas, prob.make_eq(cfl), make_time_integrator("lusgs"));
      (void)wsolver.run(states, {.max_steps = warm_steps, .residual_tol = 1e-30});
    }
    Solver solver(prob.mesh, prob.gas, prob.make_eq(cfl), make_time_integrator("newton"));
    const StepReport rep =
        solver.run(states, {.max_steps = mean_steps, .residual_tol = 1e-30});
    nk_warm_init = rep.initial_residual_l2;
    nk_final = rep.final_residual_l2;
    GATE_CHECK(!rep.aborted);
    GATE_CHECK(all_finite(states));
  }

  std::printf("lusgs(%lld) final_res=%.6g\n", mean_steps, lusgs_final);
  std::printf("newton warm=0 ratio=%.6g\n", nk_nowarm_ratio);
  std::printf("newton warm=%lld init_res=%.6g final_res=%.6g ratio=%.6g\n", warm_steps,
              nk_warm_init, nk_final, nk_final / nk_warm_init);
  std::fflush(stdout);

  // ② Newton 経路が LUSGS 経路より 100 倍以上残差を下げる（実測 6.9e3 倍・余裕を持つ）
  GATE_CHECK(nk_final < lusgs_final / 100.0);
  // ③ Newton 経路は予備進行後から 2 桁以上下がる（実測 2.0e-4）
  GATE_CHECK(nk_final / nk_warm_init < 1.0e-2);
  // ④ 予備進行なし Newton は凍結する（実測 0.984）。この事実は 5.19 節の実測と対応し、
  //    予備進行を削除した変更をここで検出する。
  GATE_CHECK(nk_nowarm_ratio > 0.9);

  std::cout << "s6_mean_solver_gate: PASS\n";
  return 0;
}
