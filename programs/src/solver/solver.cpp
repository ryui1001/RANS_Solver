// ============================================================================
// ① 役割 (Role):
//    Solver の反復進行制御・収束判定・非定常終了時刻調整・結果報告の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - Solver::Solver(): メッシュおよび境界条件の整合性検証
//    - Solver::run(): ||R||_2 / ||R_0||_2 <= residual_tol または t_final 到達まで反復
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §7.1
//    - docs/refactoring_implementation_plan.md Task 3
// ============================================================================
#include "rans/solver/solver.hpp"

#include <cmath>
#include <iostream>

#include "rans/time/ssprk2_integrator.hpp"

namespace rans {

Solver::Solver(const Mesh& mesh, const IdealGas& gas, EquationSystem eq,
               std::unique_ptr<TimeIntegrator> integrator)
    : mesh_(mesh), gas_(gas), eq_(std::move(eq)), integrator_(std::move(integrator)) {
  if (!integrator_) {
    throw SolverError(ErrCode::InvalidParameter, "Solver requires non-null TimeIntegrator");
  }
  eq_.validate_mesh(mesh_);
  ws_.resize(mesh_.n_cells, static_cast<long long>(mesh_.faces.size()));
}

StepReport Solver::run(StateField& states, const StepControl& control) {
  validate_step_control(control);
  if (static_cast<long long>(states.size()) != mesh_.n_cells) {
    throw SolverError(ErrCode::CountMismatch, "Solver state count mismatch");
  }

  StepReport rep;
  rep.local_time = eq_.is_local_time();
  if (control.reset_integrator) {
    integrator_->begin_run();
  }

  if (control.max_steps == 0) {
    eq_.evaluate(mesh_, gas_, states, ws_);
    rep.initial_residual_l2 = ws_.l2_norm(mesh_);
    rep.final_residual_l2 = rep.initial_residual_l2;
    return rep;
  }

  auto* rk2 = dynamic_cast<SspRk2Integrator*>(integrator_.get());
  double t = 0.0;

  for (long long step = 0; step < control.max_steps; ++step) {
    if (rk2 && control.stop_on_t_final && control.t_final > 0.0) {
      rk2->set_max_dt_clip(std::fmax(0.0, control.t_final - t));
    }

    const StepStatus st = integrator_->step(mesh_, gas_, eq_, states, ws_);
    if (st.aborted) {
      rep.aborted = true;
      rep.abort_step = step;
      rep.abort_cell = st.abort_cell;
      rep.abort_detail = st.abort_detail;
      break;
    }

    if (step == 0) {
      rep.initial_residual_l2 = st.residual_l2;
      rep.dt_min = st.dt_min;
      rep.dt_max = st.dt_max;
    } else {
      rep.dt_min = std::fmin(rep.dt_min, st.dt_min);
      rep.dt_max = std::fmax(rep.dt_max, st.dt_max);
    }

    ++rep.steps;
    t += st.dt_min;
    rep.last_dt = st.dt_min;
    rep.last_step_adjusted = st.last_step_adjusted;
    rep.boundary_integral += st.boundary_integral;
    rep.heat_integral += st.heat_integral;
    rep.work_integral += st.work_integral;
    rep.final_time = t;
    const double step_res = (st.post_residual_l2 >= 0.0) ? st.post_residual_l2 : st.residual_l2;
    rep.final_residual_l2 = step_res;
    if (control.report_every > 0 && (rep.steps % control.report_every == 0)) {
      const double ratio = (rep.initial_residual_l2 > 0.0) ? (step_res / rep.initial_residual_l2) : 0.0;
      std::cerr << "  step=" << rep.steps << " res=" << step_res << " ratio=" << ratio << "\n";
    }

    if (!control.stop_on_t_final && control.residual_tol > 0.0 &&
        (rep.initial_residual_l2 == 0.0 ||
         step_res <= control.residual_tol * rep.initial_residual_l2)) {
      rep.converged = true;
      break;
    }
    if (control.stop_on_t_final && control.t_final > 0.0 &&
        t >= control.t_final * (1.0 - 1e-12)) {
      rep.converged = true;
      break;
    }
  }

  // Re-evaluate final residual so workspace reflects post-step state
  if (!rep.aborted) {
    eq_.evaluate(mesh_, gas_, states, ws_);
    rep.final_residual_l2 = ws_.l2_norm(mesh_);
    if (!control.stop_on_t_final && control.residual_tol > 0.0 &&
        rep.initial_residual_l2 > 0.0 &&
        rep.final_residual_l2 <= control.residual_tol * rep.initial_residual_l2) {
      rep.converged = true;
    }
  }
  return rep;
}

double Solver::evaluate_residual_l2(const StateField& states) {
  if (static_cast<long long>(states.size()) != mesh_.n_cells) {
    throw SolverError(ErrCode::CountMismatch, "Solver state count mismatch");
  }
  eq_.evaluate(mesh_, gas_, states, ws_);
  return ws_.l2_norm(mesh_);
}

}  // namespace rans
