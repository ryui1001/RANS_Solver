// ============================================================================
// ① 役割 (Role):
//    SSP-RK2 陽的時間積分（1段目・2段目評価および非正・非有限状態の異常中断処理）の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - SspRk2Integrator::step(): Heun 2段法による保存量更新と残差ノルム計測
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - docs/refactoring_implementation_plan.md Task 2
// ============================================================================
#include "rans/time/ssprk2_integrator.hpp"

#include <algorithm>
#include <cmath>

namespace rans {

SspRk2Integrator::SspRk2Integrator(double max_dt_clip) : max_dt_clip_(max_dt_clip) {
  if (!std::isfinite(max_dt_clip_) || max_dt_clip_ < 0.0) {
    throw SolverError(ErrCode::InvalidParameter, "SspRk2Integrator max_dt_clip must be >= 0");
  }
}

StepStatus SspRk2Integrator::step(const Mesh& mesh, const IdealGas& gas,
                                  ResidualEvaluator& eq, StateField& states,
                                  ResidualWorkspace& ws) {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (states.size() != nc) {
    throw SolverError(ErrCode::CountMismatch, "state count mismatch in SspRk2Integrator");
  }
  ws.resize(mesh.n_cells, static_cast<long long>(mesh.faces.size()));

  StepStatus status;
  status.local_time = eq.is_local_time();

  try {
    eq.evaluate(mesh, gas, states, ws);
  } catch (const SolverError& e) {
    status.aborted = true;
    status.abort_detail = e.what();
    return status;
  }

  status.residual_l2 = ws.l2_norm(mesh);
  const Flux5 bnd0 = ws.boundary_flux;
  const double heat0 = ws.wall_heat_flux;
  const double work0 = ws.wall_work_flux;
  double dt_min = ws.cell_dt[0];
  double dt_max = ws.cell_dt[0];
  for (std::size_t c = 0; c < nc; ++c) {
    dt_min = std::fmin(dt_min, ws.cell_dt[c]);
    dt_max = std::fmax(dt_max, ws.cell_dt[c]);
  }
  if (max_dt_clip_ > 0.0 && !status.local_time && max_dt_clip_ < dt_min) {
    dt_min = max_dt_clip_;
    dt_max = dt_min;
    status.last_step_adjusted = true;
  }
  status.dt_min = dt_min;
  status.dt_max = dt_max;

  u1_.resize(nc);
  u2_.resize(nc);

  for (std::size_t c = 0; c < nc; ++c) {
    const double dt_c = (max_dt_clip_ > 0.0 && !status.local_time) ? dt_min : ws.cell_dt[c];
    const double lv = -dt_c * mesh.cell_inv_volume[c];
    const Flux5& r = ws.residual[c];
    u1_[c].rho = states[c].rho + lv * r.mass;
    u1_[c].rho_u = states[c].rho_u + lv * r.mx;
    u1_[c].rho_v = states[c].rho_v + lv * r.my;
    u1_[c].rho_w = states[c].rho_w + lv * r.mz;
    u1_[c].rho_E = states[c].rho_E + lv * r.energy;
  }

  try {
    for (std::size_t c = 0; c < nc; ++c) (void)gas.to_primitive(u1_[c], static_cast<long long>(c));
    eq.evaluate(mesh, gas, u1_, ws);
  } catch (const SolverError& e) {
    status.aborted = true;
    status.abort_detail = std::string("stage 1: ") + e.what();
    return status;
  }

  const Flux5 bnd1 = ws.boundary_flux;
  const double heat1 = ws.wall_heat_flux;
  const double work1 = ws.wall_work_flux;
  if (!status.local_time) {
    status.boundary_integral = Flux5{
        0.5 * dt_min * (bnd0.mass + bnd1.mass),
        0.5 * dt_min * (bnd0.mx + bnd1.mx),
        0.5 * dt_min * (bnd0.my + bnd1.my),
        0.5 * dt_min * (bnd0.mz + bnd1.mz),
        0.5 * dt_min * (bnd0.energy + bnd1.energy),
    };
    status.heat_integral = 0.5 * dt_min * (heat0 + heat1);
    status.work_integral = 0.5 * dt_min * (work0 + work1);
  }

  for (std::size_t c = 0; c < nc; ++c) {
    const double dt_c = (max_dt_clip_ > 0.0 && !status.local_time) ? dt_min : ws.cell_dt[c];
    const double lv = -dt_c * mesh.cell_inv_volume[c];
    const Flux5& r = ws.residual[c];
    u2_[c].rho = 0.5 * states[c].rho + 0.5 * (u1_[c].rho + lv * r.mass);
    u2_[c].rho_u = 0.5 * states[c].rho_u + 0.5 * (u1_[c].rho_u + lv * r.mx);
    u2_[c].rho_v = 0.5 * states[c].rho_v + 0.5 * (u1_[c].rho_v + lv * r.my);
    u2_[c].rho_w = 0.5 * states[c].rho_w + 0.5 * (u1_[c].rho_w + lv * r.mz);
    u2_[c].rho_E = 0.5 * states[c].rho_E + 0.5 * (u1_[c].rho_E + lv * r.energy);
  }

  try {
    for (std::size_t c = 0; c < nc; ++c) (void)gas.to_primitive(u2_[c], static_cast<long long>(c));
  } catch (const SolverError& e) {
    status.aborted = true;
    status.abort_detail = std::string("stage 2: ") + e.what();
    return status;
  }

  states.swap(u2_);
  return status;
}

}  // namespace rans
