// ============================================================================
// ① 役割 (Role):
//    SteadyLocalTimeTerm（立石 Eq. 4.80 局所時間刻み）および UniformTimeTerm の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - SteadyLocalTimeTerm::accumulate_rhs_and_diag(): Δt_c = min_{f∈c}(CFL·ΔV_c / λ_f)
//    - UniformTimeTerm::accumulate_rhs_and_diag(): 最小大域 Δt または固定 Δt
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.5 式(4.80)
//    - docs/refactoring_implementation_plan.md Review Focus #5, Task 2
// ============================================================================
#include "rans/terms/time_term.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <exception>
#include <limits>
#include <string>
#include <vector>

#include "rans/core/parallel_for.hpp"

namespace rans {

SteadyLocalTimeTerm::SteadyLocalTimeTerm(double cfl) : cfl_(cfl) {
  if (!std::isfinite(cfl_) || !(cfl_ > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter, "SteadyLocalTimeTerm cfl must be positive");
  }
}

double SteadyLocalTimeTerm::accumulate_rhs_and_diag(const Mesh& mesh, const IdealGas&,
                                                    const StateField& states,
                                                    ResidualWorkspace& ws) const {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (states.size() != nc || ws.cell_diag_add.size() != nc ||
      ws.cell_dt.size() != nc || ws.cell_scratch_a.size() != nc ||
      ws.face_spec_rad.size() != mesh.faces.size()) {
    throw SolverError(ErrCode::CountMismatch, "SteadyLocalTimeTerm workspace size mismatch");
  }

  // 局所最大スペクトル半径の集約は再利用バッファを使う（呼出ごとにヒープ確保しない）。
  // clear() は scratch を初期化しないので、ここで必ず 0 で埋め直す。
  std::fill(ws.cell_scratch_a.begin(), ws.cell_scratch_a.end(), 0.0);
  std::vector<double>& max_spec = ws.cell_scratch_a;
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    const double lam = ws.face_spec_rad[idx];
    max_spec[static_cast<std::size_t>(f.owner)] =
        std::fmax(max_spec[static_cast<std::size_t>(f.owner)], lam);
    max_spec[static_cast<std::size_t>(f.neighbour)] =
        std::fmax(max_spec[static_cast<std::size_t>(f.neighbour)], lam);
  }
  for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(mesh.faces.size()); ++fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    const double lam = ws.face_spec_rad[idx];
    max_spec[static_cast<std::size_t>(f.owner)] =
        std::fmax(max_spec[static_cast<std::size_t>(f.owner)], lam);
  }

  // セル別 Δt 計算は出力がセル別に一意（cell_dt/cell_diag_add は各セル 1 回）→ 並列可。
  // 面→セルの最大集約は従来どおり逐次（集約順の定義側）。dt_min は cell_dt の
  // 昇順 fmin 走査で従来と同一順・同一値。例外は exception_ptr で退避して再送出。
  std::atomic_flag failed = ATOMIC_FLAG_INIT;
  std::exception_ptr eptr;
  parallel_for(0, static_cast<long long>(nc), [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    try {
      if (!std::isfinite(max_spec[c]) || !(max_spec[c] > 0.0)) {
        throw SolverError(ErrCode::InvalidParameter,
                          "non-positive cell spectral radius in SteadyLocalTimeTerm",
                          "cell=" + std::to_string(c));
      }
      const double dt_c = cfl_ * mesh.cell_volume[c] / max_spec[c];
      if (!std::isfinite(dt_c) || !(dt_c > 0.0)) {
        throw SolverError(ErrCode::InvalidParameter, "non-positive local dt",
                          "cell=" + std::to_string(c));
      }
      ws.cell_dt[c] = dt_c;
      ws.cell_diag_add[c] += mesh.cell_volume[c] / dt_c;
    } catch (...) {
      if (!failed.test_and_set()) eptr = std::current_exception();
    }
  });
  if (eptr) std::rethrow_exception(eptr);

  double dt_min = std::numeric_limits<double>::infinity();
  for (std::size_t c = 0; c < nc; ++c) dt_min = std::fmin(dt_min, ws.cell_dt[c]);
  return dt_min;
}

UniformTimeTerm::UniformTimeTerm(double cfl, double fixed_dt)
    : cfl_(cfl), fixed_dt_(fixed_dt) {
  if (!std::isfinite(cfl_) || !(cfl_ > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter, "UniformTimeTerm cfl must be positive");
  }
  if (!std::isfinite(fixed_dt_) || fixed_dt_ < 0.0) {
    throw SolverError(ErrCode::InvalidParameter, "UniformTimeTerm fixed_dt must be >= 0");
  }
}

double UniformTimeTerm::accumulate_rhs_and_diag(const Mesh& mesh, const IdealGas&,
                                                const StateField& states,
                                                ResidualWorkspace& ws) const {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (states.size() != nc || ws.cell_diag_add.size() != nc ||
      ws.cell_dt.size() != nc || ws.cell_scratch_b.size() != nc ||
      ws.face_spec_rad.size() != mesh.faces.size()) {
    throw SolverError(ErrCode::CountMismatch, "UniformTimeTerm workspace size mismatch");
  }

  double dt_global = fixed_dt_;
  if (dt_global <= 0.0) {
    // 面スペクトル半径のセル合計。呼出ごとのヒープ確保を避け再利用バッファを使う。
    std::fill(ws.cell_scratch_b.begin(), ws.cell_scratch_b.end(), 0.0);
    std::vector<double>& sum_spec = ws.cell_scratch_b;
    for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
      const std::size_t idx = static_cast<std::size_t>(fi);
      const FaceGeom& f = mesh.faces[idx];
      const double lam = ws.face_spec_rad[idx];
      sum_spec[static_cast<std::size_t>(f.owner)] += lam;
      sum_spec[static_cast<std::size_t>(f.neighbour)] += lam;
    }
    for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(mesh.faces.size()); ++fi) {
      const std::size_t idx = static_cast<std::size_t>(fi);
      const FaceGeom& f = mesh.faces[idx];
      sum_spec[static_cast<std::size_t>(f.owner)] += ws.face_spec_rad[idx];
    }
    dt_global = std::numeric_limits<double>::infinity();
    for (std::size_t c = 0; c < nc; ++c) {
      if (!std::isfinite(sum_spec[c]) || !(sum_spec[c] > 0.0)) {
        throw SolverError(ErrCode::InvalidParameter,
                          "non-positive spectral radius sum in UniformTimeTerm",
                          "cell=" + std::to_string(c));
      }
      dt_global = std::fmin(dt_global, cfl_ * mesh.cell_volume[c] / sum_spec[c]);
    }
  }

  if (!std::isfinite(dt_global) || !(dt_global > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter, "non-positive global dt in UniformTimeTerm");
  }
  for (std::size_t c = 0; c < nc; ++c) {
    ws.cell_dt[c] = dt_global;
    ws.cell_diag_add[c] += mesh.cell_volume[c] / dt_global;
  }
  return dt_global;
}

Bdf2TimeTerm::Bdf2TimeTerm(double pseudo_cfl, DualTimeCoeffs phys)
    : pseudo_cfl_(pseudo_cfl), phys_(phys) {
  if (!std::isfinite(pseudo_cfl_) || !(pseudo_cfl_ > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter, "Bdf2TimeTerm pseudo_cfl must be positive");
  }
}

void Bdf2TimeTerm::set_history(const DualTimeCoeffs& phys, const StateField* u_n,
                               const StateField* u_nm1) {
  phys_ = phys;
  u_n_ = u_n;
  u_nm1_ = u_nm1;
}

double Bdf2TimeTerm::accumulate_rhs_and_diag(const Mesh& mesh, const IdealGas& gas,
                                             const StateField& states,
                                             ResidualWorkspace& ws) const {
  SteadyLocalTimeTerm pseudo(pseudo_cfl_);
  const double dt_min = pseudo.accumulate_rhs_and_diag(mesh, gas, states, ws);
  if (!phys_.active() || u_n_ == nullptr) return dt_min;
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (u_n_->size() != nc || (phys_.alpha2 != 0.0 && (u_nm1_ == nullptr || u_nm1_->size() != nc))) {
    throw SolverError(ErrCode::CountMismatch, "Bdf2TimeTerm history state size mismatch");
  }
  const double inv_dt = 1.0 / phys_.dt_phys;
  const double a0 = phys_.alpha0;
  const double a1 = phys_.alpha1;
  const double a2 = phys_.alpha2;
  for (std::size_t c = 0; c < nc; ++c) {
    const double fac = mesh.cell_volume[c] * inv_dt;
    const Conservative& qc = states[c];
    const Conservative& qn = (*u_n_)[c];
    const Conservative qnm1 = (a2 != 0.0) ? (*u_nm1_)[c] : Conservative{0, 0, 0, 0, 0};
    ws.residual[c].mass += fac * (a0 * qc.rho + a1 * qn.rho + a2 * qnm1.rho);
    ws.residual[c].mx += fac * (a0 * qc.rho_u + a1 * qn.rho_u + a2 * qnm1.rho_u);
    ws.residual[c].my += fac * (a0 * qc.rho_v + a1 * qn.rho_v + a2 * qnm1.rho_v);
    ws.residual[c].mz += fac * (a0 * qc.rho_w + a1 * qn.rho_w + a2 * qnm1.rho_w);
    ws.residual[c].energy += fac * (a0 * qc.rho_E + a1 * qn.rho_E + a2 * qnm1.rho_E);
    ws.cell_diag_add[c] += fac * a0;
  }
  return dt_min;
}

}  // namespace rans
