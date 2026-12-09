// ============================================================================
// ① 役割 (Role):
//    Matrix-free Newton-Krylov（PTC + SER + FD/CD 方向微分 + 線探索）時間進行法の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - ser_next_cfl(), eisenstat_walker_eta()
//    - NewtonKrylovIntegrator::step(): Line-SGS 前処理付き GMRES 求解および正値保存線探索
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.5
// ============================================================================
#include "rans/time/newton_krylov_integrator.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>

#include "rans/core/parallel_for.hpp"
#include "rans/core/profiler.hpp"
#include "rans/time/line_sgs_preconditioner.hpp"

namespace rans {
namespace {

constexpr int kNV = 5;

void pack_residual(const std::vector<Flux5>& r, std::vector<double>& out) {
  const std::size_t n = r.size();
  out.resize(n * kNV);
  parallel_for(0, static_cast<long long>(n), [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    out[kNV * c + 0] = r[c].mass;
    out[kNV * c + 1] = r[c].mx;
    out[kNV * c + 2] = r[c].my;
    out[kNV * c + 3] = r[c].mz;
    out[kNV * c + 4] = r[c].energy;
  });
}

void add_direction(const StateField& base, double a, std::span<const double> d,
                   StateField& out) {
  const std::size_t n = base.size();
  out.resize(n);
  parallel_for(0, static_cast<long long>(n), [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    out[c].rho = base[c].rho + a * d[kNV * c + 0];
    out[c].rho_u = base[c].rho_u + a * d[kNV * c + 1];
    out[c].rho_v = base[c].rho_v + a * d[kNV * c + 2];
    out[c].rho_w = base[c].rho_w + a * d[kNV * c + 3];
    out[c].rho_E = base[c].rho_E + a * d[kNV * c + 4];
  });
}

bool all_admissible(const StateField& u, const IdealGas& gas) {
  for (std::size_t c = 0; c < u.size(); ++c) {
    try {
      (void)gas.to_primitive(u[c], static_cast<long long>(c));
    } catch (const SolverError&) {
      return false;
    }
  }
  return true;
}

void add_ptc_diagonal(std::vector<double>& product, std::span<const double> physical_step,
                      std::span<const double> row_weight,
                      const std::vector<double>& cell_diagonal, double ptc_diag) {
  if (!(ptc_diag > 0.0)) return;
  parallel_for(0, static_cast<long long>(row_weight.size()), [&](long long ci) {
    const std::size_t cell = static_cast<std::size_t>(ci);
    const double shift = row_weight[cell] * cell_diagonal[cell] * ptc_diag;
    for (int k = 0; k < kNV; ++k) {
      const std::size_t i = kNV * cell + static_cast<std::size_t>(k);
      product[i] += shift * physical_step[i];
    }
  });
}

double relative_system_residual(std::span<const double> rhs,
                                std::vector<double>& scaled_jac_step,
                                std::span<const double> physical_step,
                                std::span<const double> row_weight,
                                const std::vector<double>& cell_diagonal,
                                double ptc_diag) {
  add_ptc_diagonal(scaled_jac_step, physical_step, row_weight, cell_diagonal, ptc_diag);
  double num = 0.0, den = 0.0;
  for (std::size_t i = 0; i < rhs.size(); ++i) {
    const double r = rhs[i] - scaled_jac_step[i];
    num += r * r;
    den += rhs[i] * rhs[i];
  }
  return den > 0.0 ? std::sqrt(num / den) : 0.0;
}

}  // namespace

double ser_next_cfl(double residual0, double norm, double prev_norm,
                    double cfl0, double last_alpha, double& damping,
                    double power, double cfl_max, double prev_cfl,
                    double max_growth) {
  if (!(cfl0 > 0.0)) return 0.0;
  if (norm > prev_norm) {
    damping = std::fmax(0.1, damping * 0.25);
  } else if (last_alpha >= 0.5 && norm < 0.8 * prev_norm) {
    damping = std::fmin(1.0, damping * 1.25);
  }
  const double ratio = residual0 / std::fmax(norm, 1e-300);
  double cfl = std::fmax(damping * cfl0, damping * cfl0 * std::pow(ratio, power));
  if (prev_cfl > 0.0) {
    if (last_alpha < 0.25) {
      cfl = prev_cfl;
    } else {
      if (norm < prev_norm && prev_norm > 0.0) {
        const double grown =
            prev_cfl * std::pow(prev_norm / std::fmax(norm, 1e-300), power);
        cfl = std::fmax(cfl, grown);
      }
      cfl = std::fmax(prev_cfl, cfl);
      if (max_growth > 0.0) cfl = std::fmin(cfl, max_growth * prev_cfl);
    }
  }
  const double cfl_floor =
      std::fmin(cfl_max, std::fmax(std::fmin(cfl0, 2.0), 0.1 * cfl0));
  return std::fmin(cfl_max, std::fmax(cfl_floor, cfl));
}

double eisenstat_walker_eta(double norm, double prev_norm, double gamma,
                            double alpha_ew, double eta_min, double eta_max) {
  if (!(prev_norm > 0.0) || !(norm >= 0.0) || !std::isfinite(norm) ||
      !std::isfinite(prev_norm)) {
    return eta_max;
  }
  const double ratio = norm / prev_norm;
  const double eta = gamma * std::pow(ratio, alpha_ew);
  return std::fmin(eta_max, std::fmax(eta_min, eta));
}

NewtonKrylovIntegrator::NewtonKrylovIntegrator(
    NewtonKrylovConfig cfg, std::unique_ptr<NewtonPreconditioner> precond)
    : cfg_(cfg),
      precond_(precond ? std::move(precond) : std::make_unique<LineSgsPreconditioner>()) {
  // Task 9 (opt-in): 前処理器が LineSgsPreconditioner のときだけ列並列を有効化。
  // BlockJacobi フォールバック（非構造）やそれ以外の前処理器には影響しない。
  if (cfg_.line_parallel) {
    if (auto* ls = dynamic_cast<LineSgsPreconditioner*>(precond_.get())) {
      ls->set_parallel_columns(true);
    }
  }
}

void NewtonKrylovIntegrator::begin_run() {
  residual0_ = -1.0;
  prev_norm_ = 0.0;
  last_alpha_ = 1.0;
  ser_damping_ = 1.0;
  prev_cfl_ = 0.0;
  last_lin_res_ = 0.0;
  last_gmres_matvecs_ = 0;
  total_gmres_matvecs_ = 0;
  matvecs_max_step_ = 0;
  ew_etas_.clear();
  ew_eta_min_ = 0.0;
  ew_eta_max_ = 0.0;
  precond_apply_s_ = 0.0;
}

double NewtonKrylovIntegrator::ew_eta_median() const {
  if (ew_etas_.empty()) return 0.0;
  std::vector<double> sorted = ew_etas_;
  std::sort(sorted.begin(), sorted.end());
  const std::size_t n = sorted.size();
  return (n % 2 == 1) ? sorted[n / 2] : 0.5 * (sorted[n / 2 - 1] + sorted[n / 2]);
}

StepStatus NewtonKrylovIntegrator::step(const Mesh& mesh, const IdealGas& gas,
                                        ResidualEvaluator& eq, StateField& states,
                                        ResidualWorkspace& ws) {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (states.size() != nc) {
    throw SolverError(ErrCode::CountMismatch, "state count mismatch in NewtonKrylovIntegrator");
  }
  if (cached_mesh_ != &mesh || cached_cells_ != mesh.n_cells) {
    cached_mesh_ = &mesh;
    cached_cells_ = mesh.n_cells;
    row_w_.resize(nc);
    for (std::size_t c = 0; c < nc; ++c) {
      row_w_[c] = std::sqrt(mesh.cell_inv_volume[c]);
    }
    if (residual0_ < 0.0) begin_run();
  }

  ws.resize(mesh.n_cells, static_cast<long long>(mesh.faces.size()));
  probe_ws_.resize(mesh.n_cells, static_cast<long long>(mesh.faces.size()));

  StepStatus status;
  status.local_time = eq.is_local_time();

  try {
    eq.evaluate(mesh, gas, states, ws);
    gas.to_primitive_batch(states, prim_);
  } catch (const SolverError& e) {
    status.aborted = true;
    status.abort_detail = e.what();
    return status;
  }

  const double norm = ws.l2_norm(mesh);
  status.residual_l2 = norm;
  status.dt_min = ws.cell_dt[0];
  status.dt_max = ws.cell_dt[0];
  for (std::size_t c = 0; c < nc; ++c) {
    status.dt_min = std::fmin(status.dt_min, ws.cell_dt[c]);
    status.dt_max = std::fmax(status.dt_max, ws.cell_dt[c]);
  }
  if (residual0_ < 0.0) {
    residual0_ = norm;
    prev_norm_ = norm;
  }
  if (norm == 0.0 || residual0_ == 0.0) {
    status.post_residual_l2 = norm;
    return status;
  }

  double scale[kNV] = {0.0, 0.0, 0.0, 0.0, 0.0};
  for (const Conservative& c : states) {
    const double u[kNV] = {c.rho, c.rho_u, c.rho_v, c.rho_w, c.rho_E};
    for (int k = 0; k < kNV; ++k) scale[k] = std::fmax(scale[k], std::fabs(u[k]));
  }
  for (int k = 0; k < kNV; ++k) {
    if (!(scale[k] > 0.0)) scale[k] = 1.0;
  }

  pack_residual(ws.residual, rbase_);
  b_.resize(rbase_.size());
  for (std::size_t c = 0; c < nc; ++c) {
    for (int k = 0; k < kNV; ++k) {
      b_[kNV * c + static_cast<std::size_t>(k)] =
          -rbase_[kNV * c + static_cast<std::size_t>(k)] * row_w_[c];
    }
  }

  const std::vector<double>* mu_eff = eq.cell_mu_eff();
  const std::vector<double>* kappa_eff = eq.cell_kappa_eff();

  double cfl_override = 0.0;
  bool force_cd_retry = false;
  int consecutive_rejects = 0;

  while (true) {
    double cfl_used = 0.0;
    double ptc_diag = 0.0;
    if (cfg_.ptc_fix > 0.0) {
      cfl_used = cfg_.ptc_fix;
      ptc_diag = 1.0 / cfg_.ptc_fix;
    } else if (cfg_.ptc_cfl0 > 0.0) {
      if (cfl_override > 0.0) {
        cfl_used = cfl_override;
        cfl_override = 0.0;
      } else {
        cfl_used = ser_next_cfl(residual0_, norm, prev_norm_, cfg_.ptc_cfl0,
                                last_alpha_, ser_damping_, cfg_.ser_power,
                                cfg_.cfl_max, prev_cfl_, cfg_.ser_max_growth);
      }
      ptc_diag = (cfl_used > 0.0) ? (1.0 / cfl_used) : 0.0;
    }

    {
      ScopedPhaseTimer t("nk.precond_build");
      precond_->build(mesh, gas, states, prim_, mu_eff, kappa_eff, ptc_diag);
    }

    const bool use_cd =
        (cfg_.cd_mode == 1) || force_cd_retry ||
        (cfg_.cd_mode < 0 && ((norm / residual0_) < 1e-6 || last_lin_res_ > 0.5));
    if (PhaseProfiler::enabled()) {
      PhaseProfiler::instance().count("nk.linear_solves", 1);
      if (use_cd) PhaseProfiler::instance().count("nk.cd_solves", 1);
    }
    const double step_eps_rel = use_cd ? cfg_.eps_rel_cd : cfg_.eps_rel_fd;

    auto eval_j_dir = [&](std::span<const double> dir, std::vector<double>& out) -> bool {
      ScopedPhaseTimer t("nk.eval_j_dir");
      double amax = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        for (int k = 0; k < kNV; ++k) {
          amax = std::fmax(amax, std::fabs(dir[kNV * c + static_cast<std::size_t>(k)]) / scale[k]);
        }
      }
      if (amax == 0.0) {
        out.assign(dir.size(), 0.0);
        return true;
      }
      double eps = step_eps_rel / amax;
      for (int attempt = 0; attempt < 8; ++attempt) {
        add_direction(states, eps, dir, trial_p_);
        try {
          eq.evaluate_residual_only(mesh, gas, trial_p_, probe_ws_);
        } catch (const SolverError&) {
          eps *= 0.25;
          continue;
        }
        pack_residual(probe_ws_.residual, rp_);
        if (use_cd) {
          add_direction(states, -eps, dir, trial_m_);
          try {
            eq.evaluate_residual_only(mesh, gas, trial_m_, probe_ws_);
            pack_residual(probe_ws_.residual, rm_);
            out.resize(rp_.size());
            const double inv_2eps = 0.5 / eps;
            parallel_for(0, static_cast<long long>(nc), [&](long long ci) {
              const std::size_t c = static_cast<std::size_t>(ci);
              const double scale_c = inv_2eps * row_w_[c];
              for (int k = 0; k < kNV; ++k) {
                const std::size_t i = kNV * c + static_cast<std::size_t>(k);
                out[i] = (rp_[i] - rm_[i]) * scale_c;
              }
            });
            return true;
          } catch (const SolverError&) {
            if (attempt < 7) {
              eps *= 0.25;
              continue;
            }
          }
        }
        out.resize(rp_.size());
        const double inv_eps = 1.0 / eps;
        parallel_for(0, static_cast<long long>(nc), [&](long long ci) {
          const std::size_t c = static_cast<std::size_t>(ci);
          const double scale_c = inv_eps * row_w_[c];
          for (int k = 0; k < kNV; ++k) {
            const std::size_t i = kNV * c + static_cast<std::size_t>(k);
            out[i] = (rp_[i] - rbase_[i]) * scale_c;
          }
        });
        return true;
      }
      out.assign(dir.size(), 0.0);
      return false;
    };

    auto papply = [&](std::span<const double> v, std::vector<double>& out) {
      ScopedPhaseTimer t("nk.precond_apply");
      const auto t0 = std::chrono::steady_clock::now();
      precond_->apply_scaled(v, row_w_, scale, out, pre_scratch_);
      precond_apply_s_ += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };

    auto matvec = [&](std::span<const double> v, std::vector<double>& out) {
      papply(v, pv_);
      dxx_.resize(pv_.size());
      for (std::size_t c = 0; c < nc; ++c) {
        for (int k = 0; k < kNV; ++k) {
          const std::size_t idx = kNV * c + static_cast<std::size_t>(k);
          dxx_[idx] = scale[k] * pv_[idx];
        }
      }
      if (!eval_j_dir(dxx_, out)) return;
      add_ptc_diagonal(out, dxx_, row_w_, precond_->cell_diag(), ptc_diag);
    };

    GmresConfig gcfg = cfg_.gmres;
    if (cfg_.gmres_parallel) gcfg.parallel_reductions = true;
    if (cfg_.use_eisenstat_walker) {
      gcfg.tol = eisenstat_walker_eta(norm, prev_norm_);
      if (last_alpha_ < 1.0 || norm > 0.7 * prev_norm_ || consecutive_rejects > 0) {
        gcfg.tol = std::fmin(gcfg.tol, cfg_.gmres.tol);
      }
      ew_etas_.push_back(gcfg.tol);  // 記録は clamp 込みの実効線形 tol（S5.5 観測）
    }

    GmresResult gres;
    {
      ScopedPhaseTimer t("nk.gmres_solve");
      gres = gmres_.solve(b_, dx_, matvec, papply, gcfg);
    }
    if (PhaseProfiler::enabled()) {
      PhaseProfiler::instance().count("nk.gmres_matvecs", gres.matvecs);
    }
    last_gmres_matvecs_ = gres.matvecs;
    total_gmres_matvecs_ += gres.matvecs;
    matvecs_max_step_ = std::max(matvecs_max_step_, gres.matvecs);
    if (!ew_etas_.empty()) {
      const double e = ew_etas_.back();
      if (ew_eta_min_ == 0.0 && ew_eta_max_ == 0.0) {
        ew_eta_min_ = e;
        ew_eta_max_ = e;
      } else {
        ew_eta_min_ = std::fmin(ew_eta_min_, e);
        ew_eta_max_ = std::fmax(ew_eta_max_, e);
      }
    }
    for (std::size_t c = 0; c < nc; ++c) {
      for (int k = 0; k < kNV; ++k) {
        dx_[kNV * c + static_cast<std::size_t>(k)] *= scale[k];
      }
    }

    jdx_.assign(b_.size(), 0.0);
    eval_j_dir(dx_, jdx_);
    const double slope = -GmresSolver::dot(b_, jdx_);
    const double bn = GmresSolver::norm2(b_);
    const double jn = GmresSolver::norm2(jdx_);
    const double cos_slope = (bn > 0.0 && jn > 0.0) ? (slope / (bn * jn)) : 0.0;
    const double lin_res = relative_system_residual(
        b_, jdx_, dx_, row_w_, precond_->cell_diag(), ptc_diag);

    if (slope >= 0.0 && cfg_.ptc_fix <= 0.0 && cfg_.ptc_cfl0 > 0.0 &&
        cfl_used < std::fmin(1e8, cfg_.cfl_max) && consecutive_rejects < cfg_.max_rejects) {
      ++consecutive_rejects;
      ser_damping_ = 1.0;
      cfl_override = std::fmin(1e8, cfg_.cfl_max);
      last_alpha_ = 0.0;
      last_lin_res_ = lin_res;
      continue;
    }

    double alpha = 1.0;
    double best_alpha = 0.0;
    double best_norm = std::numeric_limits<double>::infinity();
    bool accepted = false;
    for (int it = 0; it < cfg_.max_line_search; ++it) {
      add_direction(states, alpha, dx_, trial_p_);
      if (!all_admissible(trial_p_, gas)) {
        alpha *= 0.5;
        continue;
      }
      try {
        eq.evaluate(mesh, gas, trial_p_, probe_ws_);
      } catch (const SolverError&) {
        alpha *= 0.5;
        continue;
      }
      const double nrm = probe_ws_.l2_norm(mesh);
      if (nrm < best_norm) {
        best_norm = nrm;
        best_alpha = alpha;
        best_states_.swap(trial_p_);
        accepted = true;
      }
      if (nrm <= (1.0 - 1e-4 * alpha) * norm) break;
      alpha *= 0.5;
    }

    const bool no_decrease = !accepted || best_norm >= norm;
    const double cfl_floor =
        std::fmax(std::fmin(cfg_.ptc_cfl0, 2.0), 0.1 * cfg_.ptc_cfl0);
    if (no_decrease && cfg_.ptc_fix <= 0.0 && cfg_.ptc_cfl0 > 0.0 &&
        consecutive_rejects < cfg_.max_rejects) {
      bool retry = false;
      if (!accepted) {
        if (cfl_used > cfl_floor) {
          ser_damping_ = std::fmax(0.1, ser_damping_ * 0.5);
          cfl_override = std::fmax(cfl_floor, 0.5 * cfl_used);
          retry = true;
        } else if (!use_cd && cfg_.cd_mode != 0) {
          force_cd_retry = true;
          cfl_override = cfl_used;
          retry = true;
        }
      } else if (cfl_used < std::fmin(1e8, cfg_.cfl_max)) {
        ser_damping_ = 1.0;
        cfl_override = std::fmin(1e8, cfg_.cfl_max);
        retry = true;
      } else if (!use_cd && cfg_.cd_mode != 0) {
        force_cd_retry = true;
        ser_damping_ = 1.0;
        cfl_override = std::fmin(1e8, cfg_.cfl_max);
        retry = true;
      } else if (cfl_used > cfg_.ptc_cfl0) {
        ser_damping_ = 1.0;
        const double factor = (cfl_used > 1e4) ? 0.01 : 0.1;
        cfl_override = std::fmax(cfg_.ptc_cfl0, factor * cfl_used);
        retry = true;
      }
      if (retry) {
        ++consecutive_rejects;
        last_alpha_ = 0.0;
        last_lin_res_ = lin_res;
        continue;
      }
    }

    if (no_decrease) {
      if (residual0_ > 0.0 && norm / residual0_ <= 1e-8) {
        status.post_residual_l2 = norm;
      } else {
        status.aborted = true;
        status.abort_detail = "Newton line search found no decreasing admissible step";
      }
      return status;
    }

    if (best_alpha < 0.25 && cos_slope > -0.1 && cfg_.ptc_fix <= 0.0 &&
        cfg_.ptc_cfl0 > 0.0 && cfl_used < 1e8) {
      prev_cfl_ = std::fmin(1e10, std::fmax(cfg_.ptc_cfl0, 2.0 * cfl_used));
    } else {
      prev_cfl_ = cfl_used;
    }

    states.swap(best_states_);
    prev_norm_ = norm;
    last_alpha_ = best_alpha;
    last_lin_res_ = lin_res;
    if (std::getenv("RANS_NK_TRACE")) {
      std::cerr << "  [NK] norm=" << norm << " post=" << best_norm
                << " cfl=" << cfl_used << " matvecs=" << gres.matvecs
                << " lin_res=" << lin_res << " cos=" << cos_slope
                << " alpha=" << best_alpha << " cd=" << use_cd
                << " rej=" << consecutive_rejects << "\n";
    }
    status.post_residual_l2 = best_norm;
    return status;
  }
}

}  // namespace rans
