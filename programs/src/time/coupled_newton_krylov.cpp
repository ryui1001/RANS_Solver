// ============================================================================
// ① 役割 (Role):
//    NV=5/6/7 完全連成 Matrix-Free JFNK ソルバの実装。
//    Chisholm-Zingg 変数スケーリング、Ceze-Fidkowski Constrained PTC、
//    Decoupled (5x5 Line-SGS + 乱流対角) および FullBlock (NVxNV 全結合ブロック)
//    前処理を提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CoupledNewtonKrylovSolver::solve()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/theory_redesign_reference.md §4 (W6-02)
//    - docs/redesign_traceability.md W6-02
// ============================================================================
#include "rans/time/coupled_newton_krylov.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <vector>

#include "rans/core/parallel_for.hpp"

namespace rans {
namespace {

constexpr int kMaxVars = 7;

void pack_state(int nv, long long n_cells, const StateField& states,
                const TurbField* turb, std::vector<double>& u) {
  const std::size_t nc = static_cast<std::size_t>(n_cells);
  u.resize(nc * static_cast<std::size_t>(nv));
  for (std::size_t c = 0; c < nc; ++c) {
    const std::size_t base = c * static_cast<std::size_t>(nv);
    u[base + 0] = states[c].rho;
    u[base + 1] = states[c].rho_u;
    u[base + 2] = states[c].rho_v;
    u[base + 3] = states[c].rho_w;
    u[base + 4] = states[c].rho_E;
    for (int s = 5; s < nv; ++s) {
      u[base + static_cast<std::size_t>(s)] = turb->scalar(s - 5)[c];
    }
  }
}

void unpack_state(int nv, long long n_cells, std::span<const double> u,
                  StateField& states, TurbField* turb) {
  const std::size_t nc = static_cast<std::size_t>(n_cells);
  for (std::size_t c = 0; c < nc; ++c) {
    const std::size_t base = c * static_cast<std::size_t>(nv);
    states[c].rho = u[base + 0];
    states[c].rho_u = u[base + 1];
    states[c].rho_v = u[base + 2];
    states[c].rho_w = u[base + 3];
    states[c].rho_E = u[base + 4];
    for (int s = 5; s < nv; ++s) {
      turb->scalar(s - 5)[c] = u[base + static_cast<std::size_t>(s)];
    }
  }
}

// セル別 NVxNV 連立一次方程式 A x = b を部分ピボット付きガウス消去で解く（NV <= 7）。
bool solve_small_block(int nv, const double* a_in, const double* b_in, double* x_out) {
  double a[kMaxVars][kMaxVars];
  double b[kMaxVars];
  for (int i = 0; i < nv; ++i) {
    b[i] = b_in[i];
    for (int j = 0; j < nv; ++j) {
      a[i][j] = a_in[i * nv + j];
    }
  }
  for (int k = 0; k < nv; ++k) {
    int piv = k;
    double best = std::abs(a[k][k]);
    for (int i = k + 1; i < nv; ++i) {
      const double v = std::abs(a[i][k]);
      if (v > best) {
        best = v;
        piv = i;
      }
    }
    if (!std::isfinite(best) || best < 1.0e-30) return false;
    if (piv != k) {
      for (int j = k; j < nv; ++j) std::swap(a[k][j], a[piv][j]);
      std::swap(b[k], b[piv]);
    }
    const double inv_piv = 1.0 / a[k][k];
    for (int i = k + 1; i < nv; ++i) {
      const double f = a[i][k] * inv_piv;
      for (int j = k + 1; j < nv; ++j) a[i][j] -= f * a[k][j];
      b[i] -= f * b[k];
    }
  }
  for (int i = nv - 1; i >= 0; --i) {
    double sum = b[i];
    for (int j = i + 1; j < nv; ++j) sum -= a[i][j] * x_out[j];
    x_out[i] = sum / a[i][i];
    if (!std::isfinite(x_out[i])) return false;
  }
  return true;
}

double compute_pressure(const IdealGas& gas, const Conservative& q) {
  if (!(q.rho > 0.0)) return -1.0;
  const double ke = 0.5 * (q.rho_u * q.rho_u + q.rho_v * q.rho_v + q.rho_w * q.rho_w) / q.rho;
  return (gas.gamma() - 1.0) * (q.rho_E - ke);
}

bool check_admissible(int nv, long long n_cells, const IdealGas& gas,
                      std::span<const double> u_cand, std::span<const double> u_base,
                      const CoupledJfnkConfig& cfg) {
  const std::size_t nc = static_cast<std::size_t>(n_cells);
  for (std::size_t c = 0; c < nc; ++c) {
    const std::size_t b = c * static_cast<std::size_t>(nv);
    for (int m = 0; m < nv; ++m) {
      if (!std::isfinite(u_cand[b + static_cast<std::size_t>(m)])) return false;
    }
    const Conservative q_cand{u_cand[b], u_cand[b + 1], u_cand[b + 2],
                              u_cand[b + 3], u_cand[b + 4]};
    const Conservative q_base{u_base[b], u_base[b + 1], u_base[b + 2],
                              u_base[b + 3], u_base[b + 4]};
    if (!(q_cand.rho > 0.0)) return false;
    const double p_cand = compute_pressure(gas, q_cand);
    const double p_base = compute_pressure(gas, q_base);
    if (!std::isfinite(p_cand) || !(p_cand > 0.0)) return false;
    if (std::abs(q_cand.rho - q_base.rho) > cfg.max_rel_change * q_base.rho) return false;
    if (p_base > 0.0 && std::abs(p_cand - p_base) > cfg.max_rel_change * p_base) return false;
    if (nv >= 6 && !cfg.allow_negative_turb0 && u_cand[b + 5] < 0.0) return false;
    if (nv >= 7 && !cfg.allow_negative_turb1 && !(u_cand[b + 6] > 0.0)) return false;
  }
  return true;
}

}  // namespace

CoupledNewtonKrylovSolver::CoupledNewtonKrylovSolver(CoupledJfnkConfig cfg)
    : cfg_(cfg), mean_precond_(PrecondOptions{}, true) {
  if (cfg_.n_vars < 5 || cfg_.n_vars > kMaxVars) {
    throw SolverError(ErrCode::InvalidParameter,
                      "CoupledNewtonKrylovSolver: n_vars must be 5, 6, or 7");
  }
  if (!(cfg_.cfl0 > 0.0) || !(cfg_.fd_eps > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter,
                      "CoupledNewtonKrylovSolver: cfl0 and fd_eps must be positive");
  }
}

CoupledJfnkReport CoupledNewtonKrylovSolver::solve(
    const Mesh& mesh, const IdealGas& gas, EquationSystem& eq,
    StateField& states, ScalarTransport* transport, TurbField* turb,
    const DualTimeState* dual_time) {
  const int nv = cfg_.n_vars;
  const int n_turb = nv - 5;
  if (n_turb > 0 && (transport == nullptr || turb == nullptr ||
                     turb->n_scalars() != n_turb)) {
    throw SolverError(ErrCode::CountMismatch,
                      "CoupledNewtonKrylovSolver: NV>5 requires matching ScalarTransport and TurbField");
  }
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const std::size_t n_dof = nc * static_cast<std::size_t>(nv);
  ws_.resize(mesh.n_cells, static_cast<long long>(mesh.faces.size()));
  prim_.resize(nc);
  mu_mol_buf_.assign(nc, 0.0);

  // Dual-Time Stepping (BDF1/BDF2) 履歴ソース項 S_hist = (V/dt)*(a1*q^n + a2*q^{n-1}) を事前構築。
  const bool dts_active = (dual_time != nullptr && dual_time->coeffs.active());
  const double dts_diag = dts_active ? dual_time->coeffs.diag_coeff() : 0.0;
  const bool dts_turb_rho = dts_active && dual_time->turb_density_weighted;
  std::vector<double> dts_hist_src;
  if (dts_active) {
    if (dual_time->u_n == nullptr || dual_time->u_n->size() != nc ||
        (dual_time->coeffs.alpha2 != 0.0 &&
         (dual_time->u_nm1 == nullptr || dual_time->u_nm1->size() != nc))) {
      throw SolverError(ErrCode::CountMismatch, "DualTimeState mean history size mismatch");
    }
    if (n_turb > 0 && (dual_time->turb_n == nullptr ||
                       (dual_time->coeffs.alpha2 != 0.0 && dual_time->turb_nm1 == nullptr))) {
      throw SolverError(ErrCode::CountMismatch, "DualTimeState turb history missing");
    }
    std::vector<double> u_n_pack, u_nm1_pack;
    pack_state(nv, mesh.n_cells, *dual_time->u_n, dual_time->turb_n, u_n_pack);
    if (dual_time->coeffs.alpha2 != 0.0) {
      pack_state(nv, mesh.n_cells, *dual_time->u_nm1, dual_time->turb_nm1, u_nm1_pack);
    }
    compute_dual_time_history_aos(nv, mesh.cell_volume, dual_time->coeffs, dts_turb_rho,
                                  u_n_pack, u_nm1_pack, dts_hist_src);
  }

  // 統一残差評価器: u -> R*(u) (長さ n_cells * NV)。
  auto eval_residual = [&](std::span<const double> u, std::vector<double>& r_out,
                           bool update_dt) {
    unpack_state(nv, mesh.n_cells, u, states, turb);
    if (update_dt) {
      eq.evaluate(mesh, gas, states, ws_);
    } else {
      eq.evaluate_residual_only(mesh, gas, states, ws_);
    }
    r_out.resize(n_dof);
    for (std::size_t c = 0; c < nc; ++c) {
      const std::size_t b = c * static_cast<std::size_t>(nv);
      const Flux5& r = ws_.residual[c];
      r_out[b + 0] = r.mass;
      r_out[b + 1] = r.mx;
      r_out[b + 2] = r.my;
      r_out[b + 3] = r.mz;
      r_out[b + 4] = r.energy;
    }
    if (n_turb > 0) {
      for (std::size_t c = 0; c < nc; ++c) {
        prim_[c] = gas.to_primitive(states[c]);
      }
      const std::span<const double> mu_mol =
          (eq.viscous() != nullptr) ? std::span<const double>(eq.viscous()->mu_mol())
                                    : std::span<const double>(mu_mol_buf_);
      for (int s = 0; s < n_turb; ++s) {
        const std::vector<double> r_s = transport->residual_cells(*turb, prim_, mu_mol, s);
        for (std::size_t c = 0; c < nc; ++c) {
          r_out[c * static_cast<std::size_t>(nv) + static_cast<std::size_t>(5 + s)] = r_s[c];
        }
      }
    }
    if (dts_active) {
      add_dual_time_residual_aos(nv, mesh.cell_volume, dts_diag, dts_turb_rho, u, dts_hist_src,
                                 r_out);
    }
  };

  // Chisholm-Zingg (2009) 物理変数スケーリング S_col / S_row (= S_col^{-1}):
  // 各方程式の残差 R_m は [Q_m]·V/t の次元を持つため、S_row[m] = 1/S_col[m] とすることで
  // 初期残差が零の成分（一様流の連続式や 2D の z 運動量）でも条件数が発散しない。
  std::array<double, kMaxVars> col_scale{};
  std::array<double, kMaxVars> row_scale{};
  auto compute_scaling = [&](std::span<const double> u) {
    std::array<double, kMaxVars> urms{};
    for (int m = 0; m < nv; ++m) {
      double u2 = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        const double uv = u[c * static_cast<std::size_t>(nv) + static_cast<std::size_t>(m)];
        u2 += uv * uv;
      }
      urms[static_cast<std::size_t>(m)] = std::sqrt(u2 / static_cast<double>(nc));
    }
    const double mom_u = std::max(
        std::sqrt(urms[1] * urms[1] + urms[2] * urms[2] + urms[3] * urms[3]),
        std::max(urms[0], 1.0e-6));
    col_scale[0] = std::max(urms[0], 1.0e-6);
    col_scale[1] = mom_u;
    col_scale[2] = mom_u;
    col_scale[3] = mom_u;
    col_scale[4] = std::max(urms[4], 1.0e-6);
    for (int m = 5; m < nv; ++m) {
      col_scale[static_cast<std::size_t>(m)] =
          std::max(urms[static_cast<std::size_t>(m)], 1.0e-6);
    }
    for (int m = 0; m < nv; ++m) {
      row_scale[static_cast<std::size_t>(m)] = 1.0 / col_scale[static_cast<std::size_t>(m)];
    }
  };

  auto scaled_norm = [&](std::span<const double> r) -> double {
    double s2 = 0.0;
    for (std::size_t c = 0; c < nc; ++c) {
      const std::size_t b = c * static_cast<std::size_t>(nv);
      for (int m = 0; m < nv; ++m) {
        const double v = r[b + static_cast<std::size_t>(m)] *
                         row_scale[static_cast<std::size_t>(m)];
        s2 += v * v;
      }
    }
    return std::sqrt(s2 / static_cast<double>(n_dof));
  };

  std::vector<double> u, r_base, u_probe, r_probe, rhs_scaled, x_scaled, du, u_cand, r_cand;
  std::vector<double> ptc_vol_over_dt(nc, 0.0);
  std::vector<double> turb_diag;  // Decoupled モード用乱流対角
  std::vector<double> full_blocks;  // FullBlock モード用 (nc * nv * nv)
  std::vector<double> mean_rhs, mean_out;

  pack_state(nv, mesh.n_cells, states, turb, u);
  eval_residual(u, r_base, /*update_dt=*/true);
  compute_scaling(u);

  CoupledJfnkReport rep{};
  rep.initial_residual = scaled_norm(r_base);
  rep.final_residual = rep.initial_residual;
  double cfl = cfg_.cfl0;
  rep.final_cfl = cfl;

  if (rep.initial_residual <= cfg_.residual_tol) {
    rep.converged = true;
    return rep;
  }

  for (int step = 0; step < cfg_.max_steps; ++step) {
    // 1. 擬似時間対角 V_c / Δt_c（ws_.cell_dt は TimeTerm の CFL 基準値、現在 cfl を乗じる）。
    for (std::size_t c = 0; c < nc; ++c) {
      const double dt_base = (ws_.cell_dt[c] > 0.0) ? ws_.cell_dt[c] : 1.0e-4;
      const double dt_c = dt_base * cfl;
      ptc_vol_over_dt[c] = mesh.cell_volume[c] / std::max(dt_c, 1.0e-30);
    }

    // 2. 前処理の構築（Decoupled vs FullBlock）。
    for (std::size_t c = 0; c < nc; ++c) {
      prim_[c] = gas.to_primitive(states[c]);
    }
    if (cfg_.precond_mode == CoupledPrecondMode::Decoupled) {
      mean_precond_.build(mesh, gas, states, prim_, eq.cell_mu_eff(), eq.cell_kappa_eff(),
                          1.0 / std::max(cfl, 1.0e-6));
      turb_diag.assign(nc * static_cast<std::size_t>(n_turb), 1.0);
      for (int s = 0; s < n_turb; ++s) {
        const double eps_s = cfg_.fd_eps * col_scale[static_cast<std::size_t>(5 + s)];
        u_probe = u;
        for (std::size_t c = 0; c < nc; ++c) {
          u_probe[c * static_cast<std::size_t>(nv) + static_cast<std::size_t>(5 + s)] += eps_s;
        }
        eval_residual(u_probe, r_probe, false);
        for (std::size_t c = 0; c < nc; ++c) {
          const std::size_t idx =
              c * static_cast<std::size_t>(nv) + static_cast<std::size_t>(5 + s);
          const double dR_du = (r_probe[idx] - r_base[idx]) / eps_s;
          const double diag = ptc_vol_over_dt[c] + std::max(dR_du, 0.0);
          turb_diag[c * static_cast<std::size_t>(n_turb) + static_cast<std::size_t>(s)] =
              std::max(diag, 1.0e-12);
        }
      }
      unpack_state(nv, mesh.n_cells, u, states, turb);
    } else {
      // FullBlock: バッチ列摂動 (NV 回の残差評価のみ) でセル別 NVxNV 全結合ブロックを構築。
      full_blocks.assign(nc * static_cast<std::size_t>(nv * nv), 0.0);
      for (int j = 0; j < nv; ++j) {
        const double eps_j = cfg_.fd_eps * col_scale[static_cast<std::size_t>(j)];
        u_probe = u;
        for (std::size_t c = 0; c < nc; ++c) {
          u_probe[c * static_cast<std::size_t>(nv) + static_cast<std::size_t>(j)] += eps_j;
        }
        eval_residual(u_probe, r_probe, false);
        for (std::size_t c = 0; c < nc; ++c) {
          const std::size_t cb = c * static_cast<std::size_t>(nv);
          const std::size_t mb = c * static_cast<std::size_t>(nv * nv);
          for (int i = 0; i < nv; ++i) {
            double val = (r_probe[cb + static_cast<std::size_t>(i)] -
                          r_base[cb + static_cast<std::size_t>(i)]) / eps_j;
            if (i == j) val += ptc_vol_over_dt[c];
            full_blocks[mb + static_cast<std::size_t>(i * nv + j)] = val;
          }
        }
      }
      unpack_state(nv, mesh.n_cells, u, states, turb);
    }

    // 3. スケーリング済み右辺 b = -S_row R(u) と JFNK 行列ベクトル積・前処理適用器。
    rhs_scaled.resize(n_dof);
    double u_scaled_norm2 = 0.0;
    for (std::size_t c = 0; c < nc; ++c) {
      const std::size_t b = c * static_cast<std::size_t>(nv);
      for (int m = 0; m < nv; ++m) {
        rhs_scaled[b + static_cast<std::size_t>(m)] =
            -r_base[b + static_cast<std::size_t>(m)] *
            row_scale[static_cast<std::size_t>(m)];
        const double us = u[b + static_cast<std::size_t>(m)] /
                          col_scale[static_cast<std::size_t>(m)];
        u_scaled_norm2 += us * us;
      }
    }
    const double u_scaled_norm = std::sqrt(u_scaled_norm2);

    std::vector<double> pv_hat;
    auto precond_apply = [&](std::span<const double> r_hat, std::vector<double>& z_hat) {
      z_hat.resize(n_dof);
      if (cfg_.precond_mode == CoupledPrecondMode::Decoupled) {
        mean_rhs.resize(nc * 5);
        for (std::size_t c = 0; c < nc; ++c) {
          const std::size_t b = c * static_cast<std::size_t>(nv);
          for (int m = 0; m < 5; ++m) {
            mean_rhs[c * 5 + static_cast<std::size_t>(m)] =
                r_hat[b + static_cast<std::size_t>(m)] /
                row_scale[static_cast<std::size_t>(m)];
          }
        }
        mean_precond_.apply_raw(mean_rhs, mean_out);
        for (std::size_t c = 0; c < nc; ++c) {
          const std::size_t b = c * static_cast<std::size_t>(nv);
          for (int m = 0; m < 5; ++m) {
            z_hat[b + static_cast<std::size_t>(m)] =
                mean_out[c * 5 + static_cast<std::size_t>(m)] /
                col_scale[static_cast<std::size_t>(m)];
          }
          for (int s = 0; s < n_turb; ++s) {
            const int m = 5 + s;
            const double r_phys =
                r_hat[b + static_cast<std::size_t>(m)] /
                row_scale[static_cast<std::size_t>(m)];
            const double d =
                turb_diag[c * static_cast<std::size_t>(n_turb) + static_cast<std::size_t>(s)];
            z_hat[b + static_cast<std::size_t>(m)] =
                (r_phys / d) / col_scale[static_cast<std::size_t>(m)];
          }
        }
      } else {
        double rhs_c[kMaxVars];
        double sol_c[kMaxVars];
        for (std::size_t c = 0; c < nc; ++c) {
          const std::size_t b = c * static_cast<std::size_t>(nv);
          for (int m = 0; m < nv; ++m) {
            rhs_c[m] = r_hat[b + static_cast<std::size_t>(m)] /
                       row_scale[static_cast<std::size_t>(m)];
          }
          const double* mat_c =
              full_blocks.data() + c * static_cast<std::size_t>(nv * nv);
          if (!solve_small_block(nv, mat_c, rhs_c, sol_c)) {
            for (int m = 0; m < nv; ++m) {
              const double d = mat_c[m * nv + m];
              sol_c[m] = (std::abs(d) > 1.0e-30) ? (rhs_c[m] / d) : 0.0;
            }
          }
          for (int m = 0; m < nv; ++m) {
            z_hat[b + static_cast<std::size_t>(m)] =
                sol_c[m] / col_scale[static_cast<std::size_t>(m)];
          }
        }
      }
    };

    // GmresSolver は右前処理 (A P^{-1}) y = b を解くため matvec 内で P^{-1} を適用する。
    auto matvec = [&](std::span<const double> v_hat, std::vector<double>& y_out) {
      precond_apply(v_hat, pv_hat);
      const double v_norm = GmresSolver::norm2(pv_hat);
      y_out.assign(n_dof, 0.0);
      if (v_norm < 1.0e-30) return;
      const double eps = cfg_.fd_eps * std::sqrt(1.0 + u_scaled_norm) / v_norm;
      u_probe.resize(n_dof);
      for (std::size_t c = 0; c < nc; ++c) {
        const std::size_t b = c * static_cast<std::size_t>(nv);
        for (int m = 0; m < nv; ++m) {
          u_probe[b + static_cast<std::size_t>(m)] =
              u[b + static_cast<std::size_t>(m)] +
              eps * col_scale[static_cast<std::size_t>(m)] *
                  pv_hat[b + static_cast<std::size_t>(m)];
        }
      }
      eval_residual(u_probe, r_probe, false);
      for (std::size_t c = 0; c < nc; ++c) {
        const std::size_t b = c * static_cast<std::size_t>(nv);
        const double ptc = ptc_vol_over_dt[c];
        for (int m = 0; m < nv; ++m) {
          const double dv_phys =
              col_scale[static_cast<std::size_t>(m)] *
              pv_hat[b + static_cast<std::size_t>(m)];
          const double jv = (r_probe[b + static_cast<std::size_t>(m)] -
                             r_base[b + static_cast<std::size_t>(m)]) / eps;
          y_out[b + static_cast<std::size_t>(m)] =
              row_scale[static_cast<std::size_t>(m)] * (ptc * dv_phys + jv);
        }
      }
    };

    x_scaled.assign(n_dof, 0.0);
    const GmresResult gres = gmres_.solve(rhs_scaled, x_scaled, matvec, precond_apply, cfg_.gmres);
    rep.total_gmres_matvecs += gres.matvecs;

    // 物理増分 Δu = S_col x̂。
    du.resize(n_dof);
    for (std::size_t c = 0; c < nc; ++c) {
      const std::size_t b = c * static_cast<std::size_t>(nv);
      for (int m = 0; m < nv; ++m) {
        du[b + static_cast<std::size_t>(m)] =
            col_scale[static_cast<std::size_t>(m)] *
            x_scaled[b + static_cast<std::size_t>(m)];
      }
    }

    // 4. Ceze-Fidkowski Constrained PTC 線探索（正値・相対変化上限 + 残差厳格減少）。
    const double cur_norm = scaled_norm(r_base);
    double alpha = 1.0;
    bool accepted = false;
    u_cand.resize(n_dof);
    for (int ls = 0; ls < cfg_.max_line_search; ++ls) {
      for (std::size_t i = 0; i < n_dof; ++i) u_cand[i] = u[i] + alpha * du[i];
      if (check_admissible(nv, mesh.n_cells, gas, u_cand, u, cfg_)) {
        eval_residual(u_cand, r_cand, true);
        const double cand_norm = scaled_norm(r_cand);
        if (std::isfinite(cand_norm) && cand_norm < cur_norm) {
          u.swap(u_cand);
          r_base.swap(r_cand);
          rep.final_residual = cand_norm;
          accepted = true;
          break;
        }
      }
      alpha *= 0.5;
      ++rep.total_backtracks;
    }

    if (!accepted) {
      // ステップ却下: 状態を元へ戻し CFL を縮小して再試行。
      unpack_state(nv, mesh.n_cells, u, states, turb);
      cfl = std::max(cfg_.cfl_min, cfl * cfg_.cfl_shrink);
      rep.final_cfl = cfl;
      if (cfl <= cfg_.cfl_min * (1.0 + 1.0e-12)) {
        rep.aborted = true;
        break;
      }
      continue;
    }

    ++rep.steps;
    if (alpha >= 0.999) {
      cfl = std::min(cfg_.cfl_max, cfl * cfg_.cfl_growth);
    } else if (alpha < 0.5) {
      cfl = std::max(cfg_.cfl_min, cfl * cfg_.cfl_shrink);
    }
    rep.final_cfl = cfl;

    const double rel_tol = (cfg_.inner_rel_tol > 0.0) ? cfg_.inner_rel_tol : cfg_.residual_tol;
    if (rep.final_residual <= cfg_.residual_tol ||
        rep.final_residual <= rel_tol * rep.initial_residual) {
      rep.converged = true;
      break;
    }
  }

  unpack_state(nv, mesh.n_cells, u, states, turb);
  return rep;
}

}  // namespace rans
