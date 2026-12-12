// ============================================================================
// ① 役割 (Role):
//    CudaCoupledNewtonKrylovSolver の外部 Newton-PTC ループ・許容性判定・
//    バックトラッキング直線探索を実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CudaCoupledNewtonKrylovSolver::solve(): GPU 常駐連成 JFNK 求解
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3, §5
// ============================================================================
#include "cuda_coupled_nk_common.cuh"

namespace rans::cuda {
using namespace detail;
namespace {

__global__ void k_make_rhs_and_uscaled(int nc, int nv,
                                       const double* __restrict__ R0,
                                       const double* __restrict__ U,
                                       const double* __restrict__ row_scale,
                                       const double* __restrict__ cell_row_scale,
                                       const double* __restrict__ col_scale,
                                       double* __restrict__ rhs_hat,
                                       double* __restrict__ u_scaled_out) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  const int n_dof = nc * nv;
  if (idx >= n_dof) return;
  const int m = idx / nc;
  const int c = idx - m * nc;
  rhs_hat[idx] = -R0[idx] * row_scale[m] * cell_row_scale[c];
  u_scaled_out[idx] = U[idx] / col_scale[m];
}


__global__ void k_scale_du(int nc, int nv,
                           const double* __restrict__ x_hat,
                           const double* __restrict__ col_scale,
                           double* __restrict__ du) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  if (idx >= nc * nv) return;
  const int m = idx / nc;
  du[idx] = col_scale[m] * x_hat[idx];
}

__global__ void k_trial_update(int nc, int nv, double alpha, bool allow_neg_t0,
                               const double* __restrict__ U_base,
                               const double* __restrict__ du,
                               double* __restrict__ U_cand) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  const int n_dof = nc * nv;
  if (idx >= n_dof) return;
  double v = U_base[idx] + alpha * du[idx];
  const int m = idx / nc;
  if (m == 5 && !allow_neg_t0) {
    // Enforce positivity floor on non-negative turbulence scalar (SST k >= 1e-12, SA nu_hat >= 0)
    const double floor_val = (nv >= 7) ? 1.0e-12 : 0.0;
    if (v < floor_val) v = floor_val;
  }
  U_cand[idx] = v;
}

__global__ void k_check_admissible(int nc, int nv, double gamma, double max_rel_change,
                                   bool allow_neg_t0, bool allow_neg_t1,
                                   const double* __restrict__ U_base,
                                   const double* __restrict__ U_cand,
                                   int* __restrict__ ok_flag) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double rb = U_base[0 * nc + c];
  const double rc = U_cand[0 * nc + c];
  if (!isfinite(rc) || rc <= 0.0) {
    atomicExch(ok_flag, 0);
    return;
  }
  if (fabs(rc - rb) > max_rel_change * fmax(rb, 1.0e-30)) {
    atomicExch(ok_flag, 0);
    return;
  }

  const double ub = U_base[1 * nc + c] / rb;
  const double vb = U_base[2 * nc + c] / rb;
  const double wb = U_base[3 * nc + c] / rb;
  const double pb = (gamma - 1.0) * (U_base[4 * nc + c] - 0.5 * rb * (ub * ub + vb * vb + wb * wb));

  const double uc = U_cand[1 * nc + c] / rc;
  const double vc = U_cand[2 * nc + c] / rc;
  const double wc = U_cand[3 * nc + c] / rc;
  const double e_c = U_cand[4 * nc + c];
  const double pc = (gamma - 1.0) * (e_c - 0.5 * rc * (uc * uc + vc * vc + wc * wc));
  if (!isfinite(uc) || !isfinite(vc) || !isfinite(wc) || !isfinite(pc) || pc <= 0.0) {
    atomicExch(ok_flag, 0);
    return;
  }
  if (fabs(pc - pb) > max_rel_change * fmax(pb, 1.0e-30)) {
    atomicExch(ok_flag, 0);
    return;
  }

  if (nv >= 6) {
    const double t0 = U_cand[5 * nc + c];
    if (!isfinite(t0) || (!allow_neg_t0 && t0 < 0.0)) {
      atomicExch(ok_flag, 0);
      return;
    }
  }
  if (nv >= 7) {
    const double t1 = U_cand[6 * nc + c];
    if (!isfinite(t1) || (!allow_neg_t1 && t1 <= 0.0)) {
      atomicExch(ok_flag, 0);
      return;
    }
  }
}

}  // namespace

bool CudaCoupledNewtonKrylovSolver::check_admissible_on_device(const double* d_U_base,
                                                               const double* d_U_cand) const {
  int h_ok = 1;
  cuda_check(cudaMemcpy(d_admissible_, &h_ok, sizeof(int), cudaMemcpyHostToDevice),
             "init admissible");
  const int blk = 256;
  k_check_admissible<<<(nc_ + blk - 1) / blk, blk>>>(
      nc_, nv_, residual_.config().gamma, cfg_.max_rel_change, cfg_.allow_negative_turb0,
      cfg_.allow_negative_turb1, d_U_base, d_U_cand, d_admissible_);
  cuda_check(cudaMemcpy(&h_ok, d_admissible_, sizeof(int), cudaMemcpyDeviceToHost),
             "read admissible");
  return h_ok != 0;
}

CoupledNkReport CudaCoupledNewtonKrylovSolver::solve(StateField& states, TurbField* turb,
                                                     const DualTimeState* dual_time) {
  const auto t_total = Clock::now();
  CoupledNkReport rep{};

  prepare_dual_time_on_device(dual_time);
  upload_coupled_state(states, turb, d_U_);
  eval_coupled_on_device(d_U_, d_R0_, /*compute_dt=*/true, rep.residual_ms);
  compute_scaling_on_device(d_U_);

  rep.initial_residual = scaled_norm_on_device(d_R0_);
  rep.final_residual = rep.initial_residual;
  double cfl = cfg_.cfl0;
  rep.final_cfl = cfl;

  if (rep.initial_residual <= cfg_.residual_tol) {
    rep.converged = true;
    dual_time_active_ = false;
    rep.total_ms = elapsed_ms(t_total);
    return rep;
  }

  auto h = static_cast<cublasHandle_t>(cublas_handle_);
  const int blk = 256;
  const int grd_dof = (n_dof_ + blk - 1) / blk;

  const double inv_sqrt_nc = 1.0 / std::sqrt(static_cast<double>(nc_));
  int consec_nonmonotone = 0;
  for (int step = 0; step < cfg_.max_steps; ++step) {
    // Refresh Chisholm-Zingg scaling if turbulence amplitude shifts by >4x (e.g. ignition)
    if (ns_ > 0 && step > 0) {
      bool need_rescale = false;
      for (int m = 5; m < nv_; ++m) {
        double nrm = 0.0;
        cublas_check(cublasDnrm2(h, nc_, d_U_ + static_cast<std::size_t>(m) * nc_, 1, &nrm),
                     "rescale check");
        const double rms = std::max(nrm * inv_sqrt_nc, 1.0e-6);
        if (rms > 4.0 * col_scale_[m] || rms < 0.25 * col_scale_[m]) {
          need_rescale = true;
        }
      }
      if (need_rescale) {
        compute_scaling_on_device(d_U_);
      }
    }
    const double ptc_scale = residual_.config().cfl / std::max(cfl, 1.0e-12);

    build_precond_on_device(d_U_, d_R0_, cfl, rep.residual_ms, rep.precond_ms);

    k_make_rhs_and_uscaled<<<grd_dof, blk>>>(nc_, nv_, d_R0_, d_U_, d_row_scale_,
                                             d_cell_row_scale_, d_col_scale_,
                                             d_rhs_hat_, d_w_hat_);
    double u_scaled_norm = 0.0;
    cublas_check(cublasDnrm2(h, n_dof_, d_w_hat_, 1, &u_scaled_norm), "u_scaled_norm");

    double gmres_rel = 1.0;
    const int mv = solve_gmres_on_device(d_U_, d_R0_, d_rhs_hat_, d_x_hat_, ptc_scale,
                                         u_scaled_norm, rep.residual_ms, rep.precond_ms,
                                         rep.gmres_ms, gmres_rel);
    const bool gmres_conv = (gmres_rel <= cfg_.gmres_tol * 1.0001);
    rep.total_matvecs += mv;

    k_scale_du<<<grd_dof, blk>>>(nc_, nv_, d_x_hat_, d_col_scale_, d_du_);

    // Constrained PTC line search (reject severely unconverged Krylov steps to prevent state drift)
    const double cur_norm = scaled_norm_on_device(d_R0_);
    const bool allow_nonmonotone = gmres_conv && (cfg_.ptc_nonmonotone_ratio > 1.0);
    bool accepted = false;
    bool strict_decrease = false;
    bool has_ptc_adm = false;
    double ptc_alpha = 0.0;
    double ptc_norm = 1.0e300;
    double alpha = 1.0;
    double cand_norm = cur_norm;
    if (gmres_rel <= 0.25) {
      for (int ls = 0; ls < cfg_.max_line_search; ++ls) {
        // In PTC, do not backtrack to tiny alpha (< 0.25) chasing negligible strict decrease
        // when the full step (alpha=1) was already admissible within a mild bounded increase.
        if (has_ptc_adm && ptc_alpha >= 0.999 && ptc_norm <= 1.15 * cur_norm && alpha < 0.25) {
          break;
        }
        k_trial_update<<<grd_dof, blk>>>(nc_, nv_, alpha, cfg_.allow_negative_turb0,
                                         d_U_, d_du_, d_U_cand_);
        if (check_admissible_on_device(d_U_, d_U_cand_)) {
          eval_coupled_on_device(d_U_cand_, d_R_cand_, /*compute_dt=*/true, rep.residual_ms);
          cand_norm = scaled_norm_on_device(d_R_cand_);
          if (std::isfinite(cand_norm)) {
            if (cand_norm < cur_norm) {
              accepted = true;
              strict_decrease = true;
              break;
            }
            // Record the LARGEST admissible alpha within bounded non-monotone PTC tolerance
            if (!has_ptc_adm && allow_nonmonotone &&
                cand_norm <= cfg_.ptc_nonmonotone_ratio * cur_norm) {
              has_ptc_adm = true;
              ptc_alpha = alpha;
              ptc_norm = cand_norm;
            }
          }
        }
        alpha *= 0.5;
        ++rep.total_backtracks;
      }
    }

    if (!accepted && has_ptc_adm) {
      alpha = ptc_alpha;
      k_trial_update<<<grd_dof, blk>>>(nc_, nv_, alpha, cfg_.allow_negative_turb0,
                                       d_U_, d_du_, d_U_cand_);
      eval_coupled_on_device(d_U_cand_, d_R_cand_, /*compute_dt=*/true, rep.residual_ms);
      cand_norm = scaled_norm_on_device(d_R_cand_);
      accepted = std::isfinite(cand_norm);
    }

    if (cfg_.trace) {
      std::cerr << "  [GPU-NK] step=" << step << " cfl=" << cfl << " mv=" << mv
                << " rlin=" << gmres_rel << " cur=" << cur_norm
                << " cand=" << (accepted ? cand_norm : ptc_norm) << " alpha=" << alpha
                << " strict=" << strict_decrease << " acc=" << accepted << "\n";
    }
    if (accepted) {
      std::swap(d_U_, d_U_cand_);
      std::swap(d_R0_, d_R_cand_);
      ++rep.steps;
      rep.final_residual = cand_norm;
      consec_nonmonotone = strict_decrease ? 0 : (consec_nonmonotone + 1);

      if (strict_decrease && alpha >= 0.999 && gmres_conv &&
          mv <= (cfg_.gmres_max_iter * 2) / 3) {
        cfl = std::min(cfl * cfg_.cfl_growth, cfg_.cfl_max);
      } else if (!strict_decrease && alpha >= 0.999 && gmres_conv &&
                 mv <= std::max(4, cfg_.gmres_max_iter / 4) && cand_norm <= 1.05 * cur_norm) {
        // Advance CFL during easy bounded PTC transients (e.g., wake/turbulence front marching)
        cfl = std::min(cfl * cfg_.cfl_growth, cfg_.cfl_max);
      } else if (alpha < 0.25 || !gmres_conv) {
        cfl = std::max(cfl * cfg_.cfl_shrink, cfg_.cfl_min);
      }
      rep.final_cfl = cfl;

      const double rel_tol =
          (cfg_.inner_rel_tol > 0.0) ? cfg_.inner_rel_tol : cfg_.residual_tol;
      if (rep.final_residual <= cfg_.residual_tol ||
          rep.final_residual <= rel_tol * rep.initial_residual) {
        rep.converged = true;
        break;
      }
    } else {
      consec_nonmonotone = 0;
      cfl = std::max(cfl * cfg_.cfl_shrink, cfg_.cfl_min);
      rep.final_cfl = cfl;
      // Restore base primitives/eddy_visc inside residual_
      eval_coupled_on_device(d_U_, d_R0_, /*compute_dt=*/true, rep.residual_ms);
      if (cfl <= cfg_.cfl_min * (1.0 + 1.0e-12)) {
        rep.aborted = true;
        break;
      }
    }
  }

  cuda_check(cudaDeviceSynchronize(), "coupled solve final sync");
  download_coupled_state(d_U_, states, turb);
  dual_time_active_ = false;
  rep.total_ms = elapsed_ms(t_total);
  return rep;
}

}  // namespace rans::cuda
