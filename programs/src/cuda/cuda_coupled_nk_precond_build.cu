// ============================================================================
// ① 役割 (Role):
//    CudaCoupledNewtonKrylovSolver の前処理器構築（Decoupled / CoupledLineSgs /
//    FullBlock）および乱流対角ヤコビアン組立カーネルを実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CudaCoupledNewtonKrylovSolver::build_precond_on_device()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3, §5
// ============================================================================
#include "cuda_coupled_nk_common.cuh"

namespace rans::cuda {
using namespace detail;
namespace {

__global__ void k_perturb_single_var(int nc, int var_idx, double eps_j,
                                     double* __restrict__ U_probe) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  U_probe[var_idx * nc + c] += eps_j;
}

__device__ inline void scalar_face_coeff(int c, int nb, int f, double sign, int nc, int s,
                                         bool is_sst,
                                         const double* __restrict__ f_nx,
                                         const double* __restrict__ f_ny,
                                         const double* __restrict__ f_nz,
                                         const double* __restrict__ f_area,
                                         const double* __restrict__ f_do,
                                         const double* __restrict__ f_dn,
                                         const double* __restrict__ prim,
                                         const double* __restrict__ mu_mol,
                                         const double* __restrict__ phi_s,
                                         const double* __restrict__ diff_cell,
                                         double& diag_add, double& off_val) {
  const double uf = 0.5 * (prim[1 * nc + c] + prim[1 * nc + nb]);
  const double vf = 0.5 * (prim[2 * nc + c] + prim[2 * nc + nb]);
  const double wf = 0.5 * (prim[3 * nc + c] + prim[3 * nc + nb]);
  const double area = f_area[f];
  const double un = sign * (uf * f_nx[f] + vf * f_ny[f] + wf * f_nz[f]);
  const double dist = fmax(f_do[f] + f_dn[f], 1.0e-30);
  double mdot = 0.0;
  double diff = 0.0;
  if (!is_sst) {
    const double rho_c = fmax(prim[0 * nc + c], 1.0e-12);
    const double rho_n = fmax(prim[0 * nc + nb], 1.0e-12);
    const double nu_f = 0.5 * (mu_mol[c] / rho_c + mu_mol[nb] / rho_n);
    const double nh_f = fmax(0.5 * (phi_s[c] + phi_s[nb]), 0.0);
    mdot = un * area;
    diff = ((nu_f + nh_f) / (2.0 / 3.0)) * (area / dist);
  } else {
    const double rho_f = 0.5 * (fmax(prim[0 * nc + c], 1.0e-12) + fmax(prim[0 * nc + nb], 1.0e-12));
    const double df = 0.5 * (diff_cell[s * nc + c] + diff_cell[s * nc + nb]);
    mdot = rho_f * un * area;
    diff = df * (area / dist);
  }
  diag_add = fmax(mdot, 0.0) + diff;
  off_val = fmin(mdot, 0.0) - diff;
}

__global__ void k_add_dual_time_turb_only(int nc, int ns, double alpha0_over_dt,
                                          bool turb_density_weighted,
                                          const double* __restrict__ cell_vol,
                                          const double* __restrict__ rho_base,
                                          const double* __restrict__ phi_probe,
                                          const double* __restrict__ hist_src_turb,
                                          double* __restrict__ R_turb) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  const int n_tot = nc * ns;
  if (idx >= n_tot) return;
  const int s = idx / nc;
  const int c = idx - s * nc;
  const double w = turb_density_weighted ? rho_base[c] : 1.0;
  R_turb[idx] += cell_vol[c] * alpha0_over_dt * w * phi_probe[idx] + hist_src_turb[idx];
}

__global__ void k_build_turb_line_sgs(
    int nc, int s, int nnz_off, bool is_sst, double ptc_scale, double phys_diag,
    const double* __restrict__ cell_vol, const double* __restrict__ dt,
    const double* __restrict__ prim, const double* __restrict__ mu_mol,
    const double* __restrict__ phi_s, const double* __restrict__ lam,
    const double* __restrict__ diff_cell,
    const int* __restrict__ ym_face, const int* __restrict__ ym_nb, const double* __restrict__ ym_sign,
    const int* __restrict__ yp_face, const int* __restrict__ yp_nb, const double* __restrict__ yp_sign,
    const int* __restrict__ off_ptr, const int* __restrict__ off_face,
    const int* __restrict__ off_nb, const double* __restrict__ off_sign,
    const double* __restrict__ f_nx, const double* __restrict__ f_ny,
    const double* __restrict__ f_nz, const double* __restrict__ f_area,
    const double* __restrict__ f_do, const double* __restrict__ f_dn,
    double* __restrict__ diag_out, double* __restrict__ lower_out,
    double* __restrict__ upper_out, double* __restrict__ off_out) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double vol = cell_vol[c];
  const double w_phys = is_sst ? fmax(prim[0 * nc + c], 1.0e-12) : 1.0;
  double d = ptc_scale * (vol / fmax(dt[c], 1.0e-30)) + phys_diag * vol * w_phys;
  if (lam != nullptr) {
    d += vol * fmax(lam[s * nc + c], 0.0);
  }
  double lo = 0.0, hi = 0.0;
  const int fm = ym_face[c];
  if (fm >= 0 && ym_nb[c] >= 0) {
    double da = 0.0, ov = 0.0;
    scalar_face_coeff(c, ym_nb[c], fm, ym_sign[c], nc, s, is_sst, f_nx, f_ny, f_nz, f_area,
                      f_do, f_dn, prim, mu_mol, phi_s, diff_cell, da, ov);
    d += da;
    lo = ov;
  }
  const int fp = yp_face[c];
  if (fp >= 0 && yp_nb[c] >= 0) {
    double da = 0.0, ov = 0.0;
    scalar_face_coeff(c, yp_nb[c], fp, yp_sign[c], nc, s, is_sst, f_nx, f_ny, f_nz, f_area,
                      f_do, f_dn, prim, mu_mol, phi_s, diff_cell, da, ov);
    d += da;
    hi = ov;
  }
  const int o0 = off_ptr[c], o1 = off_ptr[c + 1];
  for (int k = o0; k < o1; ++k) {
    const int nb = off_nb[k];
    if (nb < 0) {
      off_out[static_cast<std::size_t>(s) * nnz_off + k] = 0.0;
      continue;
    }
    double da = 0.0, ov = 0.0;
    scalar_face_coeff(c, nb, off_face[k], off_sign[k], nc, s, is_sst, f_nx, f_ny, f_nz, f_area,
                      f_do, f_dn, prim, mu_mol, phi_s, diff_cell, da, ov);
    d += da;
    off_out[static_cast<std::size_t>(s) * nnz_off + k] = ov;
  }
  diag_out[s * nc + c] = fmax(d, 1.0e-30);
  lower_out[s * nc + c] = lo;
  upper_out[s * nc + c] = hi;
}

__global__ void k_add_turb_fd_src_diag(int nc, int s, double inv_eps,
                                       const double* __restrict__ R0_turb,
                                       const double* __restrict__ R_probe_turb,
                                       double* __restrict__ diag_out) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double dR_du = (R_probe_turb[s * nc + c] - R0_turb[s * nc + c]) * inv_eps;
  if (dR_du > 0.0) {
    diag_out[s * nc + c] += dR_du;
  }
}

__global__ void k_turb_bnd_diag(int n_bf, int nc, int s, bool is_sst,
                                const int* __restrict__ bf_face,
                                const int* __restrict__ bf_has_bc,
                                const int* __restrict__ f_owner,
                                const double* __restrict__ f_nx, const double* __restrict__ f_ny,
                                const double* __restrict__ f_nz, const double* __restrict__ f_area,
                                const double* __restrict__ f_do,
                                const double* __restrict__ prim, const double* __restrict__ mu_mol,
                                const double* __restrict__ phi_s,
                                const double* __restrict__ diff_cell,
                                double* __restrict__ diag_out) {
  const int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n_bf) return;
  if (!bf_has_bc[k]) return;
  const int f = bf_face[k];
  const int c = f_owner[f];
  const double area = f_area[f];
  const double dist = fmax(f_do[f], 1.0e-30);
  const double un = prim[1 * nc + c] * f_nx[f] + prim[2 * nc + c] * f_ny[f] + prim[3 * nc + c] * f_nz[f];
  double add = 0.0;
  if (!is_sst) {
    const double rho = fmax(prim[0 * nc + c], 1.0e-12);
    const double nu = mu_mol[c] / rho;
    const double nh = fmax(phi_s[c], 0.0);
    add = fmax(un, 0.0) * area + ((nu + nh) / (2.0 / 3.0)) * (area / dist);
  } else {
    const double rho = fmax(prim[0 * nc + c], 1.0e-12);
    add = fmax(rho * un, 0.0) * area + diff_cell[s * nc + c] * (area / dist);
  }
  atomicAdd(&diag_out[s * nc + c], add);
}


__global__ void k_fill_full_block_col(int nc, int nv, int j, double inv_eps, double ptc_scale,
                                      const double* __restrict__ cell_vol,
                                      const double* __restrict__ dt,
                                      const double* __restrict__ R0,
                                      const double* __restrict__ R_probe,
                                      double* __restrict__ full_blk) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  const double ptc = ptc_scale * (cell_vol[c] / fmax(dt[c], 1.0e-30));
  const int base = c * nv * nv;
  for (int i = 0; i < nv; ++i) {
    double val = (R_probe[i * nc + c] - R0[i * nc + c]) * inv_eps;
    if (i == j) val += ptc;
    full_blk[base + i * nv + j] = val;
  }
}


}  // namespace

void CudaCoupledNewtonKrylovSolver::build_precond_on_device(const double* d_U, const double* d_R0,
                                                            double cfl_cur,
                                                            double& residual_ms_accum,
                                                            double& precond_ms_accum) {
  if (!cfg_.use_preconditioner) return;
  const auto t0 = Clock::now();
  const double ptc_scale = residual_.config().cfl / std::max(cfl_cur, 1.0e-12);
  const double phys_diag = dual_time_active_ ? dual_time_alpha0_over_dt_ : 0.0;
  const int blk = 256;
  const int grd_c = (nc_ + blk - 1) / blk;
  const auto& dm = residual_.device_mesh();

  if (cfg_.precond_mode == CoupledPrecondKind::Decoupled) {
    // 1. Mean 5x5 FP64 Multicolor Line-SGS (exact 1st-order flux Jacobian + physical time diag)
    mean_precond_.build(residual_.d_prim(), residual_.d_mu_eff(), residual_.d_kappa_eff(),
                        residual_.d_dt(), ptc_scale, static_cast<int>(residual_.config().flux),
                        residual_.config().enable_viscous, phys_diag, residual_.config().mrf);
    // 2. Turbulence scalar wall-normal Line-SGS tridiagonal Jacobian (exact M-matrix)
    if (turb_ != nullptr && ns_ > 0) {
      const bool is_sst = (turb_->config().model == TurbModelKind::Sst);
      const int n_bf = dm.n_bnd_faces_desc;
      for (int s = 0; s < ns_; ++s) {
        const double* phi_s = d_U + static_cast<std::size_t>(5 + s) * nc_;
        k_build_turb_line_sgs<<<grd_c, blk>>>(
            nc_, s, std::max(nnz_off_, 1), is_sst, ptc_scale, is_sst ? 0.0 : phys_diag,
            dm.d_cell_vol, residual_.d_dt(),
            residual_.d_prim(), residual_.d_mu_mol(), phi_s, is_sst ? nullptr : turb_->d_lam(),
            turb_->d_diff(),
            dm.d_y_minus_face, dm.d_y_minus_nb, dm.d_y_minus_sign,
            dm.d_y_plus_face, dm.d_y_plus_nb, dm.d_y_plus_sign,
            dm.d_off_ptr, dm.d_off_face, dm.d_off_nb, dm.d_off_sign,
            dm.d_face_nx, dm.d_face_ny, dm.d_face_nz, dm.d_face_area, dm.d_face_d_owner,
            dm.d_face_d_neighbour, d_turb_diag_, d_turb_lower_, d_turb_upper_, d_turb_off_);
        if (is_sst) {
          const double eps_s = cfg_.fd_eps * col_scale_[5 + s];
          cuda_check(cudaMemcpy(d_U_probe_ + static_cast<std::size_t>(5) * nc_,
                                d_U + static_cast<std::size_t>(5) * nc_,
                                static_cast<std::size_t>(ns_) * nc_ * sizeof(double),
                                cudaMemcpyDeviceToDevice),
                     "copy turb for sst src diag");
          k_perturb_single_var<<<grd_c, blk>>>(nc_, s, eps_s,
                                               d_U_probe_ + static_cast<std::size_t>(5) * nc_);
          turb_->evaluate_residual_on_device(residual_.d_prim(), residual_.d_mu_mol(),
                                             residual_.d_grad_visc(),
                                             d_U_probe_ + static_cast<std::size_t>(5) * nc_,
                                             d_R_probe_ + static_cast<std::size_t>(5) * nc_);
          if (dual_time_active_) {
            k_add_dual_time_turb_only<<<(ns_ * nc_ + blk - 1) / blk, blk>>>(
                nc_, ns_, dual_time_alpha0_over_dt_, dual_time_turb_density_weighted_,
                dm.d_cell_vol, d_U, d_U_probe_ + static_cast<std::size_t>(5) * nc_,
                d_hist_src_ + static_cast<std::size_t>(5) * nc_,
                d_R_probe_ + static_cast<std::size_t>(5) * nc_);
          }
          k_add_turb_fd_src_diag<<<grd_c, blk>>>(
              nc_, s, 1.0 / eps_s, d_R0 + static_cast<std::size_t>(5) * nc_,
              d_R_probe_ + static_cast<std::size_t>(5) * nc_, d_turb_diag_);
        }
        if (n_bf > 0 && !is_sst) {
          const int* bf_has_bc = (s == 0) ? dm.d_bf_turb0_has_bc : dm.d_bf_turb1_has_bc;
          if (bf_has_bc != nullptr) {
            k_turb_bnd_diag<<<(n_bf + blk - 1) / blk, blk>>>(
                n_bf, nc_, s, is_sst, dm.d_bf_face, bf_has_bc, dm.d_face_owner,
                dm.d_face_nx, dm.d_face_ny, dm.d_face_nz, dm.d_face_area, dm.d_face_d_owner,
                residual_.d_prim(), residual_.d_mu_mol(), phi_s, turb_->d_diff(),
                d_turb_diag_);
          }
        }
      }
    }
    precond_ms_accum += elapsed_ms(t0);
  } else if (cfg_.precond_mode == CoupledPrecondKind::CoupledLineSgs) {
    const int turb_kind = (turb_ != nullptr) ? static_cast<int>(turb_->config().model) : 0;
    const bool sa_neg = (turb_ != nullptr) ? turb_->config().sa_neg : false;
    const bool sa_ft2 = (turb_ != nullptr) ? turb_->config().sa_use_ft2 : false;
    const bool sst_log = (turb_ != nullptr) ? turb_->config().sst_use_log_omega : true;
    const double* d_phi = (ns_ > 0) ? (d_U + static_cast<std::size_t>(5) * nc_) : nullptr;
    const double* d_tg = (turb_ != nullptr && ns_ > 0) ? turb_->d_grad_phi() : nullptr;
    mean_precond_.build_coupled(
        nv_, turb_kind, sa_neg, sa_ft2, sst_log, residual_.d_prim(), residual_.d_mu_mol(),
        residual_.d_mu_eff(), residual_.d_kappa_eff(), residual_.d_grad_visc(), d_phi, d_tg,
        residual_.d_dt(), ptc_scale, static_cast<int>(residual_.config().flux),
        residual_.config().enable_viscous, phys_diag, residual_.config().mrf);
    precond_ms_accum += elapsed_ms(t0);
  } else {
    // FullBlock: NV batched column perturbations on GPU
    for (int j = 0; j < nv_; ++j) {
      const double eps_j = cfg_.fd_eps * col_scale_[j];
      cuda_check(cudaMemcpy(d_U_probe_, d_U, static_cast<std::size_t>(n_dof_) * sizeof(double),
                            cudaMemcpyDeviceToDevice),
                 "copy U for FullBlock");
      k_perturb_single_var<<<grd_c, blk>>>(nc_, j, eps_j, d_U_probe_);
      eval_coupled_on_device(d_U_probe_, d_R_probe_, /*compute_dt=*/false, residual_ms_accum);
      k_fill_full_block_col<<<grd_c, blk>>>(nc_, nv_, j, 1.0 / eps_j, ptc_scale, dm.d_cell_vol,
                                            residual_.d_dt(), d_R0, d_R_probe_, d_full_blk_);
    }
    // Restore base primitives/eddy_visc inside residual_ for consistency
    residual_.prepare_primitives_and_gradients(d_U, /*force_visc_grad=*/ns_ > 0);
    if (turb_ != nullptr && ns_ > 0) {
      turb_->compute_eddy_viscosity(residual_.d_prim(), residual_.d_mu_mol(),
                                    residual_.d_grad_visc(),
                                    d_U + static_cast<std::size_t>(5) * nc_,
                                    residual_.d_mu_t_mut(), residual_.d_kappa_t_mut());
      residual_.update_effective_viscosity();
    }
    precond_ms_accum += elapsed_ms(t0);
  }
}

}  // namespace rans::cuda
