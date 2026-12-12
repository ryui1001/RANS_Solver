// ============================================================================
// ① 役割 (Role):
//    CudaCoupledNewtonKrylovSolver のライフサイクル管理・転送・連成残差評価・
//    Chisholm–Zingg スケーリングおよび Dual-Time 履歴項計算を実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CudaCoupledNewtonKrylovSolver::evaluate_coupled()
//    - CudaCoupledNewtonKrylovSolver::eval_coupled_on_device() / compute_scaling_on_device()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3, §5
// ============================================================================
#include "cuda_coupled_nk_common.cuh"

namespace rans::cuda {
using namespace detail;
namespace {

__global__ void k_compute_cell_row_scale(int nc, bool enabled, double /*base_cfl*/,
                                         const double* __restrict__ cell_vol,
                                         const double* __restrict__ dt,
                                         double* __restrict__ cell_row_scale) {
  const int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nc) return;
  if (!enabled) {
    cell_row_scale[c] = 1.0;
    return;
  }
  // Diagonal PTC equilibration S_r = sqrt(dt_c / V_c) (cancels wall-normal stretching, equilibrates streamwise/far-field area)
  cell_row_scale[c] = sqrt(fmax(dt[c], 1.0e-30) / fmax(cell_vol[c], 1.0e-30));
}

__global__ void k_scaled_sq_norm(int nc, int nv,
                                 const double* __restrict__ R,
                                 const double* __restrict__ row_scale,
                                 const double* __restrict__ cell_row_scale,
                                 double* __restrict__ out_sq) {
  const int m = blockIdx.x;
  if (m >= nv) return;
  __shared__ double sdata[256];
  const int tid = threadIdx.x;
  const double rs = row_scale[m];
  const double* Rm = R + static_cast<std::size_t>(m) * nc;
  double acc = 0.0;
  for (int c = tid; c < nc; c += blockDim.x) {
    const double v = Rm[c] * rs * cell_row_scale[c];
    acc += v * v;
  }
  sdata[tid] = acc;
  __syncthreads();
  for (int stride = blockDim.x / 2; stride > 0; stride >>= 1) {
    if (tid < stride) sdata[tid] += sdata[tid + stride];
    __syncthreads();
  }
  if (tid == 0) out_sq[m] = sdata[0];
}

__global__ void k_compute_dual_time_hist(int nc, int nv, double alpha1_over_dt,
                                         double alpha2_over_dt, bool has_nm1,
                                         bool turb_density_weighted,
                                         const double* __restrict__ cell_vol,
                                         const double* __restrict__ U_n,
                                         const double* __restrict__ U_nm1,
                                         double* __restrict__ hist_src) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  const int n_dof = nc * nv;
  if (idx >= n_dof) return;
  const int m = idx / nc;
  const int c = idx - m * nc;
  const double wn = (m >= 5 && turb_density_weighted) ? U_n[c] : 1.0;
  double acc = alpha1_over_dt * wn * U_n[idx];
  if (has_nm1 && U_nm1 != nullptr) {
    const double wnm1 = (m >= 5 && turb_density_weighted) ? U_nm1[c] : 1.0;
    acc += alpha2_over_dt * wnm1 * U_nm1[idx];
  }
  hist_src[idx] = cell_vol[c] * acc;
}

__global__ void k_add_dual_time_residual(int nc, int nv, double alpha0_over_dt,
                                         bool turb_density_weighted,
                                         const double* __restrict__ cell_vol,
                                         const double* __restrict__ U,
                                         const double* __restrict__ hist_src,
                                         double* __restrict__ R) {
  const int idx = blockIdx.x * blockDim.x + threadIdx.x;
  const int n_dof = nc * nv;
  if (idx >= n_dof) return;
  const int m = idx / nc;
  const int c = idx - m * nc;
  const double w = (m >= 5 && turb_density_weighted) ? U[c] : 1.0;
  R[idx] += cell_vol[c] * alpha0_over_dt * w * U[idx] + hist_src[idx];
}


}  // namespace

CudaCoupledNewtonKrylovSolver::CudaCoupledNewtonKrylovSolver(
    CudaResidualEvaluator& residual, CudaLineSgsPreconditioner& mean_precond,
    CudaTurbTransport* turb, CoupledNkConfig cfg)
    : residual_(residual), mean_precond_(mean_precond), turb_(turb), cfg_(cfg) {
  nc_ = residual_.n_cells();
  ns_ = (turb_ != nullptr) ? turb_->n_scalars() : 0;
  nv_ = 5 + ns_;
  n_dof_ = nv_ * nc_;
  basis_vecs_ = std::max(1, cfg_.gmres_restart) + 1;

  cublasHandle_t h = nullptr;
  cublas_check(cublasCreate(&h), "cublasCreate");
  cublas_handle_ = h;
  allocate();
}

CudaCoupledNewtonKrylovSolver::~CudaCoupledNewtonKrylovSolver() {
  release();
  if (cublas_handle_) {
    cublasDestroy(static_cast<cublasHandle_t>(cublas_handle_));
    cublas_handle_ = nullptr;
  }
}

void CudaCoupledNewtonKrylovSolver::allocate() {
  const std::size_t nd = static_cast<std::size_t>(n_dof_);
  const std::size_t nc = static_cast<std::size_t>(nc_);
  d_U_ = dev_alloc<double>(nd);
  d_U_probe_ = dev_alloc<double>(nd);
  d_U_cand_ = dev_alloc<double>(nd);
  d_R0_ = dev_alloc<double>(nd);
  d_R_probe_ = dev_alloc<double>(nd);
  d_R_cand_ = dev_alloc<double>(nd);
  d_rhs_hat_ = dev_alloc<double>(nd);
  d_x_hat_ = dev_alloc<double>(nd);
  d_du_ = dev_alloc<double>(nd);
  d_z_hat_ = dev_alloc<double>(nd);
  d_w_hat_ = dev_alloc<double>(nd);
  d_V_ = dev_alloc<double>(static_cast<std::size_t>(basis_vecs_) * nd);

  d_mean_rhs_ = dev_alloc<double>(nd);
  d_mean_out_ = dev_alloc<double>(nd);
  if (ns_ > 0) {
    const auto& dm = residual_.device_mesh();
    nnz_off_ = 0;
    if (dm.d_off_ptr != nullptr && nc_ > 0) {
      cuda_check(cudaMemcpy(&nnz_off_, dm.d_off_ptr + nc_, sizeof(int), cudaMemcpyDeviceToHost),
                 "read nnz_off");
    }
    d_turb_diag_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * nc);
    d_turb_lower_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * nc);
    d_turb_upper_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * nc);
    d_turb_off_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * std::max(nnz_off_, 1));
    d_turb_x_ = dev_alloc<double>(static_cast<std::size_t>(ns_) * nc);
    d_turb_work_ = dev_alloc<double>(2 * nc);
  }
  if (cfg_.precond_mode == CoupledPrecondKind::FullBlock) {
    d_full_blk_ = dev_alloc<double>(static_cast<std::size_t>(nv_ * nv_) * nc);
  }
  d_col_scale_ = dev_alloc<double>(7);
  d_row_scale_ = dev_alloc<double>(7);
  d_cell_row_scale_ = dev_alloc<double>(nc);
  d_norm_work_ = dev_alloc<double>(7);
  d_admissible_ = dev_alloc<int>(1);
}

void CudaCoupledNewtonKrylovSolver::release() noexcept {
  dev_free(d_U_);
  dev_free(d_U_probe_);
  dev_free(d_U_cand_);
  dev_free(d_R0_);
  dev_free(d_R_probe_);
  dev_free(d_R_cand_);
  dev_free(d_rhs_hat_);
  dev_free(d_x_hat_);
  dev_free(d_du_);
  dev_free(d_z_hat_);
  dev_free(d_w_hat_);
  dev_free(d_V_);
  dev_free(d_mean_rhs_);
  dev_free(d_mean_out_);
  dev_free(d_turb_diag_);
  dev_free(d_turb_lower_);
  dev_free(d_turb_upper_);
  dev_free(d_turb_off_);
  dev_free(d_turb_x_);
  dev_free(d_turb_work_);
  dev_free(d_full_blk_);
  dev_free(d_col_scale_);
  dev_free(d_row_scale_);
  dev_free(d_cell_row_scale_);
  dev_free(d_norm_work_);
  dev_free(d_admissible_);
  dev_free(d_U_hist_n_);
  dev_free(d_U_hist_nm1_);
  dev_free(d_hist_src_);
}

void CudaCoupledNewtonKrylovSolver::prepare_dual_time_on_device(const DualTimeState* dual_time) {
  if (dual_time == nullptr || !dual_time->coeffs.active() || dual_time->u_n == nullptr) {
    dual_time_active_ = false;
    dual_time_turb_density_weighted_ = false;
    dual_time_alpha0_over_dt_ = 0.0;
    return;
  }
  const std::size_t nd = static_cast<std::size_t>(n_dof_);
  if (d_U_hist_n_ == nullptr) d_U_hist_n_ = dev_alloc<double>(nd);
  if (d_U_hist_nm1_ == nullptr) d_U_hist_nm1_ = dev_alloc<double>(nd);
  if (d_hist_src_ == nullptr) d_hist_src_ = dev_alloc<double>(nd);

  upload_coupled_state(*dual_time->u_n, dual_time->turb_n, d_U_hist_n_);
  const bool has_nm1 = (dual_time->u_nm1 != nullptr && dual_time->coeffs.alpha2 != 0.0);
  if (has_nm1) {
    upload_coupled_state(*dual_time->u_nm1, dual_time->turb_nm1, d_U_hist_nm1_);
  }

  dual_time_active_ = true;
  dual_time_turb_density_weighted_ = dual_time->turb_density_weighted;
  dual_time_alpha0_over_dt_ = dual_time->coeffs.alpha0 / dual_time->coeffs.dt_phys;
  const double a1_dt = dual_time->coeffs.alpha1 / dual_time->coeffs.dt_phys;
  const double a2_dt = dual_time->coeffs.alpha2 / dual_time->coeffs.dt_phys;

  const int blk = 256;
  const int grd = (n_dof_ + blk - 1) / blk;
  k_compute_dual_time_hist<<<grd, blk>>>(nc_, nv_, a1_dt, a2_dt, has_nm1,
                                         dual_time_turb_density_weighted_,
                                         residual_.device_mesh().d_cell_vol, d_U_hist_n_,
                                         d_U_hist_nm1_, d_hist_src_);
}

void CudaCoupledNewtonKrylovSolver::upload_coupled_state(const StateField& states,
                                                         const TurbField* turb,
                                                         double* d_U) const {
  residual_.upload_state(states, d_U);
  if (ns_ > 0) {
    if (turb == nullptr || turb->n_scalars() != ns_) {
      throw SolverError(ErrCode::CountMismatch,
                        "CudaCoupledNewtonKrylovSolver: TurbField mismatch with NV");
    }
    const std::size_t nc = static_cast<std::size_t>(nc_);
    for (int s = 0; s < ns_; ++s) {
      const auto sp = turb->scalar(s);
      cuda_check(cudaMemcpy(d_U + static_cast<std::size_t>(5 + s) * nc, sp.data(),
                            nc * sizeof(double), cudaMemcpyHostToDevice),
                 "upload turb scalar");
    }
  }
}

void CudaCoupledNewtonKrylovSolver::download_coupled_state(const double* d_U, StateField& states,
                                                           TurbField* turb) const {
  residual_.download_state(d_U, states);
  if (ns_ > 0 && turb != nullptr) {
    const std::size_t nc = static_cast<std::size_t>(nc_);
    for (int s = 0; s < ns_; ++s) {
      auto sp = turb->scalar(s);
      cuda_check(cudaMemcpy(sp.data(), d_U + static_cast<std::size_t>(5 + s) * nc,
                            nc * sizeof(double), cudaMemcpyDeviceToHost),
                 "download turb scalar");
    }
  }
}

void CudaCoupledNewtonKrylovSolver::eval_coupled_on_device(const double* d_U, double* d_R,
                                                           bool compute_dt,
                                                           double& residual_ms_accum) {
  const auto t0 = Clock::now();
  residual_.prepare_primitives_and_gradients(d_U, /*force_visc_grad=*/ns_ > 0);
  if (turb_ != nullptr && ns_ > 0) {
    turb_->compute_eddy_viscosity(residual_.d_prim(), residual_.d_mu_mol(),
                                  residual_.d_grad_visc(),
                                  d_U + static_cast<std::size_t>(5) * nc_,
                                  residual_.d_mu_t_mut(), residual_.d_kappa_t_mut());
    residual_.update_effective_viscosity();
  }
  residual_.finish_residual_on_device(d_R, compute_dt);
  if (turb_ != nullptr && ns_ > 0) {
    turb_->evaluate_residual_on_device(residual_.d_prim(), residual_.d_mu_mol(),
                                       residual_.d_grad_visc(),
                                       d_U + static_cast<std::size_t>(5) * nc_,
                                       d_R + static_cast<std::size_t>(5) * nc_);
  }
  if (dual_time_active_) {
    const int blk = 256;
    const int grd = (n_dof_ + blk - 1) / blk;
    k_add_dual_time_residual<<<grd, blk>>>(nc_, nv_, dual_time_alpha0_over_dt_,
                                           dual_time_turb_density_weighted_,
                                           residual_.device_mesh().d_cell_vol, d_U, d_hist_src_,
                                           d_R);
  }
  residual_ms_accum += elapsed_ms(t0);
}

void CudaCoupledNewtonKrylovSolver::evaluate_coupled(const StateField& states,
                                                     const TurbField* turb,
                                                     std::vector<Flux5>& mean_res_out,
                                                     std::vector<double>* turb_res_soa_out,
                                                     const DualTimeState* dual_time) {
  prepare_dual_time_on_device(dual_time);
  upload_coupled_state(states, turb, d_U_);
  double dummy_ms = 0.0;
  eval_coupled_on_device(d_U_, d_R0_, /*compute_dt=*/false, dummy_ms);
  cuda_check(cudaDeviceSynchronize(), "evaluate_coupled sync");
  residual_.download_residual(d_R0_, mean_res_out);
  if (ns_ > 0 && turb_res_soa_out != nullptr) {
    const std::size_t count = static_cast<std::size_t>(ns_) * static_cast<std::size_t>(nc_);
    turb_res_soa_out->resize(count);
    cuda_check(cudaMemcpy(turb_res_soa_out->data(),
                          d_R0_ + static_cast<std::size_t>(5) * nc_,
                          count * sizeof(double), cudaMemcpyDeviceToHost),
               "download turb residual");
  }
  dual_time_active_ = false;
}

void CudaCoupledNewtonKrylovSolver::compute_scaling_on_device(const double* d_U) {
  auto h = static_cast<cublasHandle_t>(cublas_handle_);
  const double inv_sqrt_nc = 1.0 / std::sqrt(static_cast<double>(nc_));
  double urms[7] = {0.0};
  for (int m = 0; m < nv_; ++m) {
    double nrm = 0.0;
    cublas_check(cublasDnrm2(h, nc_, d_U + static_cast<std::size_t>(m) * nc_, 1, &nrm),
                 "scaling Dnrm2");
    urms[m] = nrm * inv_sqrt_nc;
  }
  const double mom_u = std::max(
      std::sqrt(urms[1] * urms[1] + urms[2] * urms[2] + urms[3] * urms[3]),
      std::max(urms[0], 1.0e-6));
  col_scale_[0] = std::max(urms[0], 1.0e-6);
  col_scale_[1] = mom_u;
  col_scale_[2] = mom_u;
  col_scale_[3] = mom_u;
  col_scale_[4] = std::max(urms[4], 1.0e-6);
  for (int m = 5; m < nv_; ++m) {
    col_scale_[m] = std::max(urms[m], 1.0e-6);
  }
  for (int m = 0; m < nv_; ++m) {
    row_scale_[m] = 1.0 / col_scale_[m];
  }
  cuda_check(cudaMemcpy(d_col_scale_, col_scale_, 7 * sizeof(double), cudaMemcpyHostToDevice),
             "upload col_scale");
  cuda_check(cudaMemcpy(d_row_scale_, row_scale_, 7 * sizeof(double), cudaMemcpyHostToDevice),
             "upload row_scale");

  // Per-cell geometric/diagonal row equilibration S_r = (dt / (cfl_base * V)), RMS-normalized to 1.0
  const int blk = 256;
  const int grd_c = (nc_ + blk - 1) / blk;
  k_compute_cell_row_scale<<<grd_c, blk>>>(
      nc_, cfg_.cell_row_scaling, residual_.config().cfl,
      residual_.device_mesh().d_cell_vol, residual_.d_dt(), d_cell_row_scale_);
  if (cfg_.cell_row_scaling && nc_ > 0) {
    double nrm = 0.0;
    cublas_check(cublasDnrm2(h, nc_, d_cell_row_scale_, 1, &nrm), "cell_row_scale Dnrm2");
    const double rms = nrm * inv_sqrt_nc;
    if (rms > 1.0e-30 && std::isfinite(rms)) {
      const double inv_rms = 1.0 / rms;
      cublas_check(cublasDscal(h, nc_, &inv_rms, d_cell_row_scale_, 1), "cell_row_scale Dscal");
    }
  }
}

double CudaCoupledNewtonKrylovSolver::scaled_norm_on_device(const double* d_R) const {
  k_scaled_sq_norm<<<nv_, 256>>>(nc_, nv_, d_R, d_row_scale_, d_cell_row_scale_, d_norm_work_);
  double h_sq[7] = {0.0};
  cuda_check(cudaMemcpy(h_sq, d_norm_work_, static_cast<std::size_t>(nv_) * sizeof(double),
                        cudaMemcpyDeviceToHost),
             "read scaled_sq_norm");
  double s2 = 0.0;
  for (int m = 0; m < nv_; ++m) s2 += h_sq[m];
  return std::sqrt(s2 / static_cast<double>(n_dof_));
}

}  // namespace rans::cuda
