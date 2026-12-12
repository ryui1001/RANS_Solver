// ============================================================================
// ① 役割 (Role):
//    CudaLineSgsPreconditioner（マルチカラー Line-SGS 前処理器）のライフサイクルと
//    build / build_coupled / apply ディスパッチを実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CudaLineSgsPreconditioner::build(): 5x5 ブロック組立＋Block-Thomas LU 分解
//    - CudaLineSgsPreconditioner::build_coupled(): 6x6 / 7x7 連成ブロック組立＋LU 分解
//    - CudaLineSgsPreconditioner::apply(): マルチカラー前後進スイープ
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include "cuda_line_sgs_common.cuh"

namespace rans::cuda {

CudaLineSgsPreconditioner::CudaLineSgsPreconditioner(const DeviceMesh& dmesh, double gamma,
                                                     double R, LineSgsConfig cfg, int nv)
    : dmesh_(dmesh), gamma_(gamma), R_(R), cfg_(cfg), nv_(nv) {
  allocate();
}

CudaLineSgsPreconditioner::~CudaLineSgsPreconditioner() { release(); }

void CudaLineSgsPreconditioner::ensure_nv(int nv) {
  if (nv == nv_) return;
  release();
  nv_ = nv;
  allocate();
}

void CudaLineSgsPreconditioner::allocate() {
  const std::size_t nc = static_cast<std::size_t>(dmesh_.n_cells);
  const std::size_t nn = static_cast<std::size_t>(nv_ * nv_);
  d_B_inv_ = detail::alloc_dev<double>(nn * nc);
  d_K_ = detail::alloc_dev<double>(nn * nc);
  d_U_ = detail::alloc_dev<double>(nn * nc);
  d_diag_ = detail::alloc_dev<double>(nn * nc);
  d_L_y_ = detail::alloc_dev<double>(nn * nc);
  nnz_off_ = 0;
  if (dmesh_.d_off_ptr != nullptr && nc > 0) {
    detail::check_cuda(
        cudaMemcpy(&nnz_off_, dmesh_.d_off_ptr + nc, sizeof(int), cudaMemcpyDeviceToHost),
        "read nnz_off");
  }
  d_off_blk_ = detail::alloc_dev<double>(nn * static_cast<std::size_t>(std::max(nnz_off_, 1)));
  d_work_ = detail::alloc_dev<double>(static_cast<std::size_t>(nv_) * nc);
}

void CudaLineSgsPreconditioner::release() noexcept {
  detail::free_dev(d_B_inv_);
  detail::free_dev(d_K_);
  detail::free_dev(d_U_);
  detail::free_dev(d_diag_);
  detail::free_dev(d_L_y_);
  detail::free_dev(d_off_blk_);
  detail::free_dev(d_work_);
}

void CudaLineSgsPreconditioner::build(const double* d_prim, const double* d_mu_eff,
                                      const double* d_kappa_eff, const double* d_dt,
                                      double ptc_diag, int flux_kind, bool enable_visc,
                                      double phys_diag, RotatingFrame mrf) {
  ensure_nv(5);
  detail::launch_line_sgs_mean_build(dmesh_, gamma_, R_, cfg_, d_prim, d_mu_eff, d_kappa_eff, d_dt,
                                     ptc_diag, flux_kind, enable_visc, phys_diag, mrf, d_diag_,
                                     d_L_y_, d_U_, d_off_blk_);
  detail::launch_line_sgs_factorize(5, dmesh_, d_diag_, d_L_y_, d_U_, d_B_inv_, d_K_);
}

void CudaLineSgsPreconditioner::build_coupled(
    int nv, int turb_kind, bool sa_neg, bool sa_use_ft2, bool sst_use_log_omega,
    const double* d_prim, const double* d_mu_mol, const double* d_mu_eff,
    const double* d_kappa_eff, const double* d_grad_visc, const double* d_phi,
    const double* d_turb_grad_phi, const double* d_dt, double ptc_diag, int flux_kind,
    bool enable_visc, double phys_diag, RotatingFrame mrf) {
  if (nv <= 5 || turb_kind == 0) {
    build(d_prim, d_mu_eff, d_kappa_eff, d_dt, ptc_diag, flux_kind, enable_visc, phys_diag, mrf);
    return;
  }
  ensure_nv(nv);
  detail::launch_line_sgs_coupled_interior(
      nv, dmesh_, turb_kind, sa_neg, sa_use_ft2, sst_use_log_omega, gamma_, R_, cfg_, d_prim,
      d_mu_mol, d_mu_eff, d_kappa_eff, d_grad_visc, d_phi, d_turb_grad_phi, d_dt, ptc_diag,
      flux_kind, enable_visc, phys_diag, mrf, d_diag_, d_L_y_, d_U_, d_off_blk_);
  detail::launch_line_sgs_coupled_bc(nv, dmesh_, turb_kind, sa_neg, sst_use_log_omega, gamma_, R_,
                                     cfg_, d_prim, d_mu_mol, d_mu_eff, d_kappa_eff, d_grad_visc,
                                     d_phi, flux_kind, enable_visc, mrf, d_diag_);
  detail::launch_line_sgs_factorize(nv, dmesh_, d_diag_, d_L_y_, d_U_, d_B_inv_, d_K_);
}

void CudaLineSgsPreconditioner::apply(const double* d_rhs_fp64, double* d_sol_fp64) {
  detail::launch_line_sgs_apply(nv_, dmesh_, cfg_, d_off_blk_, d_B_inv_, d_K_, d_U_, d_rhs_fp64,
                                d_work_, d_sol_fp64);
}

}  // namespace rans::cuda
