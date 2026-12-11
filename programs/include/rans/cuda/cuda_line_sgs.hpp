#pragma once
// ============================================================================
// ① 役割 (Role):
//    GPU 常駐の FP32 マルチカラー Line-SGS 前処理器を提供する。
//    5x5 Euler 流束ヤコビアン＋粘性対角・オフ対角ブロックを FP32 で構築し、
//    カラー内ライン長ソート済み LineTopology 上で 1 スレッド＝1 ラインの
//    Block-Thomas LU 分解および前後進マルチカラースイープを実行する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::cuda::LineSgsConfig: omega, diag_mult, nsweeps
//    - class rans::cuda::CudaLineSgsPreconditioner:
//      - build(d_prim, d_mu_eff, d_kappa_eff, d_dt, ptc_diag): FP32 ブロック組立＆LU 分解
//      - apply(d_rhs_fp64, d_sol_fp64): FP64 入出力・内部 FP32 マルチカラー Line-SGS 適用
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include "rans/cuda/cuda_residual.hpp"
#include "rans/cuda/device_mesh.hpp"

namespace rans::cuda {

struct LineSgsConfig {
  double omega = 1.0;
  double diag_mult = 1.0;
  int nsweeps = 1;
};

class CudaLineSgsPreconditioner {
 public:
  CudaLineSgsPreconditioner(const DeviceMesh& dmesh, double gamma, double R, LineSgsConfig cfg = {},
                            int nv = 5);
  ~CudaLineSgsPreconditioner();
  CudaLineSgsPreconditioner(const CudaLineSgsPreconditioner&) = delete;
  CudaLineSgsPreconditioner& operator=(const CudaLineSgsPreconditioner&) = delete;

  // Build 5x5 diagonal/off-diagonal blocks (exact 1st-order flux Jacobian) and factorize each
  // line's Block-Thomas LU in FP64.
  void build(const double* d_prim, const double* d_mu_eff, const double* d_kappa_eff,
             const double* d_dt, double ptc_diag, int flux_kind = 0, bool enable_visc = true,
             double phys_diag = 0.0, RotatingFrame mrf = {});

  // Build coupled NVxNV (NV=5,6,7) blocks including mean-flow <-> turbulence coupling and
  // factorize each line's Block-Thomas LU in FP64.
  void build_coupled(int nv, int turb_kind, bool sa_neg, bool sa_use_ft2, bool sst_use_log_omega,
                     const double* d_prim, const double* d_mu_mol, const double* d_mu_eff,
                     const double* d_kappa_eff, const double* d_grad_visc, const double* d_phi,
                     const double* d_turb_grad_phi, const double* d_dt, double ptc_diag,
                     int flux_kind = 0, bool enable_visc = true, double phys_diag = 0.0,
                     RotatingFrame mrf = {});

  // Solve M * z = r completely on GPU (inputs/outputs are FP64 SoA nv*nc).
  void apply(const double* d_rhs_fp64, double* d_sol_fp64);

 private:
  void ensure_nv(int nv);
  void allocate();
  void release() noexcept;

  const DeviceMesh& dmesh_;
  double gamma_ = 1.4;
  double R_ = 287.058;
  LineSgsConfig cfg_;
  int nv_ = 5;
  int nnz_off_ = 0;

  // FP64 NVxNV block matrices (NV*NV doubles per cell / per off-line edge)
  double* d_B_inv_ = nullptr;    // nv*nv * nc (inverted Block-Thomas pivot D_p^{-1})
  double* d_K_ = nullptr;        // nv*nv * nc (L_j * D_{j-1}^{-1} multiplier along line)
  double* d_U_ = nullptr;        // nv*nv * nc (upper tridiagonal block along line)
  double* d_diag_ = nullptr;     // nv*nv * nc (raw diagonal block before LU)
  double* d_L_y_ = nullptr;      // nv*nv * nc (lower tridiagonal block along line)
  double* d_off_blk_ = nullptr;  // nv*nv * nnz_off (cross-line off-diagonal blocks)
  double* d_work_ = nullptr;     // nv * nc (FP64 SoA solution / scratch)
};

}  // namespace rans::cuda
