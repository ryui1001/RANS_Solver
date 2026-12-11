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
  CudaLineSgsPreconditioner(const DeviceMesh& dmesh, double gamma, double R, LineSgsConfig cfg = {});
  ~CudaLineSgsPreconditioner();
  CudaLineSgsPreconditioner(const CudaLineSgsPreconditioner&) = delete;
  CudaLineSgsPreconditioner& operator=(const CudaLineSgsPreconditioner&) = delete;

  // Build 5x5 diagonal/off-diagonal blocks and factorize each line's Block-Thomas LU in FP32.
  void build(const double* d_prim, const double* d_mu_eff, const double* d_kappa_eff,
             const double* d_dt, double ptc_diag);

  // Solve M * z = r completely on GPU (inputs/outputs are FP64 SoA 5*nc, internal math FP32).
  void apply(const double* d_rhs_fp64, double* d_sol_fp64);

 private:
  void allocate();
  void release() noexcept;

  const DeviceMesh& dmesh_;
  double gamma_ = 1.4;
  double R_ = 287.058;
  LineSgsConfig cfg_;

  // FP32 5x5 block matrices (25 floats per cell / per off-line edge)
  float* d_B_inv_ = nullptr;   // 25 * nc (inverted Block-Thomas pivot D_p^{-1})
  float* d_K_ = nullptr;       // 25 * nc (L_j * D_{j-1}^{-1} multiplier along line)
  float* d_U_ = nullptr;       // 25 * nc (upper tridiagonal block along line)
  float* d_diag_ = nullptr;    // 25 * nc (raw diagonal block before LU)
  float* d_L_y_ = nullptr;     // 25 * nc (lower tridiagonal block along line)
  float* d_off_blk_ = nullptr; // 25 * nnz_off (cross-line off-diagonal blocks)
  float* d_work_ = nullptr;    // 5 * nc (FP32 SoA solution / scratch)
  float* d_rhs_f32_ = nullptr; // 5 * nc (FP32 SoA RHS)
};

}  // namespace rans::cuda
