#pragma once
// ============================================================================
// ① 役割 (Role):
//    GPU 常駐の FP64 SoA 乱流粘性クロージャおよび乱流スカラー輸送残差評価器
//    （Spalart–Allmaras / SA-neg、Menter k-ω SST / k-ln(ω) SST）を提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - enum class rans::cuda::TurbModelKind: None / Sa / Sst
//    - struct rans::cuda::TurbTransportConfig: モデル種別・SA/SST オプション・気体定数
//    - class rans::cuda::CudaTurbTransport:
//      - compute_eddy_viscosity(): μ_t, κ_t を GPU 上で更新
//      - evaluate_residual_on_device(): 乱流スカラー輸送残差 R_turb を GPU 上で評価
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3, §5
// ============================================================================
#include "rans/core/rotating_frame.hpp"
#include "rans/cuda/device_mesh.hpp"

namespace rans::cuda {

enum class TurbModelKind : int {
  None = 0,
  Sa = 1,
  Sst = 2,
};

struct TurbTransportConfig {
  TurbModelKind model = TurbModelKind::Sa;
  bool sa_use_ft2 = false;
  bool sa_neg = true;
  bool sst_use_log_omega = true;
  double gamma = 1.4;
  double R = 287.058;
  RotatingFrame mrf{};
};

class CudaTurbTransport {
 public:
  CudaTurbTransport(const DeviceMesh& dmesh, TurbTransportConfig cfg);
  ~CudaTurbTransport();
  CudaTurbTransport(const CudaTurbTransport&) = delete;
  CudaTurbTransport& operator=(const CudaTurbTransport&) = delete;

  int n_scalars() const {
    if (cfg_.model == TurbModelKind::Sa) return 1;
    if (cfg_.model == TurbModelKind::Sst) return 2;
    return 0;
  }

  const TurbTransportConfig& config() const { return cfg_; }
  const double* d_lam() const { return d_lam_; }
  const double* d_diff() const { return d_diff_; }
  const double* d_grad_phi() const { return d_grad_phi_; }

  // Compute eddy viscosity mu_t and turbulent conductivity kappa_t on GPU.
  // d_prim: 7*nc, d_mu_mol: nc, d_grad_visc: 12*nc, d_phi: ns*nc (SoA).
  void compute_eddy_viscosity(const double* d_prim, const double* d_mu_mol,
                              const double* d_grad_visc, const double* d_phi,
                              double* d_mu_t, double* d_kappa_t) const;

  // Evaluate turbulence transport residual R_turb (ns*nc, SoA) on GPU.
  // Matches CPU ScalarTransport (FirstOrderUpwind) + SaModel / SstModel.
  void evaluate_residual_on_device(const double* d_prim, const double* d_mu_mol,
                                   const double* d_grad_visc, const double* d_phi,
                                   double* d_R_turb);

 private:
  void allocate();
  void release() noexcept;

  const DeviceMesh& dmesh_;
  TurbTransportConfig cfg_;
  int ns_ = 0;

  // GPU-resident FP64 SoA working buffers
  double* d_grad_phi_ = nullptr;   // ns * 3 * nc
  double* d_src_ = nullptr;        // ns * nc
  double* d_lam_ = nullptr;        // ns * nc
  double* d_diff_ = nullptr;       // ns * nc (SST: mu_mol + sigma * mu_t)
  double* d_grad_rho_ = nullptr;   // 3 * nc (SST boundary density extrapolation)
  double* d_grad_diff_ = nullptr;  // ns * 3 * nc (SST boundary diffusivity extrapolation)
  double* d_face_flux_ = nullptr;  // ns * nf
};

}  // namespace rans::cuda
