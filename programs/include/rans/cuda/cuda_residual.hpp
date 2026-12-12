#pragma once
// ============================================================================
// ① 役割 (Role):
//    GPU 常駐の FP64 SoA 残差評価器（原始変換・WLSQ 勾配・Venkatakrishnan リミッタ・
//    κ-MUSCL・SLAU/SLAU2 非粘性流束・Nishikawa α-damping 粘性流束・境界条件・
//    競合ゼロの固定順セル残差集約）を提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::cuda::ResidualConfig: 気体定数・流束種別・MUSCL κ・リミッタ K・粘性モデル設定
//    - class rans::cuda::CudaResidualEvaluator:
//      - upload_state() / download_state() / download_residual()
//      - evaluate_on_device(d_U_soa, d_R_soa): 完全 GPU 常駐残差評価（PCIe 転送ゼロ）
//      - evaluate(states, residual_out): ホスト入出力ラッパ（検証・ベンチ用）
// ③ 対応する設計書セクション (Design Reference):
//    - docs/cuda_backend_design.md §2, §3
// ============================================================================
#include <cstddef>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/rotating_frame.hpp"
#include "rans/core/state.hpp"
#include "rans/cuda/device_mesh.hpp"

namespace rans::cuda {

enum class FluxKind : int {
  Slau = 0,
  Slau2 = 1,
};

enum class LimiterKind : int {
  None = 0,
  Venkatakrishnan = 1,
};

enum class ViscosityKind : int {
  Constant = 0,
  Sutherland = 1,
};

struct ResidualConfig {
  double gamma = 1.4;
  double R = 287.058;
  double Pr = 0.72;
  FluxKind flux = FluxKind::Slau;
  bool first_order = false;
  double muscl_kappa = 1.0 / 3.0;
  LimiterKind limiter = LimiterKind::Venkatakrishnan;
  double vk_k = 5.0;
  bool vk_scale_invariant = false;
  bool bnd_grad_extrap = true;
  bool enable_viscous = true;
  bool enable_wall_function = false;
  ViscosityKind visc_kind = ViscosityKind::Sutherland;
  double mu_const = 1.7894e-5;
  double suth_mu_ref = 1.716e-5;
  double suth_T_ref = 273.15;
  double suth_S = 110.4;
  double cfl = 8.0;
  RotatingFrame mrf{};
};

class CudaResidualEvaluator {
 public:
  CudaResidualEvaluator(const DeviceMesh& dmesh, ResidualConfig cfg);
  ~CudaResidualEvaluator();
  CudaResidualEvaluator(const CudaResidualEvaluator&) = delete;
  CudaResidualEvaluator& operator=(const CudaResidualEvaluator&) = delete;

  // Host <-> Device SoA transfers (only at solver start/end or verification)
  void upload_state(const StateField& states, double* d_U_soa) const;
  void download_state(const double* d_U_soa, StateField& states) const;
  void download_residual(const double* d_R_soa, std::vector<Flux5>& residual_out) const;
  void upload_eddy_viscosity(const std::vector<double>& mu_t, const std::vector<double>& kappa_t);

  // Completely GPU-resident residual evaluation: d_U_soa (5*nc) -> d_R_soa (5*nc).
  // Also updates internal d_prim_, d_mu_mol_, d_mu_eff_, d_kappa_eff_, d_dt_.
  void evaluate_on_device(const double* d_U_soa, double* d_R_soa, bool compute_dt = false);

  // Two-stage hooks for strongly coupled turbulence (NV=6/7):
  // Stage 1: compute d_prim_, d_mu_mol_, d_grad_muscl_, d_grad_visc_ (force_visc_grad=true for SST/SA).
  void prepare_primitives_and_gradients(const double* d_U_soa, bool force_visc_grad = false);
  // Stage 2: combine d_mu_mol_ + d_mu_t_ -> d_mu_eff_ and d_kappa_eff_.
  void update_effective_viscosity();
  // Stage 3: finish face fluxes and cell residual gather into d_R_soa.
  void finish_residual_on_device(double* d_R_soa, bool compute_dt = false);

  // Convenience host wrapper for verification & benchmarking
  void evaluate(const StateField& states, std::vector<Flux5>& residual_out);

  int n_cells() const { return dmesh_.n_cells; }
  const DeviceMesh& device_mesh() const { return dmesh_; }
  const ResidualConfig& config() const { return cfg_; }

  // Internal GPU-resident buffers exposed to CudaLineSgsPreconditioner / CudaTurbTransport / NK
  const double* d_prim() const { return d_prim_; }           // 7 * nc (rho,u,v,w,p,T,a)
  const double* d_grad_visc() const { return d_grad_visc_; } // 12 * nc (grad u,v,w,T)
  const double* d_mu_mol() const { return d_mu_mol_; }       // nc
  const double* d_mu_eff() const { return d_mu_eff_; }       // nc
  const double* d_kappa_eff() const { return d_kappa_eff_; } // nc
  const double* d_dt() const { return d_dt_; }               // nc
  double* d_mu_t_mut() { return d_mu_t_; }                   // nc
  double* d_kappa_t_mut() { return d_kappa_t_; }             // nc
  double* d_state_buf() { return d_U_internal_; }            // 5 * nc
  double* d_residual_buf() { return d_R_internal_; }         // 5 * nc

 private:
  void allocate();
  void release() noexcept;

  const DeviceMesh& dmesh_;
  ResidualConfig cfg_;

  // GPU-resident SoA working buffers
  double* d_U_internal_ = nullptr;  // 5 * nc
  double* d_R_internal_ = nullptr;  // 5 * nc
  double* d_prim_ = nullptr;        // 7 * nc: [rho, u, v, w, p, T, a] each contiguous of length nc
  double* d_grad_muscl_ = nullptr;  // 15 * nc: 5 vars * 3 dirs * nc
  double* d_grad_visc_ = nullptr;   // 12 * nc: (u,v,w,T) * 3 dirs * nc
  double* d_gn_buf_ = nullptr;      // 5 * n_bnd_grad_corrs
  double* d_phi_ = nullptr;         // 5 * nc
  double* d_vk_scale2_ = nullptr;   // 5 (variable reference scale^2 for scale-invariant Venkatakrishnan)
  double inv_total_vol_ = 1.0;      // 1 / sum(cell_vol) for dimensionless (h / L_dom)^3
  double* d_mu_mol_ = nullptr;      // nc
  double* d_mu_eff_ = nullptr;      // nc
  double* d_kappa_eff_ = nullptr;   // nc
  double* d_mu_t_ = nullptr;        // nc (optional turbulence viscosity, default 0)
  double* d_kappa_t_ = nullptr;     // nc
  double* d_face_flux_ = nullptr;   // 5 * nf (inviscid + viscous combined per face, SoA)
  double* d_face_sr_ = nullptr;     // nf (convective + viscous spectral radius per face)
  double* d_dt_ = nullptr;          // nc (local time step)
};

}  // namespace rans::cuda
