#pragma once
// ============================================================================
// ① 役割 (Role):
//    k-ω SST 2 方程式乱流モデル（Menter 1994 / TMR 命名 SSTm）。
//    渦粘性・乱流熱伝導率の閉包（TurbulenceModel）と、k・ω の拡散係数・生成・
//    破壊・交差拡散源項および陰化係数（MultiTransportSource）を提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::SstModel: TurbulenceModel と MultiTransportSource の両方を実装。
//    - 閉包: μ_t = ρ a_1 k / max(a_1 ω, Ω F_2)（temp1sst.tex Eq.(6)）、
//      κ_t = c_p μ_t / Pr_t（Pr_t = 0.90）。Ω = |∂v/∂x − ∂u/∂y|（2D 渦度大きさ）。
//    - ブレンディング: F_1 = tanh(arg_1^4), F_2 = tanh(arg_2^2)（Eq.(10)-(14)）、
//      φ = F_1 φ_1 + (1 − F_1) φ_2（Eq.(7)）。CD_{kω} 下限 1e-20（1994 版）。
//    - 生成項リミッタ: P̃_k = min(max(P, 0), 20 β* ρ ω k)（Eq.(38)）。
//    - 陰線形化:
//      k 式: s_0 = P̃_k, Λ_0 = β* ρ ω（有効源 s_0 − Λ_0 k = P̃_k − β* ρ ω k）。
//      ω 式: s_1 = (γ/ν_t) P̃_k + max(CD, 0),
//            Λ_1 = β ρ ω + max(−CD, 0)/ω（有効源 s_1 − Λ_1 ω が Eq.(2) と一致）。
//    - 下限クリップ（1 種のみ）: k ≥ 0.0、ω ≥ 1e-10（1/ω のゼロ除算防止）。
//    - 定数（temp1sst.tex Eq.(25)-(35)）: σ_k1=0.85, σ_ω1=0.5, β_1=0.075,
//      σ_k2=1.0, σ_ω2=0.856, β_2=0.0828, β*=0.09, κ=0.41, a_1=0.31,
//      γ_i = β_i/β* − σ_ωi κ² / √β*。
// ③ 対応する設計書セクション (Design Reference):
//    - openspec/changes/s6-turbulence-2d/tasks.md 6.1〜6.5
//    - docs/s6_implementation.md（SST の版 = Menter 1994 SSTm）
//    - datasets/knowledge/tmr_equations/temp1sst.tex（Eq.(1)〜(39)）
// ============================================================================
#include <span>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans {

class SstModel final : public TurbulenceModel, public MultiTransportSource {
 public:
  // 構築時に n_scalars == 2 と壁距離の全定義を検査する。
  // omega_floor は ω の下限クリップ値（既定 kMinOmega=1e-10）。
  // use_log_omega=true のとき scalar(1) を Bassi et al. (2005) の ω̃ = ln(ω) として扱う。
  SstModel(const TurbField& field, const WallDistanceField& dist,
           double omega_floor = kMinOmega, bool use_log_omega = false);

  // μ_t = ρ a_1 k / max(a_1 ω, Ω F_2)、κ_t = c_p μ_t / Pr_t。
  // NOLINTBEGIN(bugprone-easily-swappable-parameters): TurbulenceModel 固定の署名
  void compute_eddy_viscosity(
      const Mesh& mesh, const IdealGas& gas, std::span<const Primitive> prim,
      std::span<const double> grad_u, std::span<const double> grad_v,
      std::span<const double> grad_w,
      std::span<const double> mu_mol, std::span<double> mu_t_out,
      std::span<double> kappa_t_out) const override;
  // NOLINTEND(bugprone-easily-swappable-parameters)

  int n_scalars() const override { return 2; }
  void evaluate_cell(const MultiTransportCellContext& ctx,
                     MultiTransportCellResult& out) const override;
  double clip_floor(int scalar_idx) const override;
  bool use_log_omega() const { return use_log_omega_; }

  // 検証・Gate 用の公開純関数（temp1sst.tex Eq.(6),(7),(10)-(14)）。
  static double blend(double f1, double phi1, double phi2) {
    return f1 * phi1 + (1.0 - f1) * phi2;
  }
  static double blending_f1(double k, double omega, double d, double nu, double rho,
                            double grad_k_dot_grad_w);
  static double blending_f2(double k, double omega, double d, double nu);
  static double eddy_viscosity(double rho, double k, double omega, double vort_mag,
                               double f2);
  static double omega_from_log(double tilde_omega);

  // Menter (1994) SSTm 定数（temp1sst.tex Eq.(25)-(35),(38)）。
  static constexpr double kSigmaK1 = 0.85;
  static constexpr double kSigmaW1 = 0.5;
  static constexpr double kBeta1 = 0.075;
  static constexpr double kSigmaK2 = 1.0;
  static constexpr double kSigmaW2 = 0.856;
  static constexpr double kBeta2 = 0.0828;
  static constexpr double kBetaStar = 0.09;
  static constexpr double kSqrtBetaStar = 0.3;  // sqrt(0.09) 厳密値
  static constexpr double kKappa = 0.41;
  static constexpr double kA1 = 0.31;
  static constexpr double kGamma1 =
      kBeta1 / kBetaStar - kSigmaW1 * kKappa * kKappa / kSqrtBetaStar;
  static constexpr double kGamma2 =
      kBeta2 / kBetaStar - kSigmaW2 * kKappa * kKappa / kSqrtBetaStar;
  static constexpr double kProdLimitCoeff = 20.0;
  static constexpr double kCdFloor = 1.0e-20;
  static constexpr double kPrT = 0.90;
  static constexpr double kMinK = 0.0;
  static constexpr double kMinOmega = 1.0e-10;
  static constexpr double kMinLogOmega = -30.0;
  static constexpr double kMaxLogOmega = 50.0;

 private:
  const TurbField& field_;
  const WallDistanceField& dist_;
  double omega_floor_ = kMinOmega;
  bool use_log_omega_ = false;
};

}  // namespace rans
