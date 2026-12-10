#pragma once
// ============================================================================
// ① 役割 (Role):
//    SA(Spalart-Allmaras) 1 方程式乱流モデル。渦粘性・乱流熱伝導率の閉包と、
//    ν̂ 輸送方程式の生成・破壊・c_b2 勾配源項および陰係数 Λ を提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::SaModel: TurbulenceModel と TransportSource の両方を実装する。
//    - χ = ν̂/ν、ν = μ_mol/ρ、μ_t = ρν̂f_v1(χ)、κ_t = c_p·μ_t/Pr_t
//      （temp1.tex 登場順 Eq.(2),(25),(22),(23) と Pr_t=0.90）。
//    - Ŝ = Ω + ν̂f_v2/(κ²d²)（Eq.(4),(5)）、
//      r = min[ν̂/(Ŝκ²d²), 10]（Eq.(8)）、g = r + c_w2(r⁶−r)（Eq.(7)）、
//      f_w = g[(1+c_w3⁶)/(g⁶+c_w3⁶)]^{1/6}（Eq.(6)）、
//      f_t2 = c_t3 exp(−c_t4 χ²)（Eq.(9)）。
//    - P = c_b1(1−f_t2)Ŝν̂、D = [c_w1 f_w − c_b1/κ²·f_t2](ν̂/d)²（Eq.(1) の破壊括弧全体）、
//      s_out = P + c_b1/κ²·f_t2·q + c_b2/σ·|∇ν̂|²（q=(ν̂_old/d)²）、
//      Λ = c_w1 f_w ν̂_old/d²（破壊の主項 c_w1 f_w(ν̂/d)² の陰化係数）。
//      陰化するのは破壊の主項のみ。破壊項は陰項 −Λ·ν̂_new が全権表現（2026-11-24 裁定）。
//      s_out へ破壊の主項を入れると対角 +Λφ と合わせて定常不動点で破壊が二重計上され、
//      有効源が P − 2×(破壊の主項) + f_t2 寄与 + grad になる。
//      陰項込みの有効源 s − Λν̂ が temp1.tex Eq.(1) と一致する。
//      f_t2 寄与は正（生成側）なので明示・ν̂_old 凍結で s_out へ加え、対角 Λ には入れない。
//    - Ω は ScalarTransport::prepare が ctx.omega へ 2D の
//      |∂v/∂x − ∂u/∂y|（gradient_evaluator.cpp の grad3[3c+k] layout）で入れる。
//    - Ŝ ≤ 0 のとき r = 0（0/0 回避。均一流 + ν̂=0 で NaN を出さない）。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 6
//    - openspec/changes/s6-turbulence-2d/design.md
//    - datasets/knowledge/tmr_equations/temp1.tex（Eq. 番号は登場順。本文コメント参照）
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

class SaModel final : public TurbulenceModel, public TransportSource {
 public:
  // 構築時に壁距離の全定義を検査し、sentinel(-1) が源項へ流入するのを防ぐ。
  // use_ft2=true が原典 SA（既定・既存ゲートとビット一致）、false が NASA TMR 標準 SA-noft2。
  // sa_neg=true で Allmaras et al. (2012) の SA-neg 負値分岐を有効化する。
  SaModel(const TurbField& field, const WallDistanceField& dist, bool use_ft2 = true,
          bool sa_neg = false);

  // μ_t = ρ·ν̂·f_v1(χ)、χ = ν̂/ν（ν = mu_mol/ρ）。κ_t = c_p·μ_t/Pr_t。
  // grad_u / grad_v は Ω 計算用の共通引数。Ω は既に ctx.omega で供給されるため
  // ここでは参照しない（層流モデルと同じく署名追従のみ）。
  // NOLINTBEGIN(bugprone-easily-swappable-parameters): 計画書 Task 6 固定の署名
  void compute_eddy_viscosity(
      const Mesh& mesh, const IdealGas& gas, std::span<const Primitive> prim,
      std::span<const double> grad_u, std::span<const double> grad_v,
      std::span<const double> grad_w,
      std::span<const double> mu_mol, std::span<double> mu_t_out,
      std::span<double> kappa_t_out) const override;
  // NOLINTEND(bugprone-easily-swappable-parameters)

  // s_out = P + c_b1/κ²·f_t2·q + c_b2/σ|∇ν̂|²（q=(ν̂_old/d)²。
  // 破壊の主項 c_w1 f_w q は入れない — 陰項 −Λ·ν̂_new が全権表現。
  // 不動点で temp1.tex Eq.(1) と一致）。
  // d_implicit_out = Λ = c_w1 f_w ν̂_old/d²（f_t2 寄与は陰化しない）。
  // Λ の f_w と ν̂_old は前反復凍結（ScalarTransport::step 入口の 1 回評価）。
  // NOLINTBEGIN(bugprone-easily-swappable-parameters): インタフェース固定の署名
  void evaluate(const TransportCellContext& ctx, double& s_out,
                double& d_implicit_out) const override;
  // NOLINTEND(bugprone-easily-swappable-parameters)

  // 診断専用。evaluate() と同じ式で生成・f_t2・勾配・破壊・Ŝ・r・f_* を返す。
  // evaluate() はこの結果から s_out / d_implicit を組み立てる（二重実装にしない）。
  void evaluate_terms(const TransportCellContext& ctx,
                      TransportSourceTerms& out) const override;
  double diffusion_factor(double nu_hat, double nu) const override;
  double clip_floor() const override;

  bool sa_neg() const { return sa_neg_; }

  static double f_v1(double chi);
  static double f_v2(double chi);
  static double f_w(double r);
  static double f_n(double chi);

  // temp1.tex Eq.(12),(13),(14),(15),(16),(17),(18),(19),(20),(21) + Allmaras (2012) c_n1。
  static constexpr double kCb1 = 0.1355;
  static constexpr double kSigma = 2.0 / 3.0;
  static constexpr double kCb2 = 0.622;
  static constexpr double kKappa = 0.41;
  static constexpr double kCw2 = 0.3;
  static constexpr double kCw3 = 2.0;
  static constexpr double kCv1 = 7.1;
  static constexpr double kCt3 = 1.2;
  static constexpr double kCt4 = 0.5;
  static constexpr double kCn1 = 16.0;
  static constexpr double kCw1 = kCb1 / (kKappa * kKappa) + (1.0 + kCb2) / kSigma;
  static constexpr double kPrT = 0.90;

 private:
  const TurbField& field_;
  bool use_ft2_ = true;
  bool sa_neg_ = false;
};

}  // namespace rans
