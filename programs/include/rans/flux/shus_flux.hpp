#pragma once
// ============================================================================
// ① 役割 (Role):
//    SHUS (Simple High-resolution Upwind Scheme・嶋・城之内) 数値流束の面一括評価部品。
//    立石敦 博士論文 (2015) 第4章 §4.1.2 が採用した流束で、圧力項を FVS 風の β± 分割で、
//    移流項（質量流束）を Roe FDS 由来の係数で風上化する。Roe 系統・AUSM 系統とは
//    独立した棚卸し対象の流束オプション（パラメータなし・引数なし構築）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::ShusFlux : InviscidFlux
//      数値流束  Ê = m·φ + p^{1/2}·N                          (論文 Eq. 4.12)
//        φ = (1, v1, v2, v3, h) は sign(m) 風上状態の評価値（下記決め打ち）、
//        N = (ξx, ξy, ξz, −ξt) → 当ソルバでは面積ベクトル (n·S, 静止格子で ξt=0)。
//      p^{1/2} = β⁺ p⁺ + β⁻ p⁻                                 (Eq. 4.13)
//        β± = ¼(2 ∓ M±)(M± ± 1)²  (−1 < M± < 1)               (Eq. 4.14)
//        β⁺ = 1, β⁻ = 0 (M± > 1) / β⁺ = 0, β⁻ = 1 (M± < −1)   (Eq. 4.15/4.16)
//      m = ½[(ρV)⁺+(ρV)⁻] − |V̄|Δρ − ½(|M̄+1|−|M̄−1|)ρ̄ΔV
//          − ½(|M̄+1|+|M̄−1|−2|M̄|)Δp/c̄                        (Eq. 4.17)
//        M̄ = V̄/c̄, V̄ = (V⁺+V⁻)/2, ρ̄ = (ρ⁺+ρ⁻)/2             (Eq. 4.18)
//        （当実装は非構造 FVM の面単位。q⁺ = q_R・q⁻ = q_L の対応で Δq = q⁺−q⁻ = q_R−q_L）
//      c̄ = sqrt(γ(p⁺+p⁻)/(ρ⁺+ρ⁻))（算術平均。論文に「音速平均の選択には鈍感」注記）(Eq. 4.19)
//      決め打ち（spec 2026-11-20 実装の決め打ち・論文本文に未定義の 2 点）:
//        M± = Vn±/c̄（界面平均音速）、φ（速度・全エンタルピ）は sign(m) 風上選択。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/specs/2026-11-20-shus-slau-flux-design.md（式・決め打ち・Gate の正本）
//    - docs/architecture_design.md §4.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2（Eq. 4.12〜4.19 を逐語転記）
//    - 参考: 後続の slau_flux.hpp（SLAU・派生流束）は β± を意図的複製する予定で、
//      両流束間の式一致は検証対象（変更時は両者を突合すること）
// ============================================================================
#include "rans/flux/inviscid_flux.hpp"

namespace rans {

class ShusFlux final : public InviscidFlux {
 public:
  ShusFlux() = default;

  void compute_faces(const Mesh& mesh, const IdealGas& gas,
                     std::span<const Conservative> qL,
                     std::span<const Conservative> qR,
                     std::span<const Primitive> wL,
                     std::span<const Primitive> wR,
                     ResidualWorkspace& ws) const override;

  Flux5 evaluate_single(const IdealGas& gas, const Conservative& qL,
                        const Conservative& qR, const double n[3], double area,
                        double* spec_rad_out = nullptr) const override;
};

}  // namespace rans
