#pragma once
// ============================================================================
// ① 役割 (Role):
//    SLAU (Simple Low-dissipation AUSM・Shima & Kitamura 2009) 数値流束の面一括評価部品。
//    全速度域で係数調整パラメータゼロを設計方針とする圧力流入分割型流束。
//    権威ある参照式は SU2 の ausm_slau kernel（ローカルコピー
//    /tmp/opencode/ausmref/su2_ausm.cpp L742-782・CUpwSLAU_Flow::
//    ComputeMassAndPressureFluxes）。ただし質量流束の Δp 散逸項の括弧位置は
//    SU2 でなく承認済み spec 式に準拠（下記 ② と slau_flux.cpp の注記）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::SlauFlux : InviscidFlux
//      ShusFlux とは質量流束・圧力流束の実装を**共有しない**（設計方針 A案: 相互独立
//      2 実装。検証価値は相互突合にあるため、意図的複製は β± のみで、両ファイルの
//      式一致は Gate の面圧閉形式検査で確認する）
//      aF = (c_L + c_R)/2、c = sqrt(γp/ρ)（SU2 L742・SHUS の c̄=√(γ(pL+pR)/(ρL+ρR)) とは
//        別定義 — ここが両流束の数値差になる）
//      m_L = Vn_L/aF、m_R = Vn_R/aF（SU2 L743-744）
//      M̄o = min(1, √(½(|u|_L²+|u|_R²))/aF)、χ = (1−M̄o)²（SU2 L748-749・全速度 rms）
//      f_rho = −max(min(m_L,0),−1)·min(max(m_R,0),1)（SU2 L750・値域 0..1）
//      V̂ = (ρ_L|Vn_L|+ρ_R|Vn_R|)/(ρ_L+ρ_R)（密度重み・SU2 L754）
//      V̂_L = (1−f_rho)V̂ + f_rho|Vn_L|、V̂_R = (1−f_rho)V̂ + f_rho|Vn_R|（SU2 L755-756）
//      ṁ = ½[ρ_L(Vn_L+V̂_L) + ρ_R(Vn_R−V̂_R)] − (χ/aF)(p_R−p_L)（SU2 L760 対応だが
//        Δp 項は spec/原論文どおり ½ の外側。SU2 コードはこの項を ½ 内側に取り係数 χ/2aF）
//      β⁺(m) = ¼(2−m)(m+1)² (|m|<1) / 1 (m≥1) / 0 (m≤−1)、
//      β⁻(m) = ¼(2+m)(m−1)² (|m|<1) / 0 (m≥1) / 1 (m≤−1)（SU2 L766-772・SHUS Eq.4.14-4.16 と式一致）
//      p_face = ½(p_L+p_R) + ½(β⁺(m_L)−β⁻(m_R))(p_L−p_R)
//               + (1−χ)(β⁺(m_L)+β⁻(m_R)−1)·½(p_L+p_R)（SU2 L779-781・Dissipation=1・SLAU2 でない方）
//      Ê = (ṁ, ṁ·u_up + p_face·n_xS, ..., ṁ·H_up)。H・速度成分は sign(ṁ) 風上
//        （spec 決め打ち・SHUS と同じ選択。SU2 も同様に上流側 ρ,H を使う）
//      β± は shus_flux.cpp の同型関数と式一致させること（変更時は両ファイルを確認）。
//      SLAU2（第3項を ρ̄c̄U 型へ差し替えた版・SU2 L782）は対象外（spec 非目標）。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/specs/2026-11-20-shus-slau-flux-design.md（式・決め打ち・Gate の正本）
//    - docs/architecture_design.md §4.2, §7.1
//    - Shima & Kitamura, "Parametrization of AUSM-Family Schemes for Computational
//      CFD" AIAA J. 47(2), 2009（SU2 コピー L742-782 と逐語突合のうえ転記）
//    - 参考: shus_flux.hpp（親流束 SHUS。β± 以外の kernel は別式で共有しない）
// ============================================================================
#include "rans/flux/inviscid_flux.hpp"

namespace rans {

class SlauFlux final : public InviscidFlux {
 public:
  SlauFlux() = default;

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
