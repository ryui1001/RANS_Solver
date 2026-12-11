#pragma once
// ============================================================================
// ① 役割 (Role):
//    SLAU (Simple Low-dissipation AUSM・Shima & Kitamura 2009) 数値流束の面一括評価部品。
//    全速度域で係数調整パラメータゼロを設計方針とする圧力流入分割型流束。
//    権威ある参照式は SU2 の ausm_slau kernel（ローカルコピー
//    /tmp/opencode/ausmref/su2_ausm.cpp L742-782・CUpwSLAU_Flow::
//    ComputeMassAndPressureFluxes。算術順序は当リポジトリ流儀へ正規化・差 ≤1 ulp、
//    コピー来歴は同ディレクトリ README）。質量流束の Δp 散逸項は 2026-11-21 B案人間
//    承認により spec・実装とも開発者系係数 χ/2aF（½ 内側・SU2 L760 と一致）へ切替済み
//    （下記 ② と slau_flux.cpp の注記）。
//    Δp 項の文献突合（2026-11-20 完了）: SLAU 開発者自身の公開文献（下記 ③ の
//    Kitamura & Shima 2013 Eq.(2.3i) など）はすべて ½ 内側（χ/2aF・SU2 と一致）。
//    旧実装の ½ 外側 χ/aF は arXiv:2502.02570 Eq.(3.4)（第 3 者）と同形の、開発者式に
//    対し散逸係数 2 倍の既知変種で B案切替により解消。Shima-Kitamura 原文 PDF 自体は
//    有料で未取得のまま。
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
//      ṁ = ½[ρ_L(Vn_L+V̂_L) + ρ_R(Vn_R−V̂_R)] − ½(χ/aF)(p_R−p_L)（SU2 L760 と係数・
//        符号一致・実効係数 χ/2aF。SU2 側は 0.5 分配形で算術順序のみ ≤1 ulp 差。
//        2026-11-21 B案人間承認で旧 spec 採用の ½ 外側 χ/aF（散逸係数 2 倍の既知変種）
//        から開発者式へ切替）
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
//    - 突合確認（2026-11-20）・2026-11-21 B案人間承認で開発者式へ切替済み: Kitamura & Shima,
//      "Towards shock-stable and accurate hypersonic heating computations: A new
//      pressure flux for AUSM-family schemes", J. Comput. Phys. 245, 62-83 (2013)
//      — SLAU 開発者自身が SLAU 質量流束を再掲した Eq.(2.3i) は −(χ/c1/2)Δp が
//      ½ の内側（実効 χ/2c1/2・SU2 と一致）。preprint PDF:
//      https://researchmap.jp/read0149739/published_papers/4866806/attachment_file.pdf
//    - 開発者系再掲の追加証拠（いずれも ½ 内側）: Kitamura et al., ECCOMAS CFD 2010
//      Eq.(4c)、Commun. Comput. Phys. 10(1), 2011 Eq.(2.9c)（preprint PDF:
//      http://www.aero.ynu.ac.jp/Preprint_Kitamuraetal2011CiCP_LowSpeeds.pdf）。
//      旧実装の ½ 外側 χ/aF 形は arXiv:2502.02570 Eq.(3.4)（第 3 者・
//      https://arxiv.org/html/2502.02570v1 §3.1）とのみ一致。原文
//      （Shima & Kitamura, AIAA J. 49(8), 2011・doi:10.2514/1.J050905）は有料で未取得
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

  Flux5 evaluate_single_mrf(const IdealGas& gas, const Conservative& qL,
                            const Conservative& qR, const double n[3], double area,
                            const double vg[3],
                            double* spec_rad_out = nullptr) const override;

  void compute_slip_patch(const Mesh& mesh, const BoundaryPatch& patch,
                          const IdealGas& gas, std::span<const Primitive> prim,
                          const StateField& states,
                          ResidualWorkspace& ws) const override;
};

}  // namespace rans
