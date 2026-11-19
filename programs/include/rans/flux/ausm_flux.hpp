#pragma once
// ============================================================================
// ① 役割 (Role):
//    Liou (2006) AUSM⁺ᵘᵖ 全速度数値流束（圧力-速度連成付き低マッハ整合リーマンソルバ）
//    の面一括評価部品。Roe 系統とは独立した棚卸し対象の流束オプション。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::AusmParams (Kp=1/4, Ku=3/4, sigma=1, M_coaf)
//    - class rans::AusmFlux : InviscidFlux
//      Ṁ = Ma⁺(M_L) + Ma⁻(M_R) − 2Kp·max(1−σM̄²,0)(p_R−p_L)/(f_a(ρ_L+ρ_R)C²)
//      ṁ = C·ρ_upwind(Ṁ)·Ṁ·S
//      p̄ = P⁺(M_L)p_L + P⁻(M_R)p_R − Ku·P⁺P⁻(ρ_L+ρ_R)·f_a·C·(v_R−v_L)·n̂
//      Ma±/P± = AUSM+ 4次多項式分裂（Ma⁻(M) := −Ma⁺(−M), P⁻(M) := P⁺(−M)）、
//      M̄ = rms(|v_L|,|v_R|)/C（全速度）、M_o = sqrt(min(1,max(M̄²,M_coaf²)))、
//      f_a = M_o(2−M_o)、α_c = 3(−4+5f_a²)/16、C = min(c_L,c_R)（音速トランケーション）
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §7.1
//    - docs/superpowers/specs/2026-11-20-ausm-up-flux-design.md
//    - Liou, M.-S., "A sequel to AUSM, Part II: AUSM+-up for all speeds",
//      J. Comput. Phys. 214 (2006) 137-170（実装は公開実装 FEST-3D ausmUP.f90 と突合済み）
// ============================================================================
#include "rans/flux/inviscid_flux.hpp"

namespace rans {

struct AusmParams {
  double Kp = 0.25;      // 圧力-速度連成係数（質量流束側、Liou 2006 §4）
  double Ku = 0.75;      // 圧力-速度連成係数（圧力流束側）
  double sigma = 1.0;    // 連成項の M̄² 減衰（M̄² > 1/sigma で厳密オフ = AUSM+ 極限）
  double M_coaf = 1e-2;  // M̄ 下限（Liou 2006 の M∞ 相当。f_a=0 除算ガードを兼ねる）
};

class AusmFlux final : public InviscidFlux {
 public:
  explicit AusmFlux(AusmParams params = {});

  void compute_faces(const Mesh& mesh, const IdealGas& gas,
                     std::span<const Conservative> qL, std::span<const Conservative> qR,
                     std::span<const Primitive> wL, std::span<const Primitive> wR,
                     ResidualWorkspace& ws) const override;

  Flux5 evaluate_single(const IdealGas& gas, const Conservative& qL,
                        const Conservative& qR, const double n[3], double area,
                        double* spec_rad_out = nullptr) const override;

 private:
  AusmParams params_;
};

}  // namespace rans
