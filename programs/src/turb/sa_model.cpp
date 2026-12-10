// ============================================================================
// ① 役割 (Role):
//    SaModel の実装。temp1.tex の SA 閉包を μ_t/κ_t 評価と源項evaluateへ対応付ける。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - f_v1/f_v2/f_w: temp1.tex Eq.(22),(5),(7),(6) を χ=0 と χ→∞ で安定な形に変形。
//    - compute_eddy_viscosity: μ_t = ρν̂f_v1(χ)、κ_t = c_p μ_t/Pr_t。
//    - evaluate: P = c_b1(1−f_t2)Ŝν̂、
//      s_out = P + c_b1/κ²·f_t2·q + c_b2/σ|∇ν̂|²（q=(ν̂_old/d)²）、
//      Λ = c_w1 f_w ν̂_old/d²（破壊の主項 c_w1 f_w(ν̂/d)² の陰化係数）。
//      D は temp1.tex Eq.(1) の括弧全体 [c_w1 f_w − c_b1/κ²·f_t2](ν̂/d)² を指し、
//      陰化するのは破壊の主項のみ。破壊項は陰項 −Λ·ν̂_new が全権表現。
//      s_out に破壊の主項を入れると対角 +Λφ と合わせて定常不動点で破壊が二重計上され、
//      有効源が P − 2×(破壊の主項) + f_t2 寄与 + grad になる（2026-11-24 裁定）。
//      Ŝ≤0 では r=0 として 0/0 を回避する（tmr_pages noteonrunning の趣旨）。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 6
//    - openspec/changes/s6-turbulence-2d/design.md
//    - datasets/knowledge/tmr_equations/temp1.tex（Eq. 番号は登場順）
// ============================================================================
#include "rans/turb/sa_model.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

#include "rans/core/parallel_for.hpp"

namespace rans {
namespace {

// ν や Ŝ の特異点を避ける正の最小値。0 除算を有限値へ追いやるためだけに使う。
constexpr double kTiny = std::numeric_limits<double>::min();

}  // namespace

SaModel::SaModel(const TurbField& field, const WallDistanceField& dist, bool use_ft2,
                 bool sa_neg)
    : field_(field), use_ft2_(use_ft2), sa_neg_(sa_neg) {
  if (field_.n_scalars() < 1) {
    throw SolverError(ErrCode::CountMismatch, "SaModel: ν̂ スカラーが無い");
  }
  (void)field_.scalar(0);  // スカラー番号の範囲検査
  dist.check_all_defined("SaModel");
}

double SaModel::f_v1(double chi) {
  // temp1.tex Eq.(22): f_v1 = χ³/(χ³ + c_v1³)。
  // 同値の 1/(1 + (c_v1/χ)³) を使うと χ=0 で 0、χ→∞ で 1 の極限が出る。
  // χ³ を直接作ると大 χ で inf/inf になり、μ_t が NaN になるためである。
  const double x = std::max(chi, 0.0);
  const double t = kCv1 / x;  // x = 0 のとき inf（IEEE 浮動小数では例外にならない）
  return 1.0 / (1.0 + t * t * t);
}

double SaModel::f_v2(double chi) {
  // temp1.tex Eq.(5): f_v2 = 1 − χ/(1 + χ f_v1)。
  // χ/(1+χf_v1) = 1/(1/χ + f_v1) と変形し、大 χ の inf/inf を避ける。
  const double x = std::max(chi, 0.0);
  return 1.0 - 1.0 / (1.0 / x + f_v1(x));
}

double SaModel::f_w(double r) {
  // temp1.tex Eq.(7): g = r + c_w2(r⁶ − r)。
  // temp1.tex Eq.(6): f_w = g[(1 + c_w3⁶)/(g⁶ + c_w3⁶)]^{1/6}。
  // r のクリップ（Eq.(8) の min[...,10]）は呼び出し側 evaluate が行う。
  const double r3 = r * r * r;
  const double r6 = r3 * r3;
  const double g = r + kCw2 * (r6 - r);
  const double g3 = g * g * g;
  const double g6 = g3 * g3;
  const double cw3_2 = kCw3 * kCw3;
  const double cw3_6 = cw3_2 * cw3_2 * cw3_2;
  return g * std::pow((1.0 + cw3_6) / (g6 + cw3_6), 1.0 / 6.0);
}

double SaModel::f_n(double chi) {
  if (chi >= 0.0) return 1.0;
  // Allmaras, Johnson & Spalart (2012) ICCFD7-1902: f_n = (c_n1 + χ³) / (c_n1 − χ³)
  if (std::abs(chi) > 1.0e4) {
    const double inv = kCn1 / (chi * chi * chi);
    return (inv + 1.0) / (inv - 1.0);
  }
  const double chi3 = chi * chi * chi;
  return (kCn1 + chi3) / (kCn1 - chi3);
}

double SaModel::diffusion_factor(double nu_hat, double nu) const {
  if (!sa_neg_ || nu_hat >= 0.0) return 1.0;
  return f_n(nu_hat / std::max(nu, kTiny));
}

double SaModel::clip_floor() const {
  return sa_neg_ ? -std::numeric_limits<double>::infinity() : 0.0;
}

void SaModel::compute_eddy_viscosity(
    const Mesh& mesh, const IdealGas& gas, std::span<const Primitive> prim,
    std::span<const double> grad_u, std::span<const double> grad_v,
    std::span<const double> grad_w,
    std::span<const double> mu_mol, std::span<double> mu_t_out,
    std::span<double> kappa_t_out) const {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const std::span<const double> nu_hat = field_.scalar(0);
  if (nu_hat.size() != nc || prim.size() != nc || mu_mol.size() != nc ||
      grad_u.size() != 3 * nc || grad_v.size() != 3 * nc ||
      grad_w.size() != 3 * nc ||
      mu_t_out.size() != nc || kappa_t_out.size() != nc) {
    throw SolverError(ErrCode::CountMismatch, "SaModel: span size mismatch");
  }

  // temp1.tex Eq.(25): ν = μ/ρ、Eq.(2): χ = ν̂/ν、Eq.(23): μ_t = ρν̂f_v1。
  // κ_t = c_p·μ_t/Pr_t（Pr_t = 0.90）。ν̂ は step 直後に clip_min(0) 済みだが、
  // ここでも std::max で負値を落とし μ_t ≥ 0 を守る（ループ内分岐なし）。
  const double cp_over_prt = gas.cp() / kPrT;
  parallel_for(0, mesh.n_cells, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    const double nh = std::max(0.0, nu_hat[c]);
    const double nu = mu_mol[c] / std::max(prim[c].rho, kTiny);
    const double chi = nh / std::max(nu, kTiny);  // ν=0, ν̂=0 でも 0/0 にしない
    const double mu_t = prim[c].rho * nh * f_v1(chi);
    mu_t_out[c] = mu_t;
    kappa_t_out[c] = cp_over_prt * mu_t;
  });
}

void SaModel::evaluate_terms(const TransportCellContext& ctx,
                             TransportSourceTerms& out) const {
  const double d = std::max(ctx.d_wall, kTiny);
  const double d2 = d * d;
  if (sa_neg_ && ctx.nu_hat < 0.0) {
    // Allmaras et al. (2012) SA-neg 負値分岐:
    //   P_n = c_b1 (1 − c_t3) Ω ν̂ （use_ft2=false 時は c_b1 Ω ν̂）
    //   D_n = −c_w1 (ν̂/d)² ⇒ −D_n = +c_w1 (ν̂/d)² = −Λ ν̂（Λ = −c_w1 ν̂/d² > 0）
    const double nh_neg = ctx.nu_hat;
    const double chi = nh_neg / std::max(ctx.nu, kTiny);
    const double q = (nh_neg / d) * (nh_neg / d);
    out.production = use_ft2_ ? (kCb1 * (1.0 - kCt3) * ctx.omega * nh_neg)
                              : (kCb1 * ctx.omega * nh_neg);
    out.ft2 = 0.0;
    out.grad = (kCb2 / kSigma) * ctx.grad_nu_hat2;
    out.destruction = -kCw1 * q;
    out.lambda = -kCw1 * nh_neg / d2;
    out.s_tilde = ctx.omega;
    out.s_tilde_clipped = std::max(ctx.omega, kTiny);
    out.r = 0.0;
    out.chi = chi;
    out.f_v1 = 0.0;
    out.f_v2 = 1.0;
    out.f_t2 = use_ft2_ ? kCt3 : 0.0;
    out.f_w = 0.0;
    return;
  }
  const double nh = std::max(0.0, ctx.nu_hat);  // ν̂_old（step 入口で凍結）
  const double chi = nh / std::max(ctx.nu, kTiny);              // Eq.(2)
  const double ft2 = use_ft2_ ? (kCt3 * std::exp(-kCt4 * chi * chi)) : 0.0;  // Eq.(9)
  const double kappa2_d2 = kKappa * kKappa * d2;
  // temp1.tex Eq.(4),(5): Ŝ = Ω + ν̂f_v2/(κ²d²)。Ω は ctx.omega で供給済み。
  const double fv2 = f_v2(chi);
  const double s_hat_raw =
      use_ft2_ ? (ctx.omega + nh * fv2 / kappa2_d2)
               : std::max(ctx.omega + nh * fv2 / kappa2_d2, 0.3 * ctx.omega);

  // temp1.tex Eq.(8): r = min[ν̂/(Ŝκ²d²), 10]。
  // Ŝ ≤ 0 のとき r = 0 とする（tmr_pages noteonrunning の趣旨:
  // 0/0 で NaN を出さず、一様流 + ν̂=0 の適合性を機械精度で保つ）。
  // if 分岐を置かず、Ŝ>0 のときだけ 1 を返すゲート active を乗せる。
  const double s_hat = std::max(s_hat_raw, kTiny);
  const double active = std::min(1.0, std::max(0.0, s_hat_raw / kTiny));
  const double r = std::min(10.0, nh / (s_hat * kappa2_d2)) * active;

  const double fw = f_w(r);
  const double cw1_fw = kCw1 * fw;  // Eq.(6),(7),(16)
  // temp1.tex Eq.(1): 生成 c_b1(1−f_t2)Ŝν̂、破壊括弧（= D）
  // [c_w1 f_w − c_b1/κ²·f_t2](ν̂/d)²、勾配項 c_b2/σ·|∇ν̂|²。
  // D は括弧全体を指す（一次資料の定義）。陰化するのは破壊の主項 c_w1 f_w q のみで、
  // これは s_out へ入れない。陰項 −Λ·ν̂_new が全権表現し、
  // 不動点（ν̂_new = ν̂_old）で有効源 s − Λν̂ が Eq.(1) と一致する。
  // s_out へ破壊の主項と対角 +Λφ を併用すると二重計上になる（2026-11-24 裁定）。
  // f_t2 寄与は符号上プラス（生成側）なので明示・ν̂_old 凍結で s_out へ残す。
  out.production = kCb1 * (1.0 - ft2) * s_hat_raw * nh;
  const double nu_hat_over_d = nh / d;
  const double q = nu_hat_over_d * nu_hat_over_d;
  out.ft2 = (kCb1 / (kKappa * kKappa)) * ft2 * q;
  out.grad = (kCb2 / kSigma) * ctx.grad_nu_hat2;
  out.destruction = cw1_fw * q;

  // 破壊項は陰項 −Λ·ν̂_new で全権表現。Λ = c_w1 f_w ν̂_old/d² は不変で、
  // f_w と ν̂_old は step 入口の 1 回評価で凍結する。
  // +c_b1/κ²·f_t2(ν̂_old/d)² は正寄与なので対角へ入れず（不安定化防止）、s_out 側に残す。
  out.lambda = cw1_fw * nh / d2;

  out.s_tilde = s_hat_raw;
  out.s_tilde_clipped = s_hat;
  out.r = r;
  out.chi = chi;
  out.f_v1 = f_v1(chi);
  out.f_v2 = fv2;
  out.f_t2 = ft2;
  out.f_w = fw;
}

// NOLINTNEXTLINE(bugprone-easily-swappable-parameters): TransportSource 固定の署名
void SaModel::evaluate(const TransportCellContext& ctx, double& s_out,
                       double& d_implicit_out) const {
  // evaluate_terms() の 1 実装から組み立てる（式・丸め順は元の evaluate と同一）。
  TransportSourceTerms t;
  evaluate_terms(ctx, t);
  s_out = t.production + t.ft2 + t.grad;
  d_implicit_out = t.lambda;
}

}  // namespace rans
