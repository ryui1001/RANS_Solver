// ============================================================================
// ① 役割 (Role):
//    SstModel（Menter 1994 / TMR SSTm）の実装。F_1/F_2 ブレンディング、渦粘性閉包、
//    および k・ω 2 方程式の拡散係数・生成・破壊・交差拡散の陰線形化を担う。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - blending_f1 / blending_f2 / eddy_viscosity: temp1sst.tex Eq.(6),(10)-(14)。
//    - compute_eddy_viscosity(): セルループ内分岐なしで μ_t / κ_t を一括算出。
//    - evaluate_cell(): 動的拡散係数 μ + σ_k μ_t, μ + σ_ω μ_t、
//      生成項リミッタ P̃_k = min(max(P, 0), 20 β* ρ ω k)、
//      破壊項の陰化（Λ_k = β* ρ ω, Λ_ω = β ρ ω + max(−CD, 0)/ω）を返す。
// ③ 対応する設計書セクション (Design Reference):
//    - openspec/changes/s6-turbulence-2d/tasks.md 6.1〜6.5
//    - datasets/knowledge/tmr_equations/temp1sst.tex（Eq.(1)〜(39)）
// ============================================================================
#include "rans/turb/sst_model.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>

#include "rans/core/parallel_for.hpp"
#include "rans/grad/gradient_bank.hpp"

namespace rans {
namespace {

constexpr double kTiny = std::numeric_limits<double>::min();

}  // namespace

SstModel::SstModel(const TurbField& field, const WallDistanceField& dist,
                   double omega_floor, bool use_log_omega)
    : field_(field), dist_(dist), omega_floor_(omega_floor), use_log_omega_(use_log_omega) {
  if (field_.n_scalars() != 2) {
    throw SolverError(ErrCode::CountMismatch,
                      "SstModel: k と ω の 2 スカラーが必要",
                      std::to_string(field_.n_scalars()));
  }
  if (!std::isfinite(omega_floor_) || !(omega_floor_ > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter,
                      "SstModel: omega_floor は有限かつ正でなければならない");
  }
  (void)field_.scalar(0);
  (void)field_.scalar(1);
  dist_.check_all_defined("SstModel");
  dist_.check_finite_positive("SstModel");
}

double SstModel::blending_f1(double k, double omega, double d, double nu, double rho,
                             double grad_k_dot_grad_w) {
  const double k_pos = std::max(k, 0.0);
  const double w_pos = std::max(omega, kMinOmega);
  const double d_pos = std::max(d, kTiny);
  const double d2 = d_pos * d_pos;
  const double cd_kw =
      std::max(2.0 * rho * kSigmaW2 * grad_k_dot_grad_w / w_pos, kCdFloor);
  const double term1 = std::sqrt(k_pos) / (kBetaStar * w_pos * d_pos);
  const double term2 = 500.0 * nu / (d2 * w_pos);
  const double term3 = 4.0 * rho * kSigmaW2 * k_pos / (cd_kw * d2);
  const double arg1 = std::min(std::max(term1, term2), term3);
  const double arg1_2 = arg1 * arg1;
  return std::tanh(arg1_2 * arg1_2);
}

double SstModel::blending_f2(double k, double omega, double d, double nu) {
  const double k_pos = std::max(k, 0.0);
  const double w_pos = std::max(omega, kMinOmega);
  const double d_pos = std::max(d, kTiny);
  const double term1 = 2.0 * std::sqrt(k_pos) / (kBetaStar * w_pos * d_pos);
  const double term2 = 500.0 * nu / (d_pos * d_pos * w_pos);
  const double arg2 = std::max(term1, term2);
  return std::tanh(arg2 * arg2);
}

double SstModel::eddy_viscosity(double rho, double k, double omega, double vort_mag,
                                double f2) {
  const double k_pos = std::max(k, 0.0);
  const double w_pos = std::max(omega, kMinOmega);
  const double denom = std::max(kA1 * w_pos, std::abs(vort_mag) * f2);
  return rho * kA1 * k_pos / std::max(denom, kTiny);
}

double SstModel::omega_from_log(double tilde_omega) {
  return std::exp(std::clamp(tilde_omega, kMinLogOmega, kMaxLogOmega));
}

void SstModel::compute_eddy_viscosity(
    const Mesh& mesh, const IdealGas& gas, std::span<const Primitive> prim,
    std::span<const double> grad_u, std::span<const double> grad_v,
    std::span<const double> grad_w,
    std::span<const double> mu_mol, std::span<double> mu_t_out,
    std::span<double> kappa_t_out) const {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const std::span<const double> k_arr = field_.scalar(0);
  const std::span<const double> w_arr = field_.scalar(1);
  if (k_arr.size() != nc || w_arr.size() != nc || prim.size() != nc ||
      mu_mol.size() != nc || grad_u.size() != 3 * nc || grad_v.size() != 3 * nc ||
      grad_w.size() != 3 * nc ||
      mu_t_out.size() != nc || kappa_t_out.size() != nc ||
      dist_.distance.size() != nc) {
    throw SolverError(ErrCode::CountMismatch, "SstModel: span size mismatch");
  }

  const double cp_over_prt = gas.cp() / kPrT;
  parallel_for(0, mesh.n_cells, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    const double rho = std::max(prim[c].rho, kTiny);
    const double nu = mu_mol[c] / rho;
    const double d = dist_.distance[c];
    const double gu[3] = {grad_u[3 * c], grad_u[3 * c + 1], grad_u[3 * c + 2]};
    const double gv[3] = {grad_v[3 * c], grad_v[3 * c + 1], grad_v[3 * c + 2]};
    const double gw[3] = {grad_w[3 * c], grad_w[3 * c + 1], grad_w[3 * c + 2]};
    const double vort = vorticity_magnitude_3d(gu, gv, gw);
    const double w_val = use_log_omega_ ? omega_from_log(w_arr[c]) : w_arr[c];
    const double f2 = blending_f2(k_arr[c], w_val, d, nu);
    const double mu_t = eddy_viscosity(rho, k_arr[c], w_val, vort, f2);
    mu_t_out[c] = mu_t;
    kappa_t_out[c] = cp_over_prt * mu_t;
  });
}

void SstModel::evaluate_cell(const MultiTransportCellContext& ctx,
                             MultiTransportCellResult& out) const {
  const double k = std::max(ctx.phi[0], 0.0);
  const double tilde_w =
      use_log_omega_ ? std::clamp(ctx.phi[1], kMinLogOmega, kMaxLogOmega) : 0.0;
  const double w = use_log_omega_ ? std::exp(tilde_w) : std::max(ctx.phi[1], kMinOmega);
  const double rho = std::max(ctx.rho, kTiny);
  const double d = std::max(ctx.d_wall, kTiny);
  const double grad_k_dot_grad_w =
      use_log_omega_ ? (w * ctx.grad_phi0_dot_grad_phi1) : ctx.grad_phi0_dot_grad_phi1;

  const double f1 = blending_f1(k, w, d, ctx.nu, rho, grad_k_dot_grad_w);
  const double f2 = blending_f2(k, w, d, ctx.nu);

  const double sigma_k = blend(f1, kSigmaK1, kSigmaK2);
  const double sigma_w = blend(f1, kSigmaW1, kSigmaW2);
  const double beta = blend(f1, kBeta1, kBeta2);
  const double gamma = blend(f1, kGamma1, kGamma2);

  const double mu_t = eddy_viscosity(rho, k, w, ctx.omega_vort, f2);
  const double diff_w = ctx.mu_mol + sigma_w * mu_t;
  out.diffusivity[0] = ctx.mu_mol + sigma_k * mu_t;
  out.diffusivity[1] = diff_w;

  // 3D 圧縮性 Boussinesq 生成項（TMR SSTm 規約）と 20 倍リミッタ（temp1sst.tex Eq.(38)）。
  const double gu[3] = {ctx.du_dx, ctx.du_dy, ctx.du_dz};
  const double gv[3] = {ctx.dv_dx, ctx.dv_dy, ctx.dv_dz};
  const double gw[3] = {ctx.dw_dx, ctx.dw_dy, ctx.dw_dz};
  const double strain_term = std::max(0.0, strain_invariant_3d(gu, gv, gw));
  const double p_raw = mu_t * strain_term;
  const double p_cap = kProdLimitCoeff * kBetaStar * rho * w * k;
  const double p_lim = std::min(p_raw, p_cap);

  // k 方程式: s_0 = P̃_k、破壊は陰項 −Λ_0·k で全権表現（Λ_0 = β* ρ ω）。
  out.s_explicit[0] = p_lim;
  out.d_implicit[0] = kBetaStar * rho * w;

  const double p_omega_cap = p_cap / std::max(mu_t, kTiny);
  const double p_omega = gamma * rho * std::min(strain_term, p_omega_cap);
  if (use_log_omega_) {
    // Bassi et al. (2005) ω̃ = ln(ω) 変換:
    //   S_ω̃ = (μ + σ_ω μ_t)|∇ω̃|² + P_ω/ω − β ρ ω + 2(1−F_1)ρ σ_ω2 (∇k·∇ω̃)/ω
    //   破壊 −β ρ e^{ω̃} を Newton 線形化し、不動点で厳密一致かつ Λ_1 = β ρ ω > 0。
    const double cd_tilde =
        2.0 * (1.0 - f1) * rho * kSigmaW2 * ctx.grad_phi0_dot_grad_phi1 / w;
    const double beta_rho_w = beta * rho * w;
    out.s_explicit[1] = diff_w * ctx.grad_phi1_sq + p_omega / w + cd_tilde +
                        beta_rho_w * (tilde_w - 1.0);
    out.d_implicit[1] = beta_rho_w;
    return;
  }

  const double cd =
      2.0 * (1.0 - f1) * rho * kSigmaW2 * ctx.grad_phi0_dot_grad_phi1 / w;
  const double cd_pos = std::max(cd, 0.0);
  const double cd_neg = std::min(cd, 0.0);

  out.s_explicit[1] = p_omega + cd_pos;
  out.d_implicit[1] = beta * rho * w + (-cd_neg) / w;
}

double SstModel::clip_floor(int scalar_idx) const {
  if (scalar_idx == 0) return kMinK;
  if (scalar_idx == 1) return use_log_omega_ ? kMinLogOmega : omega_floor_;
  throw SolverError(ErrCode::InvalidParameter,
                    "SstModel::clip_floor: scalar_idx out of range",
                    std::to_string(scalar_idx));
}

}  // namespace rans
