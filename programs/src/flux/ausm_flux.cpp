// ============================================================================
// ① 役割 (Role):
//    AusmFlux（Liou 2006 AUSM⁺ᵘᵖ）の面一括評価・単面評価と 4 次多項式分裂の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - ausm_up_kernel(): ṁ / p̄ / 上 wind エネルギー流束（ヘッダの数式参照）
//    - AusmFlux::compute_faces()（2-pass 並列・roe_flux と同型）, AusmFlux::evaluate_single()
//    - Ma⁻(M) := −Ma⁺(−M), P⁻(M) := P⁺(−M)（反射対称性を定義から保証し、
//      F(qL,qR,n) = −F(qR,qL,−n) の逆対称性をビット単位で保つ）
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/specs/2026-11-20-ausm-up-flux-design.md
//    - Liou 2006 JCP 214:137-170（FEST-3D ausmUP.f90 実装と突合）
// ============================================================================
#include "rans/flux/ausm_flux.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <exception>
#include <span>

#include "rans/core/parallel_for.hpp"
#include "rans/core/state.hpp"

namespace rans {
namespace {

void validate_ausm_params(const AusmParams& p) {
  const double vals[4] = {p.Kp, p.Ku, p.sigma, p.M_coaf};
  const char* names[4] = {"Kp", "Ku", "sigma", "M_coaf"};
  for (int i = 0; i < 4; ++i) {
    if (!std::isfinite(vals[i]) || vals[i] < 0.0) {
      throw SolverError(ErrCode::InvalidParameter,
                        std::string("invalid AusmParams: ") + names[i]);
    }
  }
  if (!(p.M_coaf > 0.0) || p.M_coaf > 1.0) {
    throw SolverError(ErrCode::InvalidParameter,
                      "AusmParams.M_coaf must be in (0, 1]");
  }
}

// AUSM+ 4 次多項式分裂（Liou 2006 §3）。|M|>=1 では θ=0 で純上風、
// |M|<1 では Ma⁺+Ma⁻ = M（同一入力では ⅛ 補正項が打ち消し合う）。
// Ma⁻ は −Ma⁺(−M) で定義し、逆対称性を構成で保証する。
inline double ma_plus(double M) {
  const double absM = std::fabs(M);
  const double th = std::max(0.0, 1.0 - std::floor(absM));
  const double th_out = 1.0 - th;
  const double sgn = (M >= 0.0) ? 1.0 : -1.0;
  const double m2m1 = (M * M - 1.0);
  const double up = 0.25 * (1.0 + M) * (1.0 + M);
  return 0.5 * (1.0 + sgn) * th_out * M +
         th * (up + 0.125 * m2m1 * m2m1);
}

inline double p_plus(double M, double alpha_c) {
  const double absM = std::fabs(M);
  const double th = std::max(0.0, 1.0 - std::floor(absM));
  const double th_out = 1.0 - th;
  const double sgn = (M >= 0.0) ? 1.0 : -1.0;
  const double m2m1 = (M * M - 1.0);
  const double up = 0.25 * (1.0 + M) * (1.0 + M) * (2.0 - M);
  return 0.5 * (1.0 + sgn) * th_out +
         th * (up + alpha_c * m2m1 * m2m1 * M);
}

inline Flux5 ausm_up_kernel(const IdealGas& gas, const Conservative& qL,
                            const Conservative& qR, const Primitive& wL,
                            const Primitive& wR, const double normal[3],
                            double area, const AusmParams& params,
                            double* spec_rad_out) {
  validate_primitive(wL);
  validate_primitive(wR);  // rho>0, p>0 を保証（NonPositiveState）
  (void)qL;
  (void)qR;  // 連成項は wL/wR の圧力から計算するため q 側は検証のみ（roe_kernel と同 signature）

  const double gamma = gas.gamma();
  const double vnL = wL.u * normal[0] + wL.v * normal[1] + wL.w * normal[2];
  const double vnR = wR.u * normal[0] + wR.v * normal[1] + wR.w * normal[2];
  const double v2L = wL.u * wL.u + wL.v * wL.v + wL.w * wL.w;
  const double v2R = wR.u * wR.u + wR.v * wR.v + wR.w * wR.w;
  const double HL = 0.5 * v2L + gamma / ((gamma - 1.0) * wL.rho) * wL.p;
  const double HR = 0.5 * v2R + gamma / ((gamma - 1.0) * wR.rho) * wR.p;

  // 音速トランケーション（Liou 1996 AUSM+ §4・FEST-3D と同一形）。
  const double cs = std::sqrt((gamma - 1.0) / (gamma + 1.0) * (HL + HR));
  if (!(cs > 0.0) || !std::isfinite(cs)) {
    throw SolverError(ErrCode::NonPositiveState, "AUSM: non-positive mean sound speed");
  }
  const double cL = cs * cs / std::fmax(cs, vnL);
  const double cR = cs * cs / std::fmax(cs, -vnR);
  const double C = std::fmin(cL, cR);

  const double ML = vnL / C;
  const double MR = vnR / C;
  const double v_rms = std::sqrt(0.5 * (v2L + v2R)) / C;  // Liou 2006: 全速度 rms
  const double Mo = std::sqrt(std::fmin(1.0, std::fmax(v_rms * v_rms,
                                                       params.M_coaf * params.M_coaf)));
  const double fa = Mo * (2.0 - Mo);  // M_coaf>0 により fa ∈ (0,1]（除算ガード）
  const double alpha_c = 3.0 * (-4.0 + 5.0 * fa * fa) / 16.0;

  const double maL = ma_plus(ML);
  const double betL = p_plus(ML, alpha_c);
  const double maR = -ma_plus(-MR);  // = Ma⁻(M_R)
  const double betR = p_plus(-MR, alpha_c);  // = P⁻(M_R)

  // 圧力-速度連成（up）。max(1−σM̄²,0)=0 で超音速では厳密オフ（AUSM+ 極限）。
  const double mp_term = -2.0 * params.Kp *
                         std::fmax(1.0 - params.sigma * v_rms * v_rms, 0.0) *
                         (wR.p - wL.p) / (fa * (wL.rho + wR.rho) * C * C);
  const double m_dot_coeff = maL + maR + mp_term;
  const double rho_up = (m_dot_coeff > 0.0) ? wL.rho : wR.rho;
  const double m_dot = C * rho_up * m_dot_coeff * area;

  const double pu = -params.Ku * betL * betR * (wL.rho + wR.rho) * fa * C * (vnR - vnL);
  const double p_face = betL * wL.p + betR * wR.p + pu;

  const double H_up = (m_dot_coeff > 0.0) ? HL : HR;
  const double ax = normal[0] * area, ay = normal[1] * area, az = normal[2] * area;
  const double u_up = (m_dot_coeff > 0.0) ? wL.u : wR.u;
  const double v_up = (m_dot_coeff > 0.0) ? wL.v : wR.v;
  const double w_up = (m_dot_coeff > 0.0) ? wL.w : wR.w;

  Flux5 f{
      m_dot,
      m_dot * u_up + p_face * ax,
      m_dot * v_up + p_face * ay,
      m_dot * w_up + p_face * az,
      m_dot * H_up,
  };
  if (spec_rad_out) *spec_rad_out = face_convective_spec_rad(wL, wR, normal, area);
  check_finite_flux(f);
  return f;
}

}  // namespace

AusmFlux::AusmFlux(AusmParams params) : params_(params) { validate_ausm_params(params_); }

void AusmFlux::compute_faces(const Mesh& mesh, const IdealGas& gas,
                             std::span<const Conservative> qL,
                             std::span<const Conservative> qR,
                             std::span<const Primitive> wL,
                             std::span<const Primitive> wR,
                             ResidualWorkspace& ws) const {
  if (qL.size() != mesh.faces.size() || qR.size() != mesh.faces.size() ||
      wL.size() != mesh.faces.size() || wR.size() != mesh.faces.size() ||
      ws.face_flux.size() != mesh.faces.size() ||
      static_cast<long long>(ws.residual.size()) != mesh.n_cells ||
      ws.face_spec_rad.size() != mesh.faces.size()) {
    throw SolverError(ErrCode::CountMismatch,
                      "AusmFlux workspace/state span size mismatch");
  }

  // pass 1: 内面。face_flux/face_spec_rad にのみ書き、セル残差には触らない
  // （roe_flux と同一の 2-pass・例外退避パターン。ループ内分岐ゼロ）。
  std::atomic_flag failed = ATOMIC_FLAG_INIT;
  std::exception_ptr eptr;
  parallel_for(0, mesh.n_interior_faces, [&](long long fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& face = mesh.faces[idx];
    double spec = 0.0;
    try {
      const Flux5 f = ausm_up_kernel(gas, qL[idx], qR[idx], wL[idx], wR[idx],
                                     face.normal, face.area, params_, &spec);
      ws.face_flux[idx] = f;
      ws.face_spec_rad[idx] = spec;
    } catch (...) {
      if (!failed.test_and_set()) eptr = std::current_exception();
    }
  });
  if (eptr) std::rethrow_exception(eptr);

  // 周期ペアは face_a 側のみ保存（ペア固有インデックスのみへ書くので並列可・値同一）。
  {
    std::atomic_flag failed_p = ATOMIC_FLAG_INIT;
    std::exception_ptr eptr_p;
    parallel_for(0, static_cast<long long>(mesh.periodic_pairs.size()), [&](long long pi) {
      const PeriodicPair& pp = mesh.periodic_pairs[static_cast<std::size_t>(pi)];
      const std::size_t ia = static_cast<std::size_t>(pp.face_a);
      const std::size_t ib = static_cast<std::size_t>(pp.face_b);
      const FaceGeom& fa_face = mesh.faces[ia];
      double spec = 0.0;
      try {
        const Flux5 f = ausm_up_kernel(gas, qL[ia], qR[ia], wL[ia], wR[ia],
                                       fa_face.normal, fa_face.area, params_, &spec);
        ws.face_flux[ia] = f;
      } catch (...) {
        if (!failed_p.test_and_set()) eptr_p = std::current_exception();
      }
      ws.face_spec_rad[ia] = spec;
      ws.face_spec_rad[ib] = spec;
    });
    if (eptr_p) std::rethrow_exception(eptr_p);
  }

  // pass 2: セル集約（加算順は Roe 系統と同一の集約ヘルパ）。
  ws.accumulate_interior_to_cells(mesh);
}

Flux5 AusmFlux::evaluate_single(const IdealGas& gas, const Conservative& qL,
                                const Conservative& qR, const double n[3],
                                double area, double* spec_rad_out) const {
  const Primitive wL = gas.to_primitive(qL);
  const Primitive wR = gas.to_primitive(qR);
  return ausm_up_kernel(gas, qL, qR, wL, wR, n, area, params_, spec_rad_out);
}

}  // namespace rans
