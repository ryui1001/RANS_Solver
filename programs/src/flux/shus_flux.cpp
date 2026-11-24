// ============================================================================
// ① 役割 (Role):
//    ShusFlux（立石 2015 博士論文 Eq. 4.12〜4.19 の SHUS 本体）の面一括評価・
//    単面評価の実装。骨格は ausm_flux.cpp と同一（無名名前空間 kernel +
//    2-pass 並列 compute_faces + exception_ptr 退避）。kernel の式のみ SHUS へ差替。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - shus_kernel(): p^{1/2} = β⁺p⁺ + β⁻p⁻、m（Eq. 4.17・数値粘性係数 |M̄±1| 形）、
//      Ê = (m, m·u_up + p^{1/2}n_xS, ..., m·h_up)（φ は sign(m) 風上・spec 決め打ち）
//    - beta_plus/beta_minus: FVS 圧力分割（Eq. 4.14-4.16）。超音速で厳密 (1,0)/(0,1)、
//      M = ±1 で多項式値が 0/1 と連続（音速跨ぎの跳躍なし）
//    - ShusFlux::compute_faces()（2-pass 並列・roe/ausm と同型）, ShusFlux::evaluate_single()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/specs/2026-11-20-shus-slau-flux-design.md（式・決め打ちの正本）
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2 Eq. 4.12-4.19
//      （M± = Vn±/c̄ と φ=sign(m) 風上は本文に未定義のため spec の決め打ちに従う）
// ============================================================================
#include "rans/flux/shus_flux.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <exception>
#include <span>

#include "rans/core/parallel_for.hpp"
#include "rans/core/state.hpp"

namespace rans {
namespace {

// FVS 圧力分割 β±（論文 Eq. 4.14-4.16）。|M|<1 は ¼(2∓M)(M±1)²、
// 超音速では (β⁺,β⁻)=(1,0)/(0,1) の厳密値。M=±1 では多項式側が 0/1 を返し連続。
// slau_flux 側へ意図的に複製する小片段（式一致は検証対象・変更時は両方確認）。
inline double beta_plus(double M) {
  if (M > 1.0) return 1.0;
  if (M < -1.0) return 0.0;
  return 0.25 * (2.0 - M) * (M + 1.0) * (M + 1.0);
}

inline double beta_minus(double M) {
  if (M > 1.0) return 0.0;
  if (M < -1.0) return 1.0;
  return 0.25 * (2.0 + M) * (M - 1.0) * (M - 1.0);
}

inline Flux5 shus_kernel(const IdealGas& gas, const Primitive& wL,
                         const Primitive& wR, const double normal[3],
                         double area, double* spec_rad_out) {
  validate_primitive(wL);
  validate_primitive(wR);  // rho>0, p>0 を保証（NonPositiveState）

  const double gamma = gas.gamma();
  const double vnL = wL.u * normal[0] + wL.v * normal[1] + wL.w * normal[2];
  const double vnR = wR.u * normal[0] + wR.v * normal[1] + wR.w * normal[2];
  const double v2L = wL.u * wL.u + wL.v * wL.v + wL.w * wL.w;
  const double v2R = wR.u * wR.u + wR.v * wR.v + wR.w * wR.w;
  const double HL = 0.5 * v2L + gamma / ((gamma - 1.0) * wL.rho) * wL.p;
  const double HR = 0.5 * v2R + gamma / ((gamma - 1.0) * wR.rho) * wR.p;

  // 界面平均音速（Eq. 4.19・算術平均形。論文注記「音速平均の選択には鈍感」）。
  const double cbar = std::sqrt(gamma * (wL.p + wR.p) / (wL.rho + wR.rho));
  if (!(cbar > 0.0) || !std::isfinite(cbar)) {
    throw SolverError(ErrCode::NonPositiveState, "SHUS: non-positive mean sound speed");
  }
  // M± = Vn±/c̄（spec 決め打ち。SU2 SLAU の Vn/aF と同一規格化）。
  const double ML = vnL / cbar;
  const double MR = vnR / cbar;

  // 圧力の混合（Eq. 4.13-4.16）。
  const double p_half = beta_plus(ML) * wL.p + beta_minus(MR) * wR.p;

  // 質量流束（Eq. 4.17-4.18）。論文の差分 Δq = q⁺−q⁻ は本実装の (R−L) に対応。
  // 亜音速では ΔV・Δp の係数はそれぞれ M̄, 1−|M̄| に縮退し Roe FDS と同一構造。
  const double Vbar = 0.5 * (vnL + vnR);
  const double Mbar = Vbar / cbar;
  const double rhobar = 0.5 * (wL.rho + wR.rho);
  const double m = 0.5 * (wL.rho * vnL + wR.rho * vnR) -
                   std::fabs(Vbar) * (wR.rho - wL.rho) -
                   0.5 * (std::fabs(Mbar + 1.0) - std::fabs(Mbar - 1.0)) * rhobar * (vnR - vnL) -
                   0.5 * (std::fabs(Mbar + 1.0) + std::fabs(Mbar - 1.0) - 2.0 * std::fabs(Mbar)) *
                       (wR.p - wL.p) / cbar;

  // 移流項 φ は sign(m) 風上（spec 決め打ち・「質量流束によって運ばれる量」の解釈）。
  const double mass = m * area;
  const double ax = normal[0] * area, ay = normal[1] * area, az = normal[2] * area;
  const double u_up = (m > 0.0) ? wL.u : wR.u;
  const double v_up = (m > 0.0) ? wL.v : wR.v;
  const double w_up = (m > 0.0) ? wL.w : wR.w;
  const double H_up = (m > 0.0) ? HL : HR;

  Flux5 f{
      mass,
      mass * u_up + p_half * ax,
      mass * v_up + p_half * ay,
      mass * w_up + p_half * az,
      mass * H_up,
  };
  if (spec_rad_out) *spec_rad_out = face_convective_spec_rad(wL, wR, normal, area);
  check_finite_flux(f);
  return f;
}

}  // namespace

void ShusFlux::compute_faces(const Mesh& mesh, const IdealGas& gas,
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
                      "ShusFlux workspace/state span size mismatch");
  }
  (void)qL;
  (void)qR;  // SHUS kernel は面原始変数のみ使用（qL/qR はサイズ検証のみ・compute_faces は ausm と同一 signature）

  // pass 1: 内面。face_flux/face_spec_rad にのみ書き、セル残差には触らない
  // （roe/ausm と同一の 2-pass・例外退避パターン。ループ内分岐ゼロ）。
  std::atomic_flag failed = ATOMIC_FLAG_INIT;
  std::exception_ptr eptr;
  parallel_for(0, mesh.n_interior_faces, [&](long long fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& face = mesh.faces[idx];
    double spec = 0.0;
    try {
      const Flux5 f = shus_kernel(gas, wL[idx], wR[idx], face.normal,
                                  face.area, &spec);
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
        const Flux5 f = shus_kernel(gas, wL[ia], wR[ia], fa_face.normal,
                                    fa_face.area, &spec);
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

Flux5 ShusFlux::evaluate_single(const IdealGas& gas, const Conservative& qL,
                                const Conservative& qR, const double n[3],
                                double area, double* spec_rad_out) const {
  const Primitive wL = gas.to_primitive(qL);
  const Primitive wR = gas.to_primitive(qR);
  return shus_kernel(gas, wL, wR, n, area, spec_rad_out);
}

}  // namespace rans
