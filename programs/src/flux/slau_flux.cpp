// ============================================================================
// ① 役割 (Role):
//    SlauFlux（Shima & Kitamura 2009・SLAU 本体）の面一括評価・単面評価の実装。
//    骨格は shus_flux.cpp / ausm_flux.cpp と同一（無名名前空間 kernel +
//    2-pass 並列 compute_faces + exception_ptr 退避）。kernel の式のみ SLAU へ差替。
//    権威式は SU2 ausm_slau kernel（/tmp/opencode/ausmref/su2_ausm.cpp L742-782・
//    2026-11-21 に SU2 v8.6.0 ausm_slau.cpp として再取得・来歴は同ディレクトリ README）。
//    式は逐語で写すが、算術順序（音速の γp/ρ 直接計算、(1/aF)*sqrt↔sqrt/aF、二乗の
//    書き方）は当リポジトリ流儀へ正規化しており差は ≤1 ulp。各行に SU2 行番号の
//    対応注記を付ける。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - slau_kernel(): aF=½(c_L+c_R)（SHUS の c̄ とは別定義）、M̄o 全速度 rms、χ=(1−M̄o)²、
//      f_rho 付き密度重み |Vn| 分割 V̂_L/V̂_R、ṁ（SU2 L760）、
//      p_face = ½(p_L+p_R) + ½(β⁺−β⁻)(p_L−p_R) + (1−χ)(β⁺+β⁻−1)·½(p_L+p_R)（SU2 L779-781）
//    - beta_plus/beta_minus: SU2 L766-772 の形（|m|<1 多項式 / 超音速 1,0・0,1 分岐）。
//      shus_flux.cpp の同型関数と式一致させること（意図的複製・変更時は両ファイルを確認。
//      式一致は Gate の面圧閉形式検査で間接確認する）
//    - 質量流束・圧力流束は ShusFlux と**共有しない**（設計方針 A案・spec 反目標）
//    - SlauFlux::compute_faces()（2-pass 並列・shus/ausm と同型）, SlauFlux::evaluate_single()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/specs/2026-11-20-shus-slau-flux-design.md（式・決め打ちの正本）
//    - SU2 CUpwSLAU_Flow::ComputeMassAndPressureFluxes（ローカルコピー L720-784）
//    - Shima & Kitamura, AIAA J. 47(2), 2009（原文未取得時は SU2 コピー準拠・spec リスク項）
//    - 2026-11-20 突合確認・2026-11-21 B案（人間承認）で実装切替: SLAU 質量流束の Δp 散逸項は
//      開発者自身の公開文献すべて（Kitamura & Shima, "Towards shock-stable and accurate
//      hypersonic heating computations: A new pressure flux for AUSM-family schemes",
//      J. Comput. Phys. 245, 62-83, 2013 — SLAU 質量流束の再掲は Eq.(2.3i)・
//      Kitamura et al., ECCOMAS CFD 2010 Eq.(4c)・Commun. Comput. Phys. 10(1), 2011
//      Eq.(2.9c)）および SU2 L760 と一致する ½ 内側（実効 χ/2aF）。本実装もこの開発者系
//      係数へ切替済み。旧採用の ½ 外側 χ/aF は散逸係数 2 倍の既知変種で、arXiv:2502.02570
//      Eq.(3.4)（第 3 者）とのみ一致。Shima-Kitamura 原文 PDF（AIAA J 49(8), 2011・
//      doi:10.2514/1.J050905）は有料で未取得のまま（突合詳細は docs/s5_implementation.md）
// ============================================================================
#include "rans/flux/slau_flux.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <exception>
#include <span>

#include "rans/core/parallel_for.hpp"
#include "rans/core/state.hpp"

namespace rans {
namespace {

// FVS 圧力分割 β±（SU2 L766-772 の形）。|m|<1 は ¼(2∓m)(m±1)²、
// 超音速では (β⁺,β⁻)=(1,0)/(0,1) の厳密値。m=±1 では両分岐が同じ 0/1 を返し連続。
// shus_flux.cpp の同型関数（M>1.0 / M<-1.0 分岐・境界で多項式値 0/1）と
// 全実数で同一値: m=1 で ¼·1·4=1、m=−1 で 0 を多項式側が厳密返すため分岐順序差は出ない。
// 意図的複製・変更時は shus_flux.cpp 側も併せて確認すること（式一致は Gate 検査対象）。
inline double beta_plus(double m) {
  if (m >= 1.0) return 1.0;
  if (m <= -1.0) return 0.0;
  return 0.25 * (2.0 - m) * (m + 1.0) * (m + 1.0);
}

inline double beta_minus(double m) {
  if (m >= 1.0) return 0.0;
  if (m <= -1.0) return 1.0;
  return 0.25 * (2.0 + m) * (m - 1.0) * (m - 1.0);
}

inline Flux5 slau_kernel(const IdealGas& gas, const Primitive& wL,
                         const Primitive& wR, const double normal[3],
                         double area, const double vg[3], double* spec_rad_out) {
  validate_primitive(wL);
  validate_primitive(wR);  // rho>0, p>0 を保証（NonPositiveState）

  const double gamma = gas.gamma();
  const double vgn = vg[0] * normal[0] + vg[1] * normal[1] + vg[2] * normal[2];
  const double vnL = (wL.u * normal[0] + wL.v * normal[1] + wL.w * normal[2]) - vgn;
  const double vnR = (wR.u * normal[0] + wR.v * normal[1] + wR.w * normal[2]) - vgn;
  const double v2L = wL.u * wL.u + wL.v * wL.v + wL.w * wL.w;
  const double v2R = wR.u * wR.u + wR.v * wR.v + wR.w * wR.w;
  const double wLx = wL.u - vg[0], wLy = wL.v - vg[1], wLz = wL.w - vg[2];
  const double wRx = wR.u - vg[0], wRy = wR.v - vg[1], wRz = wR.w - vg[2];
  const double wr2L = wLx * wLx + wLy * wLy + wLz * wLz;
  const double wr2R = wRx * wRx + wRy * wRy + wRz * wRz;
  const double HL = 0.5 * v2L + gamma / ((gamma - 1.0) * wL.rho) * wL.p;
  const double HR = 0.5 * v2R + gamma / ((gamma - 1.0) * wR.rho) * wR.p;

  // 各状態の音速と界面算術平均 aF（SU2 L742・SoundSpeed_i/j → aF。
  // SHUS の c̄=√(γ(pL+pR)/(ρL+ρR)) とは別定義 — ここが両流束の数値差になる）。
  const double cL = std::sqrt(gamma * wL.p / wL.rho);
  const double cR = std::sqrt(gamma * wR.p / wR.rho);
  const double aF = 0.5 * (cL + cR);
  if (!(aF > 0.0) || !std::isfinite(aF)) {
    throw SolverError(ErrCode::NonPositiveState, "SLAU: non-positive interface sound speed");
  }
  // 左右マッハ数（SU2 L743-744）。
  const double mL = vnL / aF;
  const double mR = vnR / aF;

  // 局所マッハ数の滑関数（SU2 L748-749）。M̄o は相対全速度の rms/aF。
  const double Mo = std::min(1.0, std::sqrt(0.5 * (wr2L + wr2R)) / aF);
  const double chi = (1.0 - Mo) * (1.0 - Mo);

  // 密度重み付き法線速度絶対値の分割（SU2 L750-756）。
  const double f_rho =
      -std::max(std::min(mL, 0.0), -1.0) * std::min(std::max(mR, 0.0), 1.0);
  const double VnMag =
      (wL.rho * std::fabs(vnL) + wR.rho * std::fabs(vnR)) / (wL.rho + wR.rho);
  const double VnL_h = (1.0 - f_rho) * VnMag + f_rho * std::fabs(vnL);
  const double VnR_h = (1.0 - f_rho) * VnMag + f_rho * std::fabs(vnR);

  const double mdot = 0.5 * (wL.rho * (vnL + VnL_h) + wR.rho * (vnR - VnR_h)) -
                      0.5 * (chi / aF) * (wR.p - wL.p);

  const double betaL = beta_plus(mL);
  const double betaR = beta_minus(mR);
  const double p_face = 0.5 * (wL.p + wR.p) + 0.5 * (betaL - betaR) * (wL.p - wR.p) +
                        (1.0 - chi) * (betaL + betaR - 1.0) * 0.5 * (wL.p + wR.p);

  const double mass = mdot * area;
  const double ax = normal[0] * area, ay = normal[1] * area, az = normal[2] * area;
  const double u_up = (mdot > 0.0) ? wL.u : wR.u;
  const double v_up = (mdot > 0.0) ? wL.v : wR.v;
  const double w_up = (mdot > 0.0) ? wL.w : wR.w;
  const double H_up = (mdot > 0.0) ? HL : HR;

  Flux5 f{
      mass,
      mass * u_up + p_face * ax,
      mass * v_up + p_face * ay,
      mass * w_up + p_face * az,
      mass * H_up + p_face * vgn * area,
  };
  if (spec_rad_out) *spec_rad_out = face_convective_spec_rad_mrf(wL, wR, normal, area, vg);
  check_finite_flux(f);
  return f;
}

}  // namespace

void SlauFlux::compute_faces(const Mesh& mesh, const IdealGas& gas,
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
                      "SlauFlux workspace/state span size mismatch");
  }
  (void)qL;
  (void)qR;

  const bool use_mrf = frame_.enabled();
  std::atomic_flag failed = ATOMIC_FLAG_INIT;
  std::exception_ptr eptr;
  parallel_for(0, mesh.n_interior_faces, [&](long long fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& face = mesh.faces[idx];
    double spec = 0.0;
    try {
      double vg[3] = {0.0, 0.0, 0.0};
      if (use_mrf) frame_.frame_velocity(face.centroid, vg);
      const Flux5 f = slau_kernel(gas, wL[idx], wR[idx], face.normal,
                                  face.area, vg, &spec);
      ws.face_flux[idx] = f;
      ws.face_spec_rad[idx] = spec;
    } catch (...) {
      if (!failed.test_and_set()) eptr = std::current_exception();
    }
  });
  if (eptr) std::rethrow_exception(eptr);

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
        double vg[3] = {0.0, 0.0, 0.0};
        if (use_mrf) frame_.frame_velocity(fa_face.centroid, vg);
        const Flux5 f = slau_kernel(gas, wL[ia], wR[ia], fa_face.normal,
                                    fa_face.area, vg, &spec);
        ws.face_flux[ia] = f;
      } catch (...) {
        if (!failed_p.test_and_set()) eptr_p = std::current_exception();
      }
      ws.face_spec_rad[ia] = spec;
      ws.face_spec_rad[ib] = spec;
    });
    if (eptr_p) std::rethrow_exception(eptr_p);
  }

  ws.accumulate_interior_to_cells(mesh);
}

Flux5 SlauFlux::evaluate_single(const IdealGas& gas, const Conservative& qL,
                                const Conservative& qR, const double n[3],
                                double area, double* spec_rad_out) const {
  const Primitive wL = gas.to_primitive(qL);
  const Primitive wR = gas.to_primitive(qR);
  const double zero_vg[3] = {0.0, 0.0, 0.0};
  return slau_kernel(gas, wL, wR, n, area, zero_vg, spec_rad_out);
}

Flux5 SlauFlux::evaluate_single_mrf(const IdealGas& gas, const Conservative& qL,
                                    const Conservative& qR, const double n[3],
                                    double area, const double vg[3],
                                    double* spec_rad_out) const {
  const Primitive wL = gas.to_primitive(qL);
  const Primitive wR = gas.to_primitive(qR);
  return slau_kernel(gas, wL, wR, n, area, vg, spec_rad_out);
}

void SlauFlux::compute_slip_patch(const Mesh& mesh, const BoundaryPatch& patch,
                                  const IdealGas& gas,
                                  std::span<const Primitive> prim,
                                  const StateField& states,
                                  ResidualWorkspace& ws) const {
  (void)gas;
  (void)states;
  const long long nf = static_cast<long long>(patch.face_ids.size());
  const bool use_mrf = frame_.enabled();
  std::atomic_flag failed = ATOMIC_FLAG_INIT;
  std::exception_ptr eptr;
  parallel_for(0, nf, [&](long long k) {
    const std::size_t idx =
        static_cast<std::size_t>(patch.face_ids[static_cast<std::size_t>(k)]);
    const FaceGeom& f = mesh.faces[idx];
    const std::size_t own = static_cast<std::size_t>(f.owner);
    const Primitive& w = prim[own];
    double vg[3] = {0.0, 0.0, 0.0};
    double vgn = 0.0;
    if (use_mrf) {
      frame_.frame_velocity(f.centroid, vg);
      vgn = vg[0] * f.normal[0] + vg[1] * f.normal[1] + vg[2] * f.normal[2];
    }
    const double wn = (w.u * f.normal[0] + w.v * f.normal[1] + w.w * f.normal[2]) - vgn;
    if (wn == 0.0) {
      const double pA = w.p * f.area;
      ws.face_flux[idx] =
          Flux5{0.0, pA * f.normal[0], pA * f.normal[1], pA * f.normal[2], pA * vgn};
      ws.face_spec_rad[idx] = w.a * f.area;
      return;
    }
    try {
      validate_primitive(w);
      const double aF = w.a;
      const double rx = w.u - vg[0], ry = w.v - vg[1], rz = w.w - vg[2];
      const double w2 = rx * rx + ry * ry + rz * rz;
      const double Mo = std::min(1.0, std::sqrt(w2) / aF);
      const double chi = (1.0 - Mo) * (1.0 - Mo);
      const double beta = beta_plus(wn / aF);
      const double p_face = w.p * (1.0 + (1.0 - chi) * (2.0 * beta - 1.0));
      const double pA = p_face * f.area;
      ws.face_flux[idx] =
          Flux5{0.0, pA * f.normal[0], pA * f.normal[1], pA * f.normal[2], pA * vgn};
      ws.face_spec_rad[idx] = (std::fabs(wn) + aF) * f.area;
    } catch (...) {
      if (!failed.test_and_set()) eptr = std::current_exception();
    }
  });
  if (eptr) std::rethrow_exception(eptr);
}

}  // namespace rans
