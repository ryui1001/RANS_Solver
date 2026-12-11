#pragma once
// ============================================================================
// ① 役割 (Role):
//    回転座標系（MRF: Multiple Reference Frame）の角速度ベクトル Ω・回転軸原点 r0・
//    フレーム速度 v_g = Ω × (r - r0)・運動量源項 -(Ω × ρu)・ロサルピー I を定義する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::RotatingFrame:
//      - enabled(): Ω ≠ 0 判定
//      - frame_velocity(r, vg): v_g(r) = Ω × (r - r0)
//      - frame_normal_velocity(r, n): v_gn = v_g(r) · n
//      - momentum_source(u): S_mom = -(Ω × (ρu))  [残差規約 R = ΣF - V*S → R += +V*(Ω × ρu)]
//      - rothalpy(gas, w, r): I = c_p T + ½|u|² - u·v_g
//      - centrifugal_coriolis_split(rho, u, r): 遠心・コリオリ分解（診断用）
// ③ 対応する設計書セクション (Design Reference):
//    - docs/roadmap.md Stage 8 (S8)
// ============================================================================
#include <array>
#include <cmath>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"

namespace rans {

struct RotatingFrame {
  std::array<double, 3> omega = {0.0, 0.0, 0.0};   // rad/s (right-hand rule)
  std::array<double, 3> origin = {0.0, 0.0, 0.0};  // m (point on rotation axis)

  bool enabled() const noexcept {
    return omega[0] != 0.0 || omega[1] != 0.0 || omega[2] != 0.0;
  }

  void validate() const {
    for (int d = 0; d < 3; ++d) {
      if (!std::isfinite(omega[static_cast<std::size_t>(d)]) ||
          !std::isfinite(origin[static_cast<std::size_t>(d)])) {
        throw SolverError(ErrCode::InvalidParameter,
                          "RotatingFrame omega and origin must be finite");
      }
    }
  }

  // v_g(r) = omega x (r - origin)
  void frame_velocity(const double r[3], double vg[3]) const noexcept {
    const double rx = r[0] - origin[0];
    const double ry = r[1] - origin[1];
    const double rz = r[2] - origin[2];
    vg[0] = omega[1] * rz - omega[2] * ry;
    vg[1] = omega[2] * rx - omega[0] * rz;
    vg[2] = omega[0] * ry - omega[1] * rx;
  }

  double frame_normal_velocity(const double r[3], const double n[3]) const noexcept {
    double vg[3];
    frame_velocity(r, vg);
    return vg[0] * n[0] + vg[1] * n[1] + vg[2] * n[2];
  }

  // PDE RHS source term S = [0, -(omega x m)_x, -(omega x m)_y, -(omega x m)_z, 0].
  // Because residual convention is R_c = sum_f F_f - V_c * S_c, subtracting V_c * S
  // adds +V_c * (omega x m) to the momentum residual.
  Flux5 momentum_source(const Conservative& u) const noexcept {
    const double cx = omega[1] * u.rho_w - omega[2] * u.rho_v;
    const double cy = omega[2] * u.rho_u - omega[0] * u.rho_w;
    const double cz = omega[0] * u.rho_v - omega[1] * u.rho_u;
    return Flux5{0.0, -cx, -cy, -cz, 0.0};
  }

  // Rothalpy I = H - u . v_g = c_p T + 0.5 |u|^2 - u . v_g
  double rothalpy(const IdealGas& gas, const Primitive& w, const double r[3]) const noexcept {
    double vg[3];
    frame_velocity(r, vg);
    const double v2 = w.u * w.u + w.v * w.v + w.w * w.w;
    const double u_dot_vg = w.u * vg[0] + w.v * vg[1] + w.w * vg[2];
    return gas.cp() * w.T + 0.5 * v2 - u_dot_vg;
  }

  // Diagnostic decomposition of S_mom = -rho*(omega x u) into
  // centrifugal (-rho*(omega x (omega x r))) and Coriolis (-2*rho*(omega x w)),
  // note: for relative-velocity momentum form S_rel = S_centrifugal + S_coriolis,
  // while in absolute-velocity form S_abs = -rho*(omega x u) = S_centrifugal + 0.5*S_coriolis.
  struct InertialForces {
    std::array<double, 3> centrifugal{};
    std::array<double, 3> coriolis{};
  };

  InertialForces centrifugal_coriolis_split(double rho, const double u[3],
                                            const double r[3]) const noexcept {
    double vg[3];
    frame_velocity(r, vg);
    const double wx = u[0] - vg[0];
    const double wy = u[1] - vg[1];
    const double wz = u[2] - vg[2];
    // -rho * (omega x vg) = centrifugal force density
    const double cfx = -rho * (omega[1] * vg[2] - omega[2] * vg[1]);
    const double cfy = -rho * (omega[2] * vg[0] - omega[0] * vg[2]);
    const double cfz = -rho * (omega[0] * vg[1] - omega[1] * vg[0]);
    // -2 * rho * (omega x w) = Coriolis force density
    const double crx = -2.0 * rho * (omega[1] * wz - omega[2] * wy);
    const double cry = -2.0 * rho * (omega[2] * wx - omega[0] * wz);
    const double crz = -2.0 * rho * (omega[0] * wy - omega[1] * wx);
    return InertialForces{{cfx, cfy, cfz}, {crx, cry, crz}};
  }
};

}  // namespace rans
