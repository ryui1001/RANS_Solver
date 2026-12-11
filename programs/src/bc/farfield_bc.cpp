// ============================================================================
// ① 役割 (Role):
//    特性境界状態構築（Blazek §8.2 リーマン不変量・全圧全温・速度温度固定・流出静圧固定）
//    および境界粘性・熱流束（Blazek §9.5）の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - SubsonicInflowBc (Riemann / TotalConditions / FixedVelocityTemp)
//    - SubsonicOutflowBc, FarfieldBc (Riemann / OutflowPressure)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §7.1
//    - Blazek (2015) §8.2, §9.5 / 立石 (2015) §4.1.7
// ============================================================================
#include "rans/bc/farfield_bc.hpp"

#include <cmath>

namespace rans {
namespace {

enum class CharKind {
  InflowRiemann,
  InflowTotal,
  InflowFixedVelTemp,
  Outflow,
  FarfieldRiemann,
  FarfieldOutflowPressure,
};

void validate_fs(const FreestreamState& fs) {
  if (!std::isfinite(fs.p) || !(fs.p > 0.0) || !std::isfinite(fs.T) || !(fs.T > 0.0) ||
      !std::isfinite(fs.u) || !std::isfinite(fs.v) || !std::isfinite(fs.w)) {
    throw SolverError(ErrCode::InvalidParameter, "invalid freestream/inflow state");
  }
}

Primitive inflow_riemann_face_state(const Primitive& w, const IdealGas& gas,
                                    const FreestreamState& fs, const double n[3]) {
  const double gm1 = gas.gamma() - 1.0;
  const double un = w.u * n[0] + w.v * n[1] + w.w * n[2];
  const double rho_in = fs.p / (gas.R() * fs.T);
  const double c_in = std::sqrt(gas.gamma() * fs.p / rho_in);
  const double un_in = fs.u * n[0] + fs.v * n[1] + fs.w * n[2];
  const double s_in = fs.p / std::pow(rho_in, gas.gamma());
  const double j_plus = un + 2.0 * w.a / gm1;
  const double j_minus = un_in - 2.0 * c_in / gm1;
  const double un_f = 0.5 * (j_plus + j_minus);
  const double c_f = 0.25 * gm1 * (j_plus - j_minus);
  if (!(c_f > 0.0) || !std::isfinite(c_f)) {
    throw SolverError(ErrCode::NonPositiveState, "non-positive characteristic speed at inflow");
  }
  const double rho = std::pow(c_f * c_f / (gas.gamma() * s_in), 1.0 / gm1);
  const double vt[3] = {fs.u - un_in * n[0], fs.v - un_in * n[1], fs.w - un_in * n[2]};
  Primitive f{};
  f.rho = rho;
  f.p = rho * c_f * c_f / gas.gamma();
  f.T = f.p / (rho * gas.R());
  f.a = c_f;
  f.u = un_f * n[0] + vt[0];
  f.v = un_f * n[1] + vt[1];
  f.w = un_f * n[2] + vt[2];
  return f;
}

Primitive outflow_pressure_face_state(const Primitive& w, const IdealGas& gas,
                                      double p_back, const double n[3]) {
  const double gm1 = gas.gamma() - 1.0;
  const double un = w.u * n[0] + w.v * n[1] + w.w * n[2];
  const double s_i = w.p / std::pow(w.rho, gas.gamma());
  const double rho_b = std::pow(p_back / s_i, 1.0 / gas.gamma());
  const double c_b = std::sqrt(gas.gamma() * p_back / rho_b);
  const double j_plus = un + 2.0 * w.a / gm1;
  const double un_f = j_plus - 2.0 * c_b / gm1;
  const double vt[3] = {w.u - un * n[0], w.v - un * n[1], w.w - un * n[2]};
  Primitive f{};
  f.rho = rho_b;
  f.p = p_back;
  f.T = p_back / (rho_b * gas.R());
  f.a = c_b;
  f.u = un_f * n[0] + vt[0];
  f.v = un_f * n[1] + vt[1];
  f.w = un_f * n[2] + vt[2];
  return f;
}

Primitive farfield_riemann_outflow_face_state(const Primitive& w, const IdealGas& gas,
                                              const FreestreamState& fs, const double n[3]) {
  const double gm1 = gas.gamma() - 1.0;
  const double un = w.u * n[0] + w.v * n[1] + w.w * n[2];
  const double rho_in = fs.p / (gas.R() * fs.T);
  const double c_in = std::sqrt(gas.gamma() * fs.p / rho_in);
  const double un_in = fs.u * n[0] + fs.v * n[1] + fs.w * n[2];
  const double s_i = w.p / std::pow(w.rho, gas.gamma());
  const double j_plus = un + 2.0 * w.a / gm1;
  const double j_minus = un_in - 2.0 * c_in / gm1;
  const double un_f = 0.5 * (j_plus + j_minus);
  const double c_f = 0.25 * gm1 * (j_plus - j_minus);
  if (!(c_f > 0.0) || !std::isfinite(c_f)) {
    throw SolverError(ErrCode::NonPositiveState, "non-positive characteristic speed at farfield");
  }
  const double rho = std::pow(c_f * c_f / (gas.gamma() * s_i), 1.0 / gm1);
  const double vt[3] = {w.u - un * n[0], w.v - un * n[1], w.w - un * n[2]};
  Primitive f{};
  f.rho = rho;
  f.p = rho * c_f * c_f / gas.gamma();
  f.T = f.p / (rho * gas.R());
  f.a = c_f;
  f.u = un_f * n[0] + vt[0];
  f.v = un_f * n[1] + vt[1];
  f.w = un_f * n[2] + vt[2];
  return f;
}

Primitive inflow_total_face_state(const Primitive& w, const IdealGas& gas,
                                  const FreestreamState& fs, const double n[3]) {
  const double gm1 = gas.gamma() - 1.0;
  const double q_inf = std::sqrt(fs.u * fs.u + fs.v * fs.v + fs.w * fs.w);
  const double d[3] = {fs.u / q_inf, fs.v / q_inf, fs.w / q_inf};
  const double cos_theta = -(d[0] * n[0] + d[1] * n[1] + d[2] * n[2]);
  if (!(cos_theta > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter, "TotalConditions inflow angle is not into domain");
  }
  const double c_inf2 = gas.gamma() * gas.R() * fs.T;
  const double fac = 1.0 + 0.5 * gm1 * (q_inf * q_inf / c_inf2);
  const double T0 = fs.T * fac;
  const double p0 = fs.p * std::pow(fac, gas.gamma() / gm1);
  const double c02 = gas.gamma() * gas.R() * T0;

  const double un = w.u * n[0] + w.v * n[1] + w.w * n[2];
  const double j_plus = un + 2.0 * w.a / gm1;
  const double cos2 = cos_theta * cos_theta;
  const double A = cos2 + 2.0 / gm1;
  const double C = 0.5 * gm1 * j_plus * j_plus - cos2 * c02;
  const double disc = j_plus * j_plus - A * C;
  if (!(disc >= 0.0) || !std::isfinite(disc)) {
    throw SolverError(ErrCode::NonPositiveState, "invalid total inflow discriminant");
  }
  const double c_f = (j_plus + std::sqrt(disc)) / A;
  const double q_f = (2.0 * c_f / gm1 - j_plus) / cos_theta;
  const double T_f = c_f * c_f / (gas.gamma() * gas.R());
  if (!(T_f > 0.0) || !(q_f >= 0.0)) {
    throw SolverError(ErrCode::NonPositiveState, "non-positive total inflow state");
  }
  const double p_f = p0 * std::pow(T_f / T0, gas.gamma() / gm1);
  const double rho_f = p_f / (gas.R() * T_f);
  Primitive f{};
  f.rho = rho_f;
  f.p = p_f;
  f.T = T_f;
  f.a = c_f;
  f.u = q_f * d[0];
  f.v = q_f * d[1];
  f.w = q_f * d[2];
  return f;
}

Primitive inflow_fixed_vel_temp_face_state(const Primitive& w, const IdealGas& gas,
                                           const FreestreamState& fs) {
  Primitive f{};
  f.p = w.p;
  f.T = fs.T;
  f.rho = f.p / (gas.R() * f.T);
  f.a = std::sqrt(gas.gamma() * gas.R() * f.T);
  f.u = fs.u;
  f.v = fs.v;
  f.w = fs.w;
  return f;
}

template <CharKind Kind>
Primitive char_face_state(const Primitive& w, const IdealGas& gas,
                          const FreestreamState& fs, double p_back,
                          const double n[3]) {
  Primitive f{};
  if constexpr (Kind == CharKind::InflowRiemann) {
    f = inflow_riemann_face_state(w, gas, fs, n);
  } else if constexpr (Kind == CharKind::InflowTotal) {
    f = inflow_total_face_state(w, gas, fs, n);
  } else if constexpr (Kind == CharKind::InflowFixedVelTemp) {
    f = inflow_fixed_vel_temp_face_state(w, gas, fs);
  } else if constexpr (Kind == CharKind::Outflow) {
    f = outflow_pressure_face_state(w, gas, p_back, n);
  } else if constexpr (Kind == CharKind::FarfieldRiemann) {
    const double un_in = fs.u * n[0] + fs.v * n[1] + fs.w * n[2];
    f = (un_in < 0.0) ? inflow_riemann_face_state(w, gas, fs, n)
                      : farfield_riemann_outflow_face_state(w, gas, fs, n);
  } else {
    const double un = w.u * n[0] + w.v * n[1] + w.w * n[2];
    f = (un < 0.0) ? inflow_riemann_face_state(w, gas, fs, n)
                   : outflow_pressure_face_state(w, gas, fs.p, n);
  }
  validate_primitive(f);
  return f;
}

template <CharKind Kind>
void apply_char_inviscid(const Mesh& mesh, const BoundaryPatch& patch,
                         const IdealGas& gas, const InviscidFlux& flux,
                         std::span<const Primitive> prim, const StateField& states,
                         const FreestreamState& fs, double p_back,
                         ResidualWorkspace& ws) {
  const RotatingFrame& rf = flux.rotating_frame();
  const bool use_mrf = rf.enabled();
  for (long long fi : patch.face_ids) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    const std::size_t own = static_cast<std::size_t>(f.owner);
    const Primitive face_w = char_face_state<Kind>(prim[own], gas, fs, p_back, f.normal);
    const Conservative face_u = gas.to_conservative(face_w);
    double spec = 0.0;
    Flux5 fl{};
    if (use_mrf) {
      double vg[3];
      rf.frame_velocity(f.centroid, vg);
      fl = flux.evaluate_single_mrf(gas, states[own], face_u, f.normal, f.area, vg, &spec);
    } else {
      fl = flux.evaluate_single(gas, states[own], face_u, f.normal, f.area, &spec);
    }
    ws.face_spec_rad[idx] = spec;
    ws.residual[own] += fl;
    ws.boundary_flux += fl;
  }
}

template <CharKind Kind>
void apply_char_viscous(const Mesh& mesh, const BoundaryPatch& patch,
                        const IdealGas& gas, std::span<const Primitive> prim,
                        std::span<const double> grad_u, std::span<const double> grad_v,
                        std::span<const double> grad_w, std::span<const double> grad_T,
                        std::span<const double> mu_eff, std::span<const double> kappa_eff,
                        const FreestreamState& fs, double p_back,
                        ResidualWorkspace& ws) {
  for (long long fi : patch.face_ids) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    const std::size_t own = static_cast<std::size_t>(f.owner);
    const Primitive& w = prim[own];
    const Primitive face_w = char_face_state<Kind>(w, gas, fs, p_back, f.normal);
    const double* n = f.normal;

    double G[4][3];
    for (int k = 0; k < 3; ++k) {
      G[0][k] = grad_u[3 * own + static_cast<std::size_t>(k)];
      G[1][k] = grad_v[3 * own + static_cast<std::size_t>(k)];
      G[2][k] = grad_w[3 * own + static_cast<std::size_t>(k)];
      G[3][k] = grad_T[3 * own + static_cast<std::size_t>(k)];
    }
    const double d1 = f.d_owner;
    if (d1 > 0.0) {
      const double phi_o[4] = {w.u, w.v, w.w, w.T};
      const double phi_f[4] = {face_w.u, face_w.v, face_w.w, face_w.T};
      for (int i = 0; i < 4; ++i) {
        const double gn = G[i][0] * n[0] + G[i][1] * n[1] + G[i][2] * n[2];
        const double corr = (phi_f[i] - phi_o[i]) / d1 - gn;
        for (int k = 0; k < 3; ++k) G[i][k] += corr * n[k];
      }
    }

    const double div = G[0][0] + G[1][1] + G[2][2];
    const double mu = mu_eff[own];
    double m[3]{};
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        const double tau_ij = mu * (G[i][j] + G[j][i] - (i == j ? (2.0 / 3.0) * div : 0.0));
        m[i] += tau_ij * n[j];
      }
    }
    const double work = w.u * m[0] + w.v * m[1] + w.w * m[2];
    const double qn = -kappa_eff[own] * (G[3][0] * n[0] + G[3][1] * n[1] + G[3][2] * n[2]);
    const Flux5 fv{0.0, -m[0] * f.area, -m[1] * f.area, -m[2] * f.area, -(work - qn) * f.area};
    ws.residual[own] += fv;
    ws.boundary_flux += fv;
  }
}

}  // namespace

SubsonicInflowBc::SubsonicInflowBc(FreestreamState inflow, InflowMode mode)
    : inflow_(inflow), mode_(mode) {
  validate_fs(inflow_);
  if (mode_ == InflowMode::TotalConditions) {
    const double q2 = inflow_.u * inflow_.u + inflow_.v * inflow_.v + inflow_.w * inflow_.w;
    if (!(q2 > 0.0)) {
      throw SolverError(ErrCode::InvalidParameter,
                        "SubsonicInflowBc TotalConditions requires non-zero velocity");
    }
  }
}

void SubsonicInflowBc::apply_inviscid(const Mesh& mesh, const BoundaryPatch& patch,
                                      const IdealGas& gas, const InviscidFlux& flux,
                                      std::span<const Primitive> prim,
                                      const StateField& states, ResidualWorkspace& ws) const {
  switch (mode_) {
    case InflowMode::Riemann:
      apply_char_inviscid<CharKind::InflowRiemann>(mesh, patch, gas, flux, prim, states, inflow_, 0.0, ws);
      break;
    case InflowMode::TotalConditions:
      apply_char_inviscid<CharKind::InflowTotal>(mesh, patch, gas, flux, prim, states, inflow_, 0.0, ws);
      break;
    case InflowMode::FixedVelocityTemp:
      apply_char_inviscid<CharKind::InflowFixedVelTemp>(mesh, patch, gas, flux, prim, states, inflow_, 0.0, ws);
      break;
  }
}

void SubsonicInflowBc::apply_viscous(const Mesh& mesh, const BoundaryPatch& patch,
                                     const IdealGas& gas, std::span<const Primitive> prim,
                                     std::span<const double> grad_u, std::span<const double> grad_v,
                                     std::span<const double> grad_w, std::span<const double> grad_T,
                                     std::span<const double> mu_eff, std::span<const double> kappa_eff,
                                     ResidualWorkspace& ws, std::vector<WallMeasure>*) const {
  switch (mode_) {
    case InflowMode::Riemann:
      apply_char_viscous<CharKind::InflowRiemann>(mesh, patch, gas, prim, grad_u, grad_v, grad_w, grad_T,
                                                  mu_eff, kappa_eff, inflow_, 0.0, ws);
      break;
    case InflowMode::TotalConditions:
      apply_char_viscous<CharKind::InflowTotal>(mesh, patch, gas, prim, grad_u, grad_v, grad_w, grad_T,
                                                mu_eff, kappa_eff, inflow_, 0.0, ws);
      break;
    case InflowMode::FixedVelocityTemp:
      apply_char_viscous<CharKind::InflowFixedVelTemp>(mesh, patch, gas, prim, grad_u, grad_v, grad_w, grad_T,
                                                       mu_eff, kappa_eff, inflow_, 0.0, ws);
      break;
  }
}

SubsonicOutflowBc::SubsonicOutflowBc(double p_back) : p_back_(p_back) {
  if (!std::isfinite(p_back_) || !(p_back_ > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter, "SubsonicOutflowBc p_back must be positive");
  }
}

void SubsonicOutflowBc::apply_inviscid(const Mesh& mesh, const BoundaryPatch& patch,
                                       const IdealGas& gas, const InviscidFlux& flux,
                                       std::span<const Primitive> prim,
                                       const StateField& states, ResidualWorkspace& ws) const {
  const FreestreamState dummy{p_back_, 300.0, 0.0, 0.0, 0.0};
  apply_char_inviscid<CharKind::Outflow>(mesh, patch, gas, flux, prim, states, dummy, p_back_, ws);
}

void SubsonicOutflowBc::apply_viscous(const Mesh& mesh, const BoundaryPatch& patch,
                                      const IdealGas& gas, std::span<const Primitive> prim,
                                      std::span<const double> grad_u, std::span<const double> grad_v,
                                      std::span<const double> grad_w, std::span<const double> grad_T,
                                      std::span<const double> mu_eff, std::span<const double> kappa_eff,
                                      ResidualWorkspace& ws, std::vector<WallMeasure>*) const {
  const FreestreamState dummy{p_back_, 300.0, 0.0, 0.0, 0.0};
  apply_char_viscous<CharKind::Outflow>(mesh, patch, gas, prim, grad_u, grad_v, grad_w, grad_T,
                                        mu_eff, kappa_eff, dummy, p_back_, ws);
}

FarfieldBc::FarfieldBc(FreestreamState freestream, FarfieldMode mode)
    : fs_(freestream), mode_(mode) {
  validate_fs(fs_);
}

void FarfieldBc::apply_inviscid(const Mesh& mesh, const BoundaryPatch& patch,
                                const IdealGas& gas, const InviscidFlux& flux,
                                std::span<const Primitive> prim,
                                const StateField& states, ResidualWorkspace& ws) const {
  switch (mode_) {
    case FarfieldMode::Riemann:
      apply_char_inviscid<CharKind::FarfieldRiemann>(mesh, patch, gas, flux, prim, states, fs_, 0.0, ws);
      break;
    case FarfieldMode::OutflowPressure:
      apply_char_inviscid<CharKind::FarfieldOutflowPressure>(mesh, patch, gas, flux, prim, states, fs_, 0.0, ws);
      break;
  }
}

void FarfieldBc::apply_viscous(const Mesh& mesh, const BoundaryPatch& patch,
                               const IdealGas& gas, std::span<const Primitive> prim,
                               std::span<const double> grad_u, std::span<const double> grad_v,
                               std::span<const double> grad_w, std::span<const double> grad_T,
                               std::span<const double> mu_eff, std::span<const double> kappa_eff,
                               ResidualWorkspace& ws, std::vector<WallMeasure>*) const {
  switch (mode_) {
    case FarfieldMode::Riemann:
      apply_char_viscous<CharKind::FarfieldRiemann>(mesh, patch, gas, prim, grad_u, grad_v, grad_w, grad_T,
                                                    mu_eff, kappa_eff, fs_, 0.0, ws);
      break;
    case FarfieldMode::OutflowPressure:
      apply_char_viscous<CharKind::FarfieldOutflowPressure>(mesh, patch, gas, prim, grad_u, grad_v, grad_w, grad_T,
                                                            mu_eff, kappa_eff, fs_, 0.0, ws);
      break;
  }
}

}  // namespace rans
