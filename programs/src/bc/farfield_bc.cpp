// ============================================================================
// ① 役割 (Role):
//    1次元リーマン不変量特性境界状態構築および境界粘性・熱流束（Blazek §9.5）の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - SubsonicInflowBc, SubsonicOutflowBc, FarfieldBc::apply_inviscid() / apply_viscous()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.7
//    - docs/refactoring_implementation_plan.md Task 2
// ============================================================================
#include "rans/bc/farfield_bc.hpp"

#include <cmath>

namespace rans {
namespace {

enum class CharKind { Inflow, Outflow, Farfield };

void validate_fs(const FreestreamState& fs) {
  if (!std::isfinite(fs.p) || !(fs.p > 0.0) || !std::isfinite(fs.T) || !(fs.T > 0.0) ||
      !std::isfinite(fs.u) || !std::isfinite(fs.v) || !std::isfinite(fs.w)) {
    throw SolverError(ErrCode::InvalidParameter, "invalid freestream/inflow state");
  }
}

Primitive char_face_state(const Primitive& w, const IdealGas& gas,
                          const FreestreamState& fs, double p_back,
                          const double n[3], CharKind kind) {
  const double gm1 = gas.gamma() - 1.0;
  const double un = w.u * n[0] + w.v * n[1] + w.w * n[2];
  const double rho_in = fs.p / (gas.R() * fs.T);
  const double c_in = std::sqrt(gas.gamma() * fs.p / rho_in);
  const double un_in = fs.u * n[0] + fs.v * n[1] + fs.w * n[2];
  const bool inflow = (kind == CharKind::Inflow) ||
                      (kind == CharKind::Farfield && un_in < 0.0);

  Primitive f{};
  if (inflow) {
    const double s_in = fs.p / std::pow(rho_in, gas.gamma());
    const double j_plus = un + 2.0 * w.a / gm1;
    const double j_minus = un_in - 2.0 * c_in / gm1;
    const double un_f = 0.5 * (j_plus + j_minus);
    const double c_f = 0.25 * gm1 * (j_plus - j_minus);
    if (!(c_f > 0.0) || !std::isfinite(c_f)) {
      throw SolverError(ErrCode::NonPositiveState, "non-positive characteristic speed at inflow");
    }
    const double rho = std::pow(c_f * c_f / (gas.gamma() * s_in), 1.0 / gm1);
    f.rho = rho;
    f.p = rho * c_f * c_f / gas.gamma();
    f.T = f.p / (rho * gas.R());
    f.a = c_f;
    const double vt[3] = {fs.u - un_in * n[0], fs.v - un_in * n[1], fs.w - un_in * n[2]};
    f.u = un_f * n[0] + vt[0];
    f.v = un_f * n[1] + vt[1];
    f.w = un_f * n[2] + vt[2];
  } else if (kind == CharKind::Outflow) {
    const double s_i = w.p / std::pow(w.rho, gas.gamma());
    const double rho_b = std::pow(p_back / s_i, 1.0 / gas.gamma());
    const double c_b = std::sqrt(gas.gamma() * p_back / rho_b);
    const double j_plus = un + 2.0 * w.a / gm1;
    const double un_f = j_plus - 2.0 * c_b / gm1;
    const double vt[3] = {w.u - un * n[0], w.v - un * n[1], w.w - un * n[2]};
    f.rho = rho_b;
    f.p = p_back;
    f.T = p_back / (rho_b * gas.R());
    f.a = c_b;
    f.u = un_f * n[0] + vt[0];
    f.v = un_f * n[1] + vt[1];
    f.w = un_f * n[2] + vt[2];
  } else {
    const double s_i = w.p / std::pow(w.rho, gas.gamma());
    const double j_plus = un + 2.0 * w.a / gm1;
    const double j_minus = un_in - 2.0 * c_in / gm1;
    const double un_f = 0.5 * (j_plus + j_minus);
    const double c_f = 0.25 * gm1 * (j_plus - j_minus);
    if (!(c_f > 0.0) || !std::isfinite(c_f)) {
      throw SolverError(ErrCode::NonPositiveState, "non-positive characteristic speed at farfield");
    }
    const double rho = std::pow(c_f * c_f / (gas.gamma() * s_i), 1.0 / gm1);
    f.rho = rho;
    f.p = rho * c_f * c_f / gas.gamma();
    f.T = f.p / (rho * gas.R());
    f.a = c_f;
    const double vt[3] = {w.u - un * n[0], w.v - un * n[1], w.w - un * n[2]};
    f.u = un_f * n[0] + vt[0];
    f.v = un_f * n[1] + vt[1];
    f.w = un_f * n[2] + vt[2];
  }
  validate_primitive(f);
  return f;
}

void apply_char_inviscid(const Mesh& mesh, const BoundaryPatch& patch,
                         const IdealGas& gas, const InviscidFlux& flux,
                         std::span<const Primitive> prim, const StateField& states,
                         const FreestreamState& fs, double p_back, CharKind kind,
                         ResidualWorkspace& ws) {
  for (long long fi : patch.face_ids) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    const std::size_t own = static_cast<std::size_t>(f.owner);
    const Primitive face_w = char_face_state(prim[own], gas, fs, p_back, f.normal, kind);
    const Conservative face_u = gas.to_conservative(face_w);
    double spec = 0.0;
    const Flux5 fl = flux.evaluate_single(gas, states[own], face_u, f.normal, f.area, &spec);
    ws.face_spec_rad[idx] = spec;
    ws.residual[own] += fl;
    ws.boundary_flux += fl;
  }
}

void apply_char_viscous(const Mesh& mesh, const BoundaryPatch& patch,
                        const IdealGas& gas, std::span<const Primitive> prim,
                        std::span<const double> grad_u, std::span<const double> grad_v,
                        std::span<const double> grad_w, std::span<const double> grad_T,
                        std::span<const double> mu_eff, std::span<const double> kappa_eff,
                        const FreestreamState& fs, double p_back, CharKind kind,
                        ResidualWorkspace& ws) {
  for (long long fi : patch.face_ids) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    const std::size_t own = static_cast<std::size_t>(f.owner);
    const Primitive& w = prim[own];
    const Primitive face_w = char_face_state(w, gas, fs, p_back, f.normal, kind);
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

SubsonicInflowBc::SubsonicInflowBc(FreestreamState inflow) : inflow_(inflow) {
  validate_fs(inflow_);
}

void SubsonicInflowBc::apply_inviscid(const Mesh& mesh, const BoundaryPatch& patch,
                                      const IdealGas& gas, const InviscidFlux& flux,
                                      std::span<const Primitive> prim,
                                      const StateField& states, ResidualWorkspace& ws) const {
  apply_char_inviscid(mesh, patch, gas, flux, prim, states, inflow_, 0.0, CharKind::Inflow, ws);
}

void SubsonicInflowBc::apply_viscous(const Mesh& mesh, const BoundaryPatch& patch,
                                     const IdealGas& gas, std::span<const Primitive> prim,
                                     std::span<const double> grad_u, std::span<const double> grad_v,
                                     std::span<const double> grad_w, std::span<const double> grad_T,
                                     std::span<const double> mu_eff, std::span<const double> kappa_eff,
                                     ResidualWorkspace& ws, std::vector<WallMeasure>*) const {
  apply_char_viscous(mesh, patch, gas, prim, grad_u, grad_v, grad_w, grad_T,
                     mu_eff, kappa_eff, inflow_, 0.0, CharKind::Inflow, ws);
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
  apply_char_inviscid(mesh, patch, gas, flux, prim, states, dummy, p_back_, CharKind::Outflow, ws);
}

void SubsonicOutflowBc::apply_viscous(const Mesh& mesh, const BoundaryPatch& patch,
                                      const IdealGas& gas, std::span<const Primitive> prim,
                                      std::span<const double> grad_u, std::span<const double> grad_v,
                                      std::span<const double> grad_w, std::span<const double> grad_T,
                                      std::span<const double> mu_eff, std::span<const double> kappa_eff,
                                      ResidualWorkspace& ws, std::vector<WallMeasure>*) const {
  const FreestreamState dummy{p_back_, 300.0, 0.0, 0.0, 0.0};
  apply_char_viscous(mesh, patch, gas, prim, grad_u, grad_v, grad_w, grad_T,
                     mu_eff, kappa_eff, dummy, p_back_, CharKind::Outflow, ws);
}

FarfieldBc::FarfieldBc(FreestreamState freestream) : fs_(freestream) {
  validate_fs(fs_);
}

void FarfieldBc::apply_inviscid(const Mesh& mesh, const BoundaryPatch& patch,
                                const IdealGas& gas, const InviscidFlux& flux,
                                std::span<const Primitive> prim,
                                const StateField& states, ResidualWorkspace& ws) const {
  apply_char_inviscid(mesh, patch, gas, flux, prim, states, fs_, 0.0, CharKind::Farfield, ws);
}

void FarfieldBc::apply_viscous(const Mesh& mesh, const BoundaryPatch& patch,
                               const IdealGas& gas, std::span<const Primitive> prim,
                               std::span<const double> grad_u, std::span<const double> grad_v,
                               std::span<const double> grad_w, std::span<const double> grad_T,
                               std::span<const double> mu_eff, std::span<const double> kappa_eff,
                               ResidualWorkspace& ws, std::vector<WallMeasure>*) const {
  apply_char_viscous(mesh, patch, gas, prim, grad_u, grad_v, grad_w, grad_T,
                     mu_eff, kappa_eff, fs_, 0.0, CharKind::Farfield, ws);
}

}  // namespace rans
