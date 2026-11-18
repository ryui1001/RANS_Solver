// ============================================================================
// ① 役割 (Role):
//    ViscousTerm による勾配・粘性評価・内面/周期面/境界面の粘性流束積算の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - ViscousTerm::accumulate(): 内面・周期面・境界パッチの粘性応力・フーリエ熱流束と
//      拡散スペクトル半径 λ_visc の蓄積
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.3
// ============================================================================
#include "rans/terms/viscous_term.hpp"

#include <algorithm>
#include <cmath>

namespace rans {
namespace {

inline Flux5 eval_viscous_face(const double n[3], double area, const double gu[3],
                               const double gv[3], const double gw[3],
                               const double gT[3], double uf, double vf,
                               double wf, double mu, double kappa) {
  const double div = gu[0] + gv[1] + gw[2];
  const double g[3][3] = {{gu[0], gu[1], gu[2]},
                          {gv[0], gv[1], gv[2]},
                          {gw[0], gw[1], gw[2]}};
  double m[3]{};
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      const double tau = mu * (g[i][j] + g[j][i] - (i == j ? (2.0 / 3.0) * div : 0.0));
      m[i] += tau * n[j];
    }
  }
  const double work = uf * m[0] + vf * m[1] + wf * m[2];
  const double qn = -kappa * (gT[0] * n[0] + gT[1] * n[1] + gT[2] * n[2]);
  Flux5 fv{0.0, m[0] * area, m[1] * area, m[2] * area, (work - qn) * area};
  check_finite_flux(fv);
  return fv;
}

}  // namespace

ViscousTerm::ViscousTerm(std::unique_ptr<GradientEvaluator> grad,
                         std::unique_ptr<MolecularViscosity> mol_visc,
                         std::unique_ptr<TurbulenceModel> turb_model)
    : grad_(std::move(grad)),
      mol_visc_(std::move(mol_visc)),
      turb_model_(std::move(turb_model)) {
  if (!grad_ || !mol_visc_ || !turb_model_) {
    throw SolverError(ErrCode::InvalidParameter,
                      "ViscousTerm requires non-null gradient, viscosity, and turbulence components");
  }
}

void ViscousTerm::accumulate(const Mesh& mesh, const IdealGas& gas,
                             const StateField& states, BoundarySet& bcs,
                             ResidualWorkspace& ws) {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (states.size() != nc || ws.residual.size() != nc ||
      ws.face_spec_rad.size() != mesh.faces.size()) {
    throw SolverError(ErrCode::CountMismatch, "ViscousTerm workspace size mismatch");
  }

  gas.to_primitive_batch(states, prim_);
  grad_->compute_gradients(mesh, prim_, grad_u_, grad_v_, grad_w_, grad_T_);

  mu_mol_.resize(nc);
  kappa_mol_.resize(nc);
  mu_t_.resize(nc);
  kappa_t_.resize(nc);
  mu_eff_.resize(nc);
  kappa_eff_.resize(nc);

  mol_visc_->compute_cells(gas, prim_, mu_mol_, kappa_mol_);
  turb_model_->compute_eddy_viscosity(mesh, gas, prim_, grad_u_, mu_mol_, mu_t_, kappa_t_);

  for (std::size_t c = 0; c < nc; ++c) {
    mu_eff_[c] = mu_mol_[c] + mu_t_[c];
    kappa_eff_[c] = kappa_mol_[c] + kappa_t_[c];
  }

  const double cv = gas.cv();

  // 1. Interior faces
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    const std::size_t a = static_cast<std::size_t>(f.owner);
    const std::size_t b = static_cast<std::size_t>(f.neighbour);
    double gu[3], gv[3], gw[3], gT[3];
    for (int k = 0; k < 3; ++k) {
      gu[k] = 0.5 * (grad_u_[3 * a + static_cast<std::size_t>(k)] + grad_u_[3 * b + static_cast<std::size_t>(k)]);
      gv[k] = 0.5 * (grad_v_[3 * a + static_cast<std::size_t>(k)] + grad_v_[3 * b + static_cast<std::size_t>(k)]);
      gw[k] = 0.5 * (grad_w_[3 * a + static_cast<std::size_t>(k)] + grad_w_[3 * b + static_cast<std::size_t>(k)]);
      gT[k] = 0.5 * (grad_T_[3 * a + static_cast<std::size_t>(k)] + grad_T_[3 * b + static_cast<std::size_t>(k)]);
    }
    const double uf = 0.5 * (prim_[a].u + prim_[b].u);
    const double vf = 0.5 * (prim_[a].v + prim_[b].v);
    const double wf = 0.5 * (prim_[a].w + prim_[b].w);
    const double mu_f = 0.5 * (mu_eff_[a] + mu_eff_[b]);
    const double kappa_f = 0.5 * (kappa_eff_[a] + kappa_eff_[b]);
    const Flux5 fv = eval_viscous_face(f.normal, f.area, gu, gv, gw, gT, uf, vf, wf, mu_f, kappa_f);
    ws.residual[a] -= fv;
    ws.residual[b] += fv;

    const double rho_f = 0.5 * (prim_[a].rho + prim_[b].rho);
    const double d_on = f.d_owner + f.d_neighbour;
    const double nu_eff = std::fmax((4.0 / 3.0) * mu_f / rho_f, kappa_f / (rho_f * cv));
    ws.face_spec_rad[idx] += 2.0 * nu_eff * f.area / d_on;
  }

  // 2. Periodic pairs
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    if (pp.cell_a == pp.cell_b) continue;
    const std::size_t a = static_cast<std::size_t>(pp.cell_a);
    const std::size_t b = static_cast<std::size_t>(pp.cell_b);
    const std::size_t ia = static_cast<std::size_t>(pp.face_a);
    const std::size_t ib = static_cast<std::size_t>(pp.face_b);
    const FaceGeom& fa = mesh.faces[ia];
    const FaceGeom& fb = mesh.faces[ib];
    double gu[3], gv[3], gw[3], gT[3];
    for (int k = 0; k < 3; ++k) {
      gu[k] = 0.5 * (grad_u_[3 * a + static_cast<std::size_t>(k)] + grad_u_[3 * b + static_cast<std::size_t>(k)]);
      gv[k] = 0.5 * (grad_v_[3 * a + static_cast<std::size_t>(k)] + grad_v_[3 * b + static_cast<std::size_t>(k)]);
      gw[k] = 0.5 * (grad_w_[3 * a + static_cast<std::size_t>(k)] + grad_w_[3 * b + static_cast<std::size_t>(k)]);
      gT[k] = 0.5 * (grad_T_[3 * a + static_cast<std::size_t>(k)] + grad_T_[3 * b + static_cast<std::size_t>(k)]);
    }
    const double uf = 0.5 * (prim_[a].u + prim_[b].u);
    const double vf = 0.5 * (prim_[a].v + prim_[b].v);
    const double wf = 0.5 * (prim_[a].w + prim_[b].w);
    const double mu_f = 0.5 * (mu_eff_[a] + mu_eff_[b]);
    const double kappa_f = 0.5 * (kappa_eff_[a] + kappa_eff_[b]);
    const Flux5 fv = eval_viscous_face(fa.normal, fa.area, gu, gv, gw, gT, uf, vf, wf, mu_f, kappa_f);
    ws.residual[a] -= fv;
    ws.residual[b] += fv;

    const double rho_f = 0.5 * (prim_[a].rho + prim_[b].rho);
    const double d_on = fa.d_owner + fb.d_owner;
    const double nu_eff = std::fmax((4.0 / 3.0) * mu_f / rho_f, kappa_f / (rho_f * cv));
    const double lv = 2.0 * nu_eff * fa.area / d_on;
    ws.face_spec_rad[ia] += lv;
    ws.face_spec_rad[ib] += lv;
  }

  // 3. Boundary patches + boundary viscous spectral radius
  wall_measures_.clear();
  bcs.apply_viscous(mesh, gas, prim_, grad_u_, grad_v_, grad_w_, grad_T_,
                    mu_eff_, kappa_eff_, ws, &wall_measures_);

  for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(mesh.faces.size()); ++fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    const std::size_t own = static_cast<std::size_t>(f.owner);
    const double nu_eff =
        std::fmax((4.0 / 3.0) * mu_eff_[own] / prim_[own].rho,
                  kappa_eff_[own] / (prim_[own].rho * cv));
    ws.face_spec_rad[idx] += nu_eff * f.area / f.d_owner;
  }
}

void ViscousTerm::cell_gradient(long long cell, double gu[3], double gv[3],
                                double gw[3], double gT[3]) const {
  if (cell < 0 || static_cast<std::size_t>(cell * 3 + 2) >= grad_u_.size()) {
    throw SolverError(ErrCode::CountMismatch, "cell_gradient index out of range");
  }
  const std::size_t c3 = 3 * static_cast<std::size_t>(cell);
  for (int k = 0; k < 3; ++k) {
    gu[k] = grad_u_[c3 + static_cast<std::size_t>(k)];
    gv[k] = grad_v_[c3 + static_cast<std::size_t>(k)];
    gw[k] = grad_w_[c3 + static_cast<std::size_t>(k)];
    gT[k] = grad_T_[c3 + static_cast<std::size_t>(k)];
  }
}

}  // namespace rans
