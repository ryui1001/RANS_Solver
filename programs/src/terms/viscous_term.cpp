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
#include <atomic>
#include <cmath>
#include <exception>

#include "rans/core/parallel_for.hpp"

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

// Nishikawa (2010, AIAA-2010-5093) alpha-damping face gradient (Edge-Midpoint form, alpha = 4/3).
// Shared identically between interior and periodic faces: preserves exact linear fields
// on arbitrary skewed unstructured meshes while strongly damping odd-even modes.
inline void alpha_damping_face_grad(const double gL[3], const double gR[3],
                                    double qL, double qR,
                                    const double e_lr[3], const double n[3],
                                    double g_out[3]) {
  constexpr double kAlpha = 4.0 / 3.0;
  const double g_avg[3] = {0.5 * (gL[0] + gR[0]), 0.5 * (gL[1] + gR[1]), 0.5 * (gL[2] + gR[2])};
  const double e_len = std::sqrt(e_lr[0] * e_lr[0] + e_lr[1] * e_lr[1] + e_lr[2] * e_lr[2]);
  const double e_dot_n = e_lr[0] * n[0] + e_lr[1] * n[1] + e_lr[2] * n[2];
  const double d_eff = std::fmax(std::fabs(e_dot_n), 0.05 * e_len);
  if (d_eff > 1e-30) {
    const double sgn = (e_dot_n >= 0.0) ? 1.0 : -1.0;
    const double jump = (qR - qL) - (g_avg[0] * e_lr[0] + g_avg[1] * e_lr[1] + g_avg[2] * e_lr[2]);
    const double coeff = (kAlpha * sgn / d_eff) * jump;
    g_out[0] = g_avg[0] + coeff * n[0];
    g_out[1] = g_avg[1] + coeff * n[1];
    g_out[2] = g_avg[2] + coeff * n[2];
  } else {
    g_out[0] = g_avg[0];
    g_out[1] = g_avg[1];
    g_out[2] = g_avg[2];
  }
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
                             const StateField& states, std::span<const Primitive> prim,
                             BoundarySet& bcs, ResidualWorkspace& ws) {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (states.size() != nc || prim.size() != nc || ws.residual.size() != nc ||
      ws.face_spec_rad.size() != mesh.faces.size()) {
    throw SolverError(ErrCode::CountMismatch, "ViscousTerm workspace size mismatch");
  }

  grad_bank_.update(*grad_, mesh, prim);
  const auto grad_u = grad_bank_.grad_u();
  const auto grad_v = grad_bank_.grad_v();
  const auto grad_w = grad_bank_.grad_w();
  const auto grad_T = grad_bank_.grad_T();

  mu_mol_.resize(nc);
  kappa_mol_.resize(nc);
  mu_t_.resize(nc);
  kappa_t_.resize(nc);
  mu_eff_.resize(nc);
  kappa_eff_.resize(nc);

  mol_visc_->compute_cells(gas, prim, mu_mol_, kappa_mol_);
  turb_model_->compute_eddy_viscosity(mesh, gas, prim, grad_u, grad_v, grad_w,
                                      mu_mol_, mu_t_, kappa_t_);

  // セル別書き込みのみ → 並列化してもスレッド数非依存・ビット一致。
  parallel_for(0, nc, [&](std::size_t c) {
    mu_eff_[c] = mu_mol_[c] + mu_t_[c];
    kappa_eff_[c] = kappa_mol_[c] + kappa_t_[c];
  });

  const double cv = gas.cv();

  // 1. Interior faces — 面ごとの独立評価のみ並列化（face_flux_visc に書く）。
  //    セル残差への加算は accumulate_viscous_to_cells（Task 6 と同一の集約順）で行う。
  //    check_finite_flux が投げ得るので exception_ptr に退避してループ後に再送出する。
  std::atomic_flag failed = ATOMIC_FLAG_INIT;
  std::exception_ptr eptr;
  parallel_for(0, mesh.n_interior_faces, [&](long long fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    const std::size_t a = static_cast<std::size_t>(f.owner);
    const std::size_t b = static_cast<std::size_t>(f.neighbour);
    try {
      const double e_lr[3] = {
          mesh.cell_centroid[3 * b + 0] - mesh.cell_centroid[3 * a + 0],
          mesh.cell_centroid[3 * b + 1] - mesh.cell_centroid[3 * a + 1],
          mesh.cell_centroid[3 * b + 2] - mesh.cell_centroid[3 * a + 2],
      };
      double gu[3], gv[3], gw[3], gT[3];
      alpha_damping_face_grad(&grad_u[3 * a], &grad_u[3 * b], prim[a].u, prim[b].u, e_lr, f.normal, gu);
      alpha_damping_face_grad(&grad_v[3 * a], &grad_v[3 * b], prim[a].v, prim[b].v, e_lr, f.normal, gv);
      alpha_damping_face_grad(&grad_w[3 * a], &grad_w[3 * b], prim[a].w, prim[b].w, e_lr, f.normal, gw);
      alpha_damping_face_grad(&grad_T[3 * a], &grad_T[3 * b], prim[a].T, prim[b].T, e_lr, f.normal, gT);
      const double uf = 0.5 * (prim[a].u + prim[b].u);
      const double vf = 0.5 * (prim[a].v + prim[b].v);
      const double wf = 0.5 * (prim[a].w + prim[b].w);
      const double mu_f = 0.5 * (mu_eff_[a] + mu_eff_[b]);
      const double kappa_f = 0.5 * (kappa_eff_[a] + kappa_eff_[b]);
      const Flux5 fv = eval_viscous_face(f.normal, f.area, gu, gv, gw, gT, uf, vf, wf, mu_f, kappa_f);
      ws.face_flux_visc[idx] = fv;

      const double rho_f = 0.5 * (prim[a].rho + prim[b].rho);
      const double d_on = f.d_owner + f.d_neighbour;
      const double nu_eff = std::fmax((4.0 / 3.0) * mu_f / rho_f, kappa_f / (rho_f * cv));
      ws.face_spec_rad[idx] += 2.0 * nu_eff * f.area / d_on;
    } catch (...) {
      if (!failed.test_and_set()) eptr = std::current_exception();
    }
  });
  if (eptr) std::rethrow_exception(eptr);

  // 2. Periodic pairs (unified alpha_damping_face_grad with interior faces).
  parallel_for(0, static_cast<long long>(mesh.periodic_pairs.size()), [&](long long pi) {
    const PeriodicPair& pp = mesh.periodic_pairs[static_cast<std::size_t>(pi)];
    if (pp.cell_a == pp.cell_b) {
      ws.face_flux_visc[static_cast<std::size_t>(pp.face_a)] = Flux5{};
      return;
    }
    const std::size_t a = static_cast<std::size_t>(pp.cell_a);
    const std::size_t b = static_cast<std::size_t>(pp.cell_b);
    const std::size_t ia = static_cast<std::size_t>(pp.face_a);
    const std::size_t ib = static_cast<std::size_t>(pp.face_b);
    const FaceGeom& fa = mesh.faces[ia];
    const FaceGeom& fb = mesh.faces[ib];
    const double rb[3] = {
        mesh.cell_centroid[3 * b + 0] - fb.centroid[0],
        mesh.cell_centroid[3 * b + 1] - fb.centroid[1],
        mesh.cell_centroid[3 * b + 2] - fb.centroid[2],
    };
    double rb_a[3] = {rb[0], rb[1], rb[2]};
    double ub_a[3] = {prim[b].u, prim[b].v, prim[b].w};
    double gu_b[3] = {grad_u[3 * b + 0], grad_u[3 * b + 1], grad_u[3 * b + 2]};
    double gv_b[3] = {grad_v[3 * b + 0], grad_v[3 * b + 1], grad_v[3 * b + 2]};
    double gw_b[3] = {grad_w[3 * b + 0], grad_w[3 * b + 1], grad_w[3 * b + 2]};
    double gT_b[3] = {grad_T[3 * b + 0], grad_T[3 * b + 1], grad_T[3 * b + 2]};
    if (pp.is_rotational) {
      pp.rotate_b_to_a(rb, rb_a);
      const double ub_orig[3] = {ub_a[0], ub_a[1], ub_a[2]};
      pp.rotate_b_to_a(ub_orig, ub_a);
      const double gT_orig[3] = {gT_b[0], gT_b[1], gT_b[2]};
      pp.rotate_b_to_a(gT_orig, gT_b);
      // G_b_at_a = R^T * G_b * R
      const double* R = pp.rot_a_to_b;
      const double Gb[3][3] = {
          {gu_b[0], gu_b[1], gu_b[2]},
          {gv_b[0], gv_b[1], gv_b[2]},
          {gw_b[0], gw_b[1], gw_b[2]},
      };
      double T[3][3]{};
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          T[i][j] = Gb[i][0] * R[0 * 3 + j] + Gb[i][1] * R[1 * 3 + j] + Gb[i][2] * R[2 * 3 + j];
      for (int j = 0; j < 3; ++j) {
        gu_b[j] = R[0 * 3 + 0] * T[0][j] + R[1 * 3 + 0] * T[1][j] + R[2 * 3 + 0] * T[2][j];
        gv_b[j] = R[0 * 3 + 1] * T[0][j] + R[1 * 3 + 1] * T[1][j] + R[2 * 3 + 1] * T[2][j];
        gw_b[j] = R[0 * 3 + 2] * T[0][j] + R[1 * 3 + 2] * T[1][j] + R[2 * 3 + 2] * T[2][j];
      }
    }
    const double e_lr[3] = {
        (fa.centroid[0] - mesh.cell_centroid[3 * a + 0]) + rb_a[0],
        (fa.centroid[1] - mesh.cell_centroid[3 * a + 1]) + rb_a[1],
        (fa.centroid[2] - mesh.cell_centroid[3 * a + 2]) + rb_a[2],
    };
    double gu[3], gv[3], gw[3], gT[3];
    alpha_damping_face_grad(&grad_u[3 * a], gu_b, prim[a].u, ub_a[0], e_lr, fa.normal, gu);
    alpha_damping_face_grad(&grad_v[3 * a], gv_b, prim[a].v, ub_a[1], e_lr, fa.normal, gv);
    alpha_damping_face_grad(&grad_w[3 * a], gw_b, prim[a].w, ub_a[2], e_lr, fa.normal, gw);
    alpha_damping_face_grad(&grad_T[3 * a], gT_b, prim[a].T, prim[b].T, e_lr, fa.normal, gT);
    const double uf = 0.5 * (prim[a].u + ub_a[0]);
    const double vf = 0.5 * (prim[a].v + ub_a[1]);
    const double wf = 0.5 * (prim[a].w + ub_a[2]);
    const double mu_f = 0.5 * (mu_eff_[a] + mu_eff_[b]);
    const double kappa_f = 0.5 * (kappa_eff_[a] + kappa_eff_[b]);
    const Flux5 fv = eval_viscous_face(fa.normal, fa.area, gu, gv, gw, gT, uf, vf, wf, mu_f, kappa_f);
    ws.face_flux_visc[ia] = fv;

    const double rho_f = 0.5 * (prim[a].rho + prim[b].rho);
    const double d_on = fa.d_owner + fb.d_owner;
    const double nu_eff = std::fmax((4.0 / 3.0) * mu_f / rho_f, kappa_f / (rho_f * cv));
    const double lv = 2.0 * nu_eff * fa.area / d_on;
    ws.face_spec_rad[ia] += lv;
    ws.face_spec_rad[ib] += lv;
  });

  // セル集約（内面 face id 昇順 → 周期ペア出現順 = 変更前の面優先順と同一）。
  ws.accumulate_viscous_to_cells(mesh);

  // 3. Boundary patches + boundary viscous spectral radius
  wall_measures_.clear();
  bcs.apply_viscous(mesh, gas, prim, grad_u, grad_v, grad_w, grad_T,
                    mu_eff_, kappa_eff_, ws, &wall_measures_);

  // 境界面別書き込み（face_spec_rad[idx] の += は面別に一意）→ 並列化してもビット一致。
  parallel_for(static_cast<long long>(mesh.n_interior_faces),
               static_cast<long long>(mesh.faces.size()), [&](long long fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    const std::size_t own = static_cast<std::size_t>(f.owner);
    const double nu_eff =
        std::fmax((4.0 / 3.0) * mu_eff_[own] / prim[own].rho,
                  kappa_eff_[own] / (prim[own].rho * cv));
    ws.face_spec_rad[idx] += nu_eff * f.area / f.d_owner;
  });
}

const GradientBank& ViscousTerm::update_gradients(const Mesh& mesh,
                                                  std::span<const Primitive> prim) const {
  grad_bank_.update(*grad_, mesh, prim);
  return grad_bank_;
}

void ViscousTerm::cell_gradient(long long cell, double gu[3], double gv[3],
                                double gw[3], double gT[3]) const {
  const auto grad_u = grad_bank_.grad_u();
  const auto grad_v = grad_bank_.grad_v();
  const auto grad_w = grad_bank_.grad_w();
  const auto grad_T = grad_bank_.grad_T();
  if (cell < 0 || static_cast<std::size_t>(cell * 3 + 2) >= grad_u.size()) {
    throw SolverError(ErrCode::CountMismatch, "cell_gradient index out of range");
  }
  const std::size_t c3 = 3 * static_cast<std::size_t>(cell);
  for (int k = 0; k < 3; ++k) {
    gu[k] = grad_u[c3 + static_cast<std::size_t>(k)];
    gv[k] = grad_v[c3 + static_cast<std::size_t>(k)];
    gw[k] = grad_w[c3 + static_cast<std::size_t>(k)];
    gT[k] = grad_T[c3 + static_cast<std::size_t>(k)];
  }
}

}  // namespace rans
