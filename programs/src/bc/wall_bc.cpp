// ============================================================================
// ① 役割 (Role):
//    滑り壁および粘着壁（断熱 Q_w=+0.0 / 等温 / 移動壁、G2/G3 高次壁面勾配）の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - SlipWallBc::apply_inviscid(): v_ghost = v - 2(v·n)n
//    - NoSlipWallBc::apply_inviscid(): mass_flux = +0.0, p·ΔS
//    - NoSlipWallBc::apply_viscous(): G2/G3 壁面法線微分 + 断熱時 Q_w = +0.0 厳密構築
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.7
//    - docs/refactoring_implementation_plan.md Review Focus #4, Task 2
// ============================================================================
#include "rans/bc/wall_bc.hpp"

#include <cmath>
#include <vector>

#include "rans/core/parallel_for.hpp"

namespace rans {
namespace {

double wall_derivative_g2(double phi_w, double phi1, double d1, double phi2,
                          double d2, bool has_second) {
  if (!(d1 > 0.0) || !std::isfinite(phi1)) {
    throw SolverError(ErrCode::InvalidParameter, "invalid wall distance/value");
  }
  if (!has_second || !(d2 > d1) || !std::isfinite(phi2)) return (phi1 - phi_w) / d1;
  const double h1 = 2.0 * d1;
  const double h2 = 2.0 * (d2 - h1);
  if (!(h2 > 0.0)) return (phi1 - phi_w) / d1;
  const double a00 = 0.5 * h1;
  const double a01 = (1.0 / 3.0) * h1 * h1;
  const double a10 = h1 + 0.5 * h2;
  const double a11 = h1 * h1 + h1 * h2 + (1.0 / 3.0) * h2 * h2;
  const double r0 = phi1 - phi_w;
  const double r1 = phi2 - phi_w;
  const double det = a00 * a11 - a01 * a10;
  if (!std::isfinite(det) || std::fabs(det) < 1e-300) return (phi1 - phi_w) / d1;
  return (r0 * a11 - r1 * a01) / det;
}

double wall_derivative_g3(double phi_w, double phi1, double d1, double phi2,
                          double d2, double phi3, double d3) {
  if (!(d1 > 0.0) || !(d2 > d1) || !(d3 > d2) || !std::isfinite(phi1) ||
      !std::isfinite(phi2) || !std::isfinite(phi3)) {
    return wall_derivative_g2(phi_w, phi1, d1, phi2, d2, std::isfinite(phi2) && d2 > d1);
  }
  const double phi[3] = {phi1, phi2, phi3};
  double w[3];
  w[0] = 2.0 * d1;
  w[1] = 2.0 * (d2 - d1) - w[0];
  w[2] = 2.0 * (d3 - d2) - w[1];
  double M[3][3]{};
  double rhs[3]{};
  double lo = 0.0;
  for (int j = 0; j < 3; ++j) {
    const double h = w[j];
    const double A = lo, B = lo + h;
    if (!(h > 0.0) || !(B > A)) return wall_derivative_g2(phi_w, phi1, d1, phi2, d2, true);
    M[j][0] = ((B * B - A * A) / 2.0) / h;
    M[j][1] = ((B * B * B - A * A * A) / 3.0) / h;
    M[j][2] = ((B * B * B * B - A * A * A * A) / 4.0) / h;
    rhs[j] = phi[j] - phi_w;
    lo = B;
  }
  const double det =
      M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
      M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
      M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
  if (!std::isfinite(det) || std::fabs(det) < 1e-300) {
    return wall_derivative_g2(phi_w, phi1, d1, phi2, d2, true);
  }
  const double num =
      rhs[0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
      M[0][1] * (rhs[1] * M[2][2] - M[1][2] * rhs[2]) +
      M[0][2] * (rhs[1] * M[2][1] - M[1][1] * rhs[2]);
  const double b = num / det;
  return std::isfinite(b) ? b : wall_derivative_g2(phi_w, phi1, d1, phi2, d2, true);
}

std::vector<WallLineStencil> build_wall_stencils(const Mesh& mesh, const BoundaryPatch& patch) {
  const MeshTopology& topo = mesh.topology();
  auto step_inward = [&](long long cell, const double n_out[3]) -> long long {
    long long best = -1;
    double best_dot = 0.9;
    const std::size_t uc = static_cast<std::size_t>(cell);
    for (std::size_t p = topo.cell_face_ptr[uc]; p < topo.cell_face_ptr[uc + 1]; ++p) {
      const CellFaceEdge& e = topo.cell_face_edges[p];
      if (e.other < 0 || e.is_periodic) continue;
      const FaceGeom& g = mesh.faces[static_cast<std::size_t>(e.face)];
      const double dot = e.sign * (g.normal[0] * (-n_out[0]) + g.normal[1] * (-n_out[1]) +
                                   g.normal[2] * (-n_out[2]));
      if (dot > best_dot) {
        best_dot = dot;
        best = e.other;
      }
    }
    return best;
  };

  std::vector<WallLineStencil> out(patch.face_ids.size());
  for (std::size_t idx = 0; idx < patch.face_ids.size(); ++idx) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(patch.face_ids[idx])];
    const long long c1 = f.owner;
    const long long c2 = step_inward(c1, f.normal);
    out[idx].c2 = c2;
    if (c2 >= 0) {
      double dist = 0.0;
      for (int d = 0; d < 3; ++d) {
        dist += (mesh.cell_centroid[3 * static_cast<std::size_t>(c2) + static_cast<std::size_t>(d)] -
                 mesh.cell_centroid[3 * static_cast<std::size_t>(c1) + static_cast<std::size_t>(d)]) *
                (-f.normal[d]);
      }
      out[idx].d2 = f.d_owner + dist;
      const long long c3 = step_inward(c2, f.normal);
      out[idx].c3 = c3;
      if (c3 >= 0) {
        double dist3 = 0.0;
        for (int d = 0; d < 3; ++d) {
          dist3 += (mesh.cell_centroid[3 * static_cast<std::size_t>(c3) + static_cast<std::size_t>(d)] -
                    mesh.cell_centroid[3 * static_cast<std::size_t>(c2) + static_cast<std::size_t>(d)]) *
                   (-f.normal[d]);
        }
        out[idx].d3 = out[idx].d2 + dist3;
      }
    }
  }
  return out;
}

}  // namespace

WallThermal WallThermal::Isothermal(double T_w) {
  if (!std::isfinite(T_w) || !(T_w > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter, "isothermal wall T_wall must be positive");
  }
  return WallThermal{true, T_w};
}

bool SlipWallBc::has_unique_owners(const Mesh& mesh, const BoundaryPatch& patch) const {
  for (const auto& entry : patch_cache_) {
    if (entry.mesh == &mesh && entry.n_cells == mesh.n_cells &&
        entry.patch_name == patch.name && entry.face_count == patch.face_ids.size()) {
      return entry.unique_owners;
    }
  }
  std::vector<unsigned char> seen(static_cast<std::size_t>(mesh.n_cells), 0);
  bool unique = true;
  for (long long fi : patch.face_ids) {
    const std::size_t own = static_cast<std::size_t>(mesh.faces[static_cast<std::size_t>(fi)].owner);
    if (seen[own]) {
      unique = false;
      break;
    }
    seen[own] = 1;
  }
  patch_cache_.push_back(CachedSlipPatch{&mesh, mesh.n_cells, patch.name, patch.face_ids.size(), unique});
  return unique;
}

void SlipWallBc::apply_inviscid(const Mesh& mesh, const BoundaryPatch& patch,
                                const IdealGas& gas, const InviscidFlux& flux,
                                std::span<const Primitive> prim,
                                const StateField& states, ResidualWorkspace& ws) const {
  // 1) 面ごとの流束・スペクトル半径評価を流束側のパッチ一括カーネルへ委譲。
  flux.compute_slip_patch(mesh, patch, gas, prim, states, ws);
  // 2) セル残差・境界流束への加算。全面の owner が互いに素なパッチ（zmin/zmax や構造境界）は
  //    固定ブロック並列集約でスレッド数非依存・ビット決定的に加算する。
  const std::size_t nf = patch.face_ids.size();
  if (nf >= 1024 && has_unique_owners(mesh, patch)) {
    constexpr std::size_t kBlock = 2048;
    const std::size_t nb = (nf + kBlock - 1) / kBlock;
    std::vector<Flux5> partial(nb);
    parallel_for(0, nb, [&](std::size_t b) {
      const std::size_t lo = b * kBlock;
      const std::size_t hi = std::min(nf, lo + kBlock);
      Flux5 sum{};
      for (std::size_t k = lo; k < hi; ++k) {
        const std::size_t idx = static_cast<std::size_t>(patch.face_ids[k]);
        const std::size_t own = static_cast<std::size_t>(mesh.faces[idx].owner);
        const Flux5& fl = ws.face_flux[idx];
        ws.residual[own] += fl;
        sum += fl;
      }
      partial[b] = sum;
    });
    for (std::size_t b = 0; b < nb; ++b) {
      ws.boundary_flux += partial[b];
    }
  } else {
    for (long long fi : patch.face_ids) {
      const std::size_t idx = static_cast<std::size_t>(fi);
      const std::size_t own = static_cast<std::size_t>(mesh.faces[idx].owner);
      const Flux5& fl = ws.face_flux[idx];
      ws.residual[own] += fl;
      ws.boundary_flux += fl;
    }
  }
}

void SlipWallBc::apply_viscous(const Mesh&, const BoundaryPatch&, const IdealGas&,
                               std::span<const Primitive>, std::span<const double>,
                               std::span<const double>, std::span<const double>,
                               std::span<const double>, std::span<const double>,
                               std::span<const double>, ResidualWorkspace&,
                               std::vector<WallMeasure>*) const {}

NoSlipWallBc::NoSlipWallBc(WallThermal thermal, std::array<double, 3> wall_velocity,
                           RotatingFrame frame)
    : thermal_(thermal), velocity_(wall_velocity), frame_(frame) {
  if (thermal_.isothermal && (!std::isfinite(thermal_.T_wall) || !(thermal_.T_wall > 0.0))) {
    throw SolverError(ErrCode::InvalidParameter, "isothermal wall T_wall must be positive");
  }
  for (double c : velocity_) {
    if (!std::isfinite(c)) {
      throw SolverError(ErrCode::InvalidParameter, "wall velocity must be finite");
    }
  }
  frame_.validate();
}

void NoSlipWallBc::apply_inviscid(const Mesh& mesh, const BoundaryPatch& patch,
                                  const IdealGas&, const InviscidFlux& flux,
                                  std::span<const Primitive> prim,
                                  const StateField&, ResidualWorkspace& ws) const {
  const RotatingFrame& rf = frame_.enabled() ? frame_ : flux.rotating_frame();
  const bool use_mrf = rf.enabled();
  for (long long fi : patch.face_ids) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    const std::size_t own = static_cast<std::size_t>(f.owner);
    const Primitive& w = prim[own];
    const double vgn = use_mrf ? rf.frame_normal_velocity(f.centroid, f.normal) : 0.0;
    const double wn = (w.u * f.normal[0] + w.v * f.normal[1] + w.w * f.normal[2]) - vgn;
    ws.face_spec_rad[idx] = (std::fabs(wn) + w.a) * f.area;
    const Flux5 fl{0.0, w.p * f.area_vec[0], w.p * f.area_vec[1], w.p * f.area_vec[2],
                   w.p * f.area * vgn};
    ws.residual[own] += fl;
    ws.boundary_flux += fl;
  }
}

const std::vector<WallLineStencil>& NoSlipWallBc::get_stencils(
    const Mesh& mesh, const BoundaryPatch& patch) const {
  for (const CachedPatchStencils& entry : stencil_cache_) {
    if (entry.mesh == &mesh && entry.n_cells == mesh.n_cells &&
        entry.patch_name == patch.name && entry.face_count == patch.face_ids.size()) {
      return entry.stencils;
    }
  }
  CachedPatchStencils created;
  created.mesh = &mesh;
  created.n_cells = mesh.n_cells;
  created.patch_name = patch.name;
  created.face_count = patch.face_ids.size();
  created.stencils = build_wall_stencils(mesh, patch);
  stencil_cache_.push_back(std::move(created));
  return stencil_cache_.back().stencils;
}

void NoSlipWallBc::apply_viscous(const Mesh& mesh, const BoundaryPatch& patch,
                                 const IdealGas&, std::span<const Primitive> prim,
                                 std::span<const double> grad_u,
                                 std::span<const double> grad_v,
                                 std::span<const double> grad_w,
                                 std::span<const double> grad_T,
                                 std::span<const double> mu_eff,
                                 std::span<const double> kappa_eff,
                                 ResidualWorkspace& ws,
                                 std::vector<WallMeasure>* wall_measures_out) const {
  const std::vector<WallLineStencil>& stencils = get_stencils(mesh, patch);

  for (std::size_t p_idx = 0; p_idx < patch.face_ids.size(); ++p_idx) {
    const long long fi = patch.face_ids[p_idx];
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    const std::size_t c1 = static_cast<std::size_t>(f.owner);
    const WallLineStencil& st = stencils[p_idx];
    const Primitive& q1 = prim[c1];
    const double d1 = f.d_owner;
    const double* n = f.normal;

    const double* cell_g[3] = {&grad_u[3 * c1], &grad_v[3 * c1], &grad_w[3 * c1]};
    const double q1_vel[3] = {q1.u, q1.v, q1.w};
    std::array<double, 3> uw = velocity_;
    if (frame_.enabled() && !stationary_in_inertial_) {
      double vg[3];
      frame_.frame_velocity(f.centroid, vg);
      uw[0] += vg[0];
      uw[1] += vg[1];
      uw[2] += vg[2];
    }
    double G[3][3];
    for (int i = 0; i < 3; ++i) {
      const double phi_w = uw[static_cast<std::size_t>(i)];
      const double phi1 = q1_vel[i];
      double phi2 = phi1;
      if (st.c2 >= 0) {
        const Primitive& q2 = prim[static_cast<std::size_t>(st.c2)];
        phi2 = (i == 0) ? q2.u : (i == 1 ? q2.v : q2.w);
      }
      double b = 0.0;
      if (st.c3 >= 0) {
        const Primitive& q3 = prim[static_cast<std::size_t>(st.c3)];
        const double phi3 = (i == 0) ? q3.u : (i == 1 ? q3.v : q3.w);
        b = wall_derivative_g3(phi_w, phi1, d1, phi2, st.d2, phi3, st.d3);
      } else {
        b = wall_derivative_g2(phi_w, phi1, d1, phi2, st.d2, st.c2 >= 0);
      }
      const double* gi = cell_g[i];
      const double gn = gi[0] * n[0] + gi[1] * n[1] + gi[2] * n[2];
      for (int j = 0; j < 3; ++j) {
        G[i][j] = (gi[j] - gn * n[j]) - b * n[j];
      }
    }

    const double div = G[0][0] + G[1][1] + G[2][2];
    const double mu = mu_eff[c1];
    double m[3]{};
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        const double tau_ij = mu * (G[i][j] + G[j][i] - (i == j ? (2.0 / 3.0) * div : 0.0));
        m[i] += tau_ij * n[j];
      }
    }

    double qn = 0.0;
    if (thermal_.isothermal) {
      const double T2 = (st.c2 >= 0) ? prim[static_cast<std::size_t>(st.c2)].T : q1.T;
      const double T3 = (st.c3 >= 0) ? prim[static_cast<std::size_t>(st.c3)].T : T2;
      const double dT_ds = (st.c3 >= 0)
                               ? wall_derivative_g3(thermal_.T_wall, q1.T, d1, T2, st.d2, T3, st.d3)
                               : wall_derivative_g2(thermal_.T_wall, q1.T, d1, T2, st.d2, st.c2 >= 0);
      qn = kappa_eff[c1] * dT_ds;
    } else {
      qn = +0.0;  // Adiabatic: exact +0.0 by flux construction
    }
    (void)grad_T;

    const double work = uw[0] * m[0] + uw[1] * m[1] + uw[2] * m[2];
    const Flux5 fv{0.0, -m[0] * f.area, -m[1] * f.area, -m[2] * f.area, (qn - work) * f.area};
    ws.residual[c1] += fv;
    ws.boundary_flux += fv;
    ws.wall_heat_flux += qn * f.area;
    ws.wall_work_flux += (-work) * f.area;

    if (wall_measures_out) {
      const double mn = m[0] * n[0] + m[1] * n[1] + m[2] * n[2];
      const double t0 = m[0] - mn * n[0], t1 = m[1] - mn * n[1], t2 = m[2] - mn * n[2];
      WallMeasure meas;
      meas.face = fi;
      meas.isothermal = thermal_.isothermal;
      meas.T_face = thermal_.isothermal ? thermal_.T_wall : q1.T;
      meas.Q_w = qn;
      meas.W_w = -work;
      meas.tau_n = std::sqrt(m[0] * m[0] + m[1] * m[1] + m[2] * m[2]);
      meas.tau_t = std::sqrt(t0 * t0 + t1 * t1 + t2 * t2);
      meas.mass_flux = +0.0;
      meas.velocity_wall = uw;
      wall_measures_out->push_back(meas);
    }
  }
}

}  // namespace rans
