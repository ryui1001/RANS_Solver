// ============================================================================
// ① 役割 (Role):
//    LU-SGS 陰解法の前進・後退スイープおよび解析的流束ヤコビアン積の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - LusgsIntegrator::step(): 対角項 D_c 構築、前進スイープ(L)、後退スイープ(U)、許容性検査
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.5
// ============================================================================
#include "rans/time/lusgs_integrator.hpp"

#include <cmath>

namespace rans {
namespace {

// Exact analytical Euler flux Jacobian-vector product: dF = A(Q) dQ . S
inline Flux5 euler_jacobian_vec(const Primitive& w, const Conservative& u,
                                double gamma, const Flux5& dq,
                                const double s[3]) {
  const double inv_rho = 1.0 / w.rho;
  const double du = (dq.mx - w.u * dq.mass) * inv_rho;
  const double dv = (dq.my - w.v * dq.mass) * inv_rho;
  const double dw = (dq.mz - w.w * dq.mass) * inv_rho;
  const double ke = 0.5 * (w.u * w.u + w.v * w.v + w.w * w.w);
  const double dp = (gamma - 1.0) *
                    (dq.energy - (w.u * dq.mx + w.v * dq.my + w.w * dq.mz - ke * dq.mass));
  const double vn = w.u * s[0] + w.v * s[1] + w.w * s[2];
  const double H = (u.rho_E + w.p) * inv_rho;

  const double df_mass = dq.mx * s[0] + dq.my * s[1] + dq.mz * s[2];
  return Flux5{
      df_mass,
      w.u * df_mass + w.rho * vn * du + dp * s[0],
      w.v * df_mass + w.rho * vn * dv + dp * s[1],
      w.w * df_mass + w.rho * vn * dw + dp * s[2],
      H * df_mass + vn * (dq.energy + dp - H * dq.mass),
  };
}

}  // namespace

LusgsIntegrator::LusgsIntegrator(double omega) : omega_(omega) {
  if (!std::isfinite(omega_) || !(omega_ > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter, "LusgsIntegrator omega must be positive");
  }
}

void LusgsIntegrator::ensure_cache(const Mesh& mesh) {
  if (cached_mesh_ == &mesh && cached_cells_ == mesh.n_cells &&
      cached_int_faces_ == mesh.n_interior_faces) {
    return;
  }
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  lower_.assign(nc, {});
  upper_.assign(nc, {});
  cell_faces_.assign(nc, {});

  auto add_pair = [&](long long a, long long b, long long fa, long long fb,
                      const double s_a_to_b[3]) {
    SweepEdge ea{b, fa, {s_a_to_b[0], s_a_to_b[1], s_a_to_b[2]}};
    SweepEdge eb{a, fb, {-s_a_to_b[0], -s_a_to_b[1], -s_a_to_b[2]}};
    if (b < a) {
      lower_[static_cast<std::size_t>(a)].push_back(ea);
      upper_[static_cast<std::size_t>(b)].push_back(eb);
    } else if (b > a) {
      upper_[static_cast<std::size_t>(a)].push_back(ea);
      lower_[static_cast<std::size_t>(b)].push_back(eb);
    }
  };

  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    cell_faces_[static_cast<std::size_t>(f.owner)].push_back(fi);
    cell_faces_[static_cast<std::size_t>(f.neighbour)].push_back(fi);
    add_pair(f.owner, f.neighbour, fi, fi, f.area_vec);
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    cell_faces_[static_cast<std::size_t>(pp.cell_a)].push_back(pp.face_a);
    cell_faces_[static_cast<std::size_t>(pp.cell_b)].push_back(pp.face_b);
    const FaceGeom& fa = mesh.faces[static_cast<std::size_t>(pp.face_a)];
    add_pair(pp.cell_a, pp.cell_b, pp.face_a, pp.face_b, fa.area_vec);
  }
  for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(mesh.faces.size()); ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    bool is_periodic = false;
    for (const PeriodicPair& pp : mesh.periodic_pairs) {
      if (pp.face_a == fi || pp.face_b == fi) {
        is_periodic = true;
        break;
      }
    }
    if (!is_periodic) {
      cell_faces_[static_cast<std::size_t>(f.owner)].push_back(fi);
    }
  }

  cached_mesh_ = &mesh;
  cached_cells_ = mesh.n_cells;
  cached_int_faces_ = mesh.n_interior_faces;
}

StepStatus LusgsIntegrator::step(const Mesh& mesh, const IdealGas& gas,
                                 ResidualEvaluator& eq, StateField& states,
                                 ResidualWorkspace& ws) {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (states.size() != nc) {
    throw SolverError(ErrCode::CountMismatch, "state count mismatch in LusgsIntegrator");
  }
  ensure_cache(mesh);
  ws.resize(mesh.n_cells, static_cast<long long>(mesh.faces.size()));

  StepStatus status;
  status.local_time = eq.is_local_time();

  try {
    eq.evaluate(mesh, gas, states, ws);
    gas.to_primitive_batch(states, prim_);
  } catch (const SolverError& e) {
    status.aborted = true;
    status.abort_detail = e.what();
    return status;
  }

  status.residual_l2 = ws.l2_norm(mesh);
  status.dt_min = ws.cell_dt[0];
  status.dt_max = ws.cell_dt[0];
  for (std::size_t c = 0; c < nc; ++c) {
    status.dt_min = std::fmin(status.dt_min, ws.cell_dt[c]);
    status.dt_max = std::fmax(status.dt_max, ws.cell_dt[c]);
  }

  diag_.resize(nc);
  dq_star_.assign(nc, Flux5{});
  dq_.assign(nc, Flux5{});
  const double gamma = gas.gamma();

  for (std::size_t c = 0; c < nc; ++c) {
    double sum_lam = 0.0;
    for (long long fi : cell_faces_[c]) {
      sum_lam += ws.face_spec_rad[static_cast<std::size_t>(fi)];
    }
    diag_[c] = ws.cell_diag_add[c] + 0.5 * omega_ * sum_lam;
    if (!std::isfinite(diag_[c]) || !(diag_[c] > 0.0)) {
      status.aborted = true;
      status.abort_cell = static_cast<long long>(c);
      status.abort_detail = "non-positive LU-SGS diagonal";
      return status;
    }
  }

  // Forward sweep (D + L) dQ* = -R
  for (std::size_t c = 0; c < nc; ++c) {
    const Flux5& r = ws.residual[c];
    Flux5 rhs{-r.mass, -r.mx, -r.my, -r.mz, -r.energy};
    for (const SweepEdge& e : lower_[c]) {
      const std::size_t nb = static_cast<std::size_t>(e.neighbour);
      const double lam = omega_ * ws.face_spec_rad[static_cast<std::size_t>(e.face)];
      const Flux5& dqn = dq_star_[nb];
      const Flux5 df = euler_jacobian_vec(prim_[nb], states[nb], gamma, dqn, e.area_vec);
      rhs.mass += 0.5 * (lam * dqn.mass - df.mass);
      rhs.mx += 0.5 * (lam * dqn.mx - df.mx);
      rhs.my += 0.5 * (lam * dqn.my - df.my);
      rhs.mz += 0.5 * (lam * dqn.mz - df.mz);
      rhs.energy += 0.5 * (lam * dqn.energy - df.energy);
    }
    const double inv_d = 1.0 / diag_[c];
    dq_star_[c] = Flux5{rhs.mass * inv_d, rhs.mx * inv_d, rhs.my * inv_d,
                        rhs.mz * inv_d, rhs.energy * inv_d};
  }

  // Backward sweep (D + U) dQ = D dQ*
  for (long long ci = mesh.n_cells - 1; ci >= 0; --ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    Flux5 rhs{};
    for (const SweepEdge& e : upper_[c]) {
      const std::size_t nb = static_cast<std::size_t>(e.neighbour);
      const double lam = omega_ * ws.face_spec_rad[static_cast<std::size_t>(e.face)];
      const Flux5& dqn = dq_[nb];
      const Flux5 df = euler_jacobian_vec(prim_[nb], states[nb], gamma, dqn, e.area_vec);
      rhs.mass += 0.5 * (lam * dqn.mass - df.mass);
      rhs.mx += 0.5 * (lam * dqn.mx - df.mx);
      rhs.my += 0.5 * (lam * dqn.my - df.my);
      rhs.mz += 0.5 * (lam * dqn.mz - df.mz);
      rhs.energy += 0.5 * (lam * dqn.energy - df.energy);
    }
    const double inv_d = 1.0 / diag_[c];
    dq_[c] = Flux5{
        dq_star_[c].mass + rhs.mass * inv_d,
        dq_star_[c].mx + rhs.mx * inv_d,
        dq_star_[c].my + rhs.my * inv_d,
        dq_star_[c].mz + rhs.mz * inv_d,
        dq_star_[c].energy + rhs.energy * inv_d,
    };
  }

  candidate_.resize(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    candidate_[c].rho = states[c].rho + dq_[c].mass;
    candidate_[c].rho_u = states[c].rho_u + dq_[c].mx;
    candidate_[c].rho_v = states[c].rho_v + dq_[c].my;
    candidate_[c].rho_w = states[c].rho_w + dq_[c].mz;
    candidate_[c].rho_E = states[c].rho_E + dq_[c].energy;
    try {
      (void)gas.to_primitive(candidate_[c], static_cast<long long>(c));
    } catch (const SolverError& e) {
      status.aborted = true;
      status.abort_cell = static_cast<long long>(c);
      status.abort_detail = std::string("LU-SGS update invalid state: ") + e.what();
      return status;
    }
  }

  states.swap(candidate_);
  return status;
}

}  // namespace rans
