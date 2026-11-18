// ============================================================================
// ① 役割 (Role):
//    FirstOrder, Upwind4, 一般化 κ-MUSCL 面状態再構成（最小二乗勾配・接触センサ含む）の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - FirstOrderReconstructor::reconstruct_faces()
//    - Upwind4Reconstructor::reconstruct_faces()
//    - MusclReconstructor::reconstruct_faces():
//      q_{f,L} = q_L + φ_L [ (1 - κ)(∇q)_L·r_L + (κ/2)(q_R - q_L) ]
//      q_{f,R} = q_R + φ_R [ (1 - κ)(∇q)_R·r_R + (κ/2)(q_L - q_R) ]
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2 (van Leer / Blazek 一般化 κ-スキーム)
// ============================================================================
#include "rans/recon/reconstructor.hpp"

#include <cmath>

namespace rans {
namespace {

constexpr double kContactDensityJump = 0.02;
constexpr double kContactPressureRatio = 0.25;

inline bool is_contact_face(const Primitive& a, const Primitive& b) {
  const double drho = std::fabs(b.rho - a.rho) / std::fmax(a.rho, b.rho);
  const double dp = std::fabs(b.p - a.p) / std::fmax(a.p, b.p);
  return drho > kContactDensityJump && dp < kContactPressureRatio * drho;
}

inline void finish_and_check(Primitive& w, const IdealGas& gas, const char* side) {
  if (!std::isfinite(w.rho) || !std::isfinite(w.u) || !std::isfinite(w.v) ||
      !std::isfinite(w.w) || !std::isfinite(w.p) || !(w.rho > 0.0) || !(w.p > 0.0)) {
    throw SolverError(ErrCode::NonPositiveState,
                      "reconstructed face state is inadmissible (no clipping applied)",
                      side);
  }
  w.T = w.p / (w.rho * gas.R());
  w.a = std::sqrt(gas.gamma() * w.p / w.rho);
}

int sym3_pseudoinverse(const double a[3][3], double inv[3][3]) {
  double m[3][3];
  double v[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) m[i][j] = a[i][j];
  for (int sweep = 0; sweep < 24; ++sweep) {
    int p = 0, q = 1;
    double best = std::fabs(m[0][1]);
    for (int i = 0; i < 3; ++i)
      for (int j = i + 1; j < 3; ++j)
        if (std::fabs(m[i][j]) > best) { best = std::fabs(m[i][j]); p = i; q = j; }
    if (best == 0.0) break;
    const double apq = m[p][q];
    const double theta = (m[q][q] - m[p][p]) / (2.0 * apq);
    const double t = (theta >= 0.0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
    const double c = 1.0 / std::sqrt(t * t + 1.0);
    const double s = t * c;
    for (int k = 0; k < 3; ++k) {
      if (k == p || k == q) continue;
      const double mkp = m[k][p], mkq = m[k][q];
      m[k][p] = m[p][k] = c * mkp - s * mkq;
      m[k][q] = m[q][k] = s * mkp + c * mkq;
    }
    const double app = m[p][p], aqq = m[q][q];
    m[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
    m[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
    m[p][q] = m[q][p] = 0.0;
    for (int k = 0; k < 3; ++k) {
      const double vkp = v[k][p], vkq = v[k][q];
      v[k][p] = c * vkp - s * vkq;
      v[k][q] = s * vkp + c * vkq;
    }
  }
  double max_ev = 0.0;
  for (int k = 0; k < 3; ++k) max_ev = std::fmax(max_ev, std::fabs(m[k][k]));
  const double tol = 1e-12 * max_ev;
  int rank = 0;
  double keep[3] = {0.0, 0.0, 0.0};
  for (int k = 0; k < 3; ++k) {
    if (m[k][k] > tol) { keep[k] = 1.0 / m[k][k]; ++rank; }
  }
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      double x = 0.0;
      for (int k = 0; k < 3; ++k) x += v[i][k] * keep[k] * v[j][k];
      inv[i][j] = x;
    }
  return rank;
}

struct AdjEntry { long long face, other, other_face; };

std::vector<std::vector<AdjEntry>> build_cell_adj(const Mesh& mesh) {
  std::vector<std::vector<AdjEntry>> adj(static_cast<std::size_t>(mesh.n_cells));
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    adj[static_cast<std::size_t>(f.owner)].push_back({fi, f.neighbour, fi});
    adj[static_cast<std::size_t>(f.neighbour)].push_back({fi, f.owner, fi});
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    adj[static_cast<std::size_t>(pp.cell_a)].push_back({pp.face_a, pp.cell_b, pp.face_b});
    adj[static_cast<std::size_t>(pp.cell_b)].push_back({pp.face_b, pp.cell_a, pp.face_a});
  }
  return adj;
}

long long pick_aligned_cell(const std::vector<AdjEntry>& list, const Mesh& mesh,
                            long long cell, long long excl_face, long long excl_other,
                            const double target[3]) {
  long long best = -1;
  double best_dot = -1e300;
  for (const AdjEntry& e : list) {
    if (e.face == excl_face || e.other == excl_other) continue;
    const FaceGeom& g = mesh.faces[static_cast<std::size_t>(e.face)];
    const double sgn = (g.owner == cell) ? 1.0 : -1.0;
    const double d = sgn * (g.normal[0] * target[0] + g.normal[1] * target[1] + g.normal[2] * target[2]);
    if (d > best_dot) { best_dot = d; best = e.other; }
  }
  return (best_dot > 0.5) ? best : -1;
}

}  // namespace

void FirstOrderReconstructor::reconstruct_faces(const Mesh& mesh, const IdealGas& gas,
                                                const StateField& states,
                                                std::span<const Primitive> prim,
                                                std::vector<Conservative>& qL_out,
                                                std::vector<Conservative>& qR_out,
                                                std::vector<Primitive>& wL_out,
                                                std::vector<Primitive>& wR_out) {
  if (static_cast<long long>(states.size()) != mesh.n_cells) {
    throw SolverError(ErrCode::CountMismatch, "state count mismatch in FirstOrderReconstructor");
  }
  if (static_cast<long long>(prim.size()) != mesh.n_cells) {
    throw SolverError(ErrCode::CountMismatch, "primitive count mismatch in FirstOrderReconstructor");
  }
  (void)gas;
  qL_out.resize(mesh.faces.size());
  qR_out.resize(mesh.faces.size());
  wL_out.resize(mesh.faces.size());
  wR_out.resize(mesh.faces.size());

  // 1 次風上は面状態 = 隣接セル値そのもの。prim は to_primitive_batch の出力なので
  // 流束側が従来自前で計算していた to_primitive(states[owner]) とビット一致する。
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    qL_out[idx] = states[static_cast<std::size_t>(f.owner)];
    qR_out[idx] = states[static_cast<std::size_t>(f.neighbour)];
    wL_out[idx] = prim[static_cast<std::size_t>(f.owner)];
    wR_out[idx] = prim[static_cast<std::size_t>(f.neighbour)];
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    const std::size_t ia = static_cast<std::size_t>(pp.face_a);
    qL_out[ia] = states[static_cast<std::size_t>(pp.cell_a)];
    qR_out[ia] = states[static_cast<std::size_t>(pp.cell_b)];
    wL_out[ia] = prim[static_cast<std::size_t>(pp.cell_a)];
    wR_out[ia] = prim[static_cast<std::size_t>(pp.cell_b)];
  }
}

void Upwind4Reconstructor::ensure_cache(const Mesh& mesh) {
  if (cached_mesh_ == &mesh && cached_cells_ == mesh.n_cells &&
      cached_int_faces_ == mesh.n_interior_faces) return;
  const auto adj = build_cell_adj(mesh);

  auto make_st = [&](long long a, long long b, long long excl_face, const double n[3]) {
    FaceStencil st;
    const double neg[3] = {-n[0], -n[1], -n[2]};
    st.o1 = pick_aligned_cell(adj[static_cast<std::size_t>(a)], mesh, a, excl_face, -1, neg);
    if (st.o1 >= 0) st.o2 = pick_aligned_cell(adj[static_cast<std::size_t>(st.o1)], mesh, st.o1, -1, a, neg);
    st.n1 = pick_aligned_cell(adj[static_cast<std::size_t>(b)], mesh, b, excl_face, -1, n);
    if (st.n1 >= 0) st.n2 = pick_aligned_cell(adj[static_cast<std::size_t>(st.n1)], mesh, st.n1, -1, b, n);
    return st;
  };

  stencils_.resize(static_cast<std::size_t>(mesh.n_interior_faces));
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    stencils_[static_cast<std::size_t>(fi)] = make_st(f.owner, f.neighbour, fi, f.normal);
  }
  periodic_stencils_.resize(mesh.periodic_pairs.size());
  for (std::size_t pi = 0; pi < mesh.periodic_pairs.size(); ++pi) {
    const PeriodicPair& pp = mesh.periodic_pairs[pi];
    const FaceGeom& fa = mesh.faces[static_cast<std::size_t>(pp.face_a)];
    periodic_stencils_[pi] = make_st(pp.cell_a, pp.cell_b, -1, fa.normal);
  }
  cached_mesh_ = &mesh;
  cached_cells_ = mesh.n_cells;
  cached_int_faces_ = mesh.n_interior_faces;
}

void Upwind4Reconstructor::reconstruct_faces(const Mesh& mesh, const IdealGas& gas,
                                             const StateField& states,
                                             std::span<const Primitive> prim,
                                             std::vector<Conservative>& qL_out,
                                             std::vector<Conservative>& qR_out,
                                             std::vector<Primitive>& wL_out,
                                             std::vector<Primitive>& wR_out) {
  if (static_cast<long long>(states.size()) != mesh.n_cells) {
    throw SolverError(ErrCode::CountMismatch, "state count mismatch in Upwind4Reconstructor");
  }
  if (static_cast<long long>(prim.size()) != mesh.n_cells) {
    throw SolverError(ErrCode::CountMismatch, "primitive count mismatch in Upwind4Reconstructor");
  }
  ensure_cache(mesh);
  qL_out.resize(mesh.faces.size());
  qR_out.resize(mesh.faces.size());
  wL_out.resize(mesh.faces.size());
  wR_out.resize(mesh.faces.size());

  auto eval_pair = [&](long long a, long long b, const FaceStencil& st,
                       Conservative& qL, Conservative& qR,
                       Primitive& wL, Primitive& wR) {
    const Primitive& q0 = prim[static_cast<std::size_t>(a)];
    const Primitive& qp0 = prim[static_cast<std::size_t>(b)];
    if (is_contact_face(q0, qp0)) {
      qL = states[static_cast<std::size_t>(a)];
      qR = states[static_cast<std::size_t>(b)];
      wL = q0;  // セル値のまま（流束側の to_primitive(states[a]) とビット一致）
      wR = qp0;
      return;
    }
    const Primitive& qm1 = (st.o1 >= 0) ? prim[static_cast<std::size_t>(st.o1)] : q0;
    const Primitive& qm2 = (st.o2 >= 0) ? prim[static_cast<std::size_t>(st.o2)] : qm1;
    const Primitive& qp1 = (st.n1 >= 0) ? prim[static_cast<std::size_t>(st.n1)] : qp0;
    const Primitive& qp2 = (st.n2 >= 0) ? prim[static_cast<std::size_t>(st.n2)] : qp1;

    auto pair4 = [](double a0, double am1, double am2, double b0, double b1, double b2,
                    double& lo, double& hi) {
      lo = a0 + (1.0 / 16.0) * (am2 - a0) - (5.0 / 16.0) * (am1 - a0) + (5.0 / 16.0) * (b0 - a0);
      hi = b0 + (5.0 / 16.0) * (a0 - b0) - (5.0 / 16.0) * (b1 - b0) + (1.0 / 16.0) * (b2 - b0);
    };
    pair4(q0.rho, qm1.rho, qm2.rho, qp0.rho, qp1.rho, qp2.rho, wL.rho, wR.rho);
    pair4(q0.u, qm1.u, qm2.u, qp0.u, qp1.u, qp2.u, wL.u, wR.u);
    pair4(q0.v, qm1.v, qm2.v, qp0.v, qp1.v, qp2.v, wL.v, wR.v);
    pair4(q0.w, qm1.w, qm2.w, qp0.w, qp1.w, qp2.w, wL.w, wR.w);
    pair4(q0.p, qm1.p, qm2.p, qp0.p, qp1.p, qp2.p, wL.p, wR.p);
    finish_and_check(wL, gas, "owner");
    finish_and_check(wR, gas, "neighbour");
    qL = gas.to_conservative(wL);
    qR = gas.to_conservative(wR);
  };

  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    eval_pair(f.owner, f.neighbour, stencils_[idx], qL_out[idx], qR_out[idx],
              wL_out[idx], wR_out[idx]);
  }
  for (std::size_t pi = 0; pi < mesh.periodic_pairs.size(); ++pi) {
    const PeriodicPair& pp = mesh.periodic_pairs[pi];
    const std::size_t ia = static_cast<std::size_t>(pp.face_a);
    eval_pair(pp.cell_a, pp.cell_b, periodic_stencils_[pi], qL_out[ia], qR_out[ia],
              wL_out[ia], wR_out[ia]);
  }
}

MusclReconstructor::MusclReconstructor(std::unique_ptr<SlopeLimiter> limiter,
                                       double kappa, bool upwind_bound)
    : limiter_(std::move(limiter)), kappa_(kappa), upwind_bound_(upwind_bound) {
  if (!limiter_) {
    throw SolverError(ErrCode::InvalidParameter, "MusclReconstructor requires a non-null SlopeLimiter");
  }
  if (!std::isfinite(kappa_)) {
    throw SolverError(ErrCode::InvalidParameter, "MusclReconstructor requires finite kappa");
  }
}

void MusclReconstructor::ensure_cache(const Mesh& mesh) {
  if (cached_mesh_ == &mesh && cached_cells_ == mesh.n_cells &&
      cached_int_faces_ == mesh.n_interior_faces) return;
  const auto adj = build_cell_adj(mesh);
  grad_stencils_.resize(static_cast<std::size_t>(mesh.n_cells));

  for (long long c = 0; c < mesh.n_cells; ++c) {
    GradStencil gs;
    double ata[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    for (const AdjEntry& e : adj[static_cast<std::size_t>(c)]) {
      const std::size_t ic = 3 * static_cast<std::size_t>(c);
      const std::size_t io = 3 * static_cast<std::size_t>(e.other);
      const std::size_t fi = 3 * static_cast<std::size_t>(e.face);
      const std::size_t fo = 3 * static_cast<std::size_t>(e.other_face);
      std::array<double, 3> d{};
      for (int k = 0; k < 3; ++k) {
        d[static_cast<std::size_t>(k)] =
            (mesh.faces[static_cast<std::size_t>(e.face)].centroid[k] - mesh.cell_centroid[ic + static_cast<std::size_t>(k)]) +
            (mesh.cell_centroid[io + static_cast<std::size_t>(k)] - mesh.faces[static_cast<std::size_t>(e.other_face)].centroid[k]);
      }
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) ata[i][j] += d[static_cast<std::size_t>(i)] * d[static_cast<std::size_t>(j)];
      gs.cells.push_back(e.other);
      gs.offsets.push_back(d);
      (void)fi;
      (void)fo;
    }
    double inv[3][3];
    gs.rank = sym3_pseudoinverse(ata, inv);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) gs.inv[static_cast<std::size_t>(3 * i + j)] = inv[i][j];
    grad_stencils_[static_cast<std::size_t>(c)] = std::move(gs);
  }
  cached_mesh_ = &mesh;
  cached_cells_ = mesh.n_cells;
  cached_int_faces_ = mesh.n_interior_faces;
}

void MusclReconstructor::reconstruct_faces(const Mesh& mesh, const IdealGas& gas,
                                           const StateField& states,
                                           std::span<const Primitive> prim,
                                           std::vector<Conservative>& qL_out,
                                           std::vector<Conservative>& qR_out,
                                           std::vector<Primitive>& wL_out,
                                           std::vector<Primitive>& wR_out) {
  if (static_cast<long long>(states.size()) != mesh.n_cells) {
    throw SolverError(ErrCode::CountMismatch, "state count mismatch in MusclReconstructor");
  }
  if (static_cast<long long>(prim.size()) != mesh.n_cells) {
    throw SolverError(ErrCode::CountMismatch, "primitive count mismatch in MusclReconstructor");
  }
  ensure_cache(mesh);
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  cell_grad_.assign(15 * nc, 0.0);
  phi_.assign(5 * nc, 1.0);

  for (std::size_t c = 0; c < nc; ++c) {
    const GradStencil& gs = grad_stencils_[c];
    if (gs.rank <= 0) continue;
    const Primitive& qc = prim[c];
    double b[3][5] = {{0, 0, 0, 0, 0}, {0, 0, 0, 0, 0}, {0, 0, 0, 0, 0}};
    for (std::size_t k = 0; k < gs.cells.size(); ++k) {
      if (gs.cells[k] == static_cast<long long>(c)) continue;
      const Primitive& qn = prim[static_cast<std::size_t>(gs.cells[k])];
      const double dq[5] = {qn.rho - qc.rho, qn.u - qc.u, qn.v - qc.v, qn.w - qc.w, qn.p - qc.p};
      const std::array<double, 3>& d = gs.offsets[k];
      for (int i = 0; i < 3; ++i)
        for (int m = 0; m < 5; ++m) b[i][m] += d[static_cast<std::size_t>(i)] * dq[m];
    }
    for (int m = 0; m < 5; ++m) {
      for (int i = 0; i < 3; ++i) {
        cell_grad_[15 * c + 3 * static_cast<std::size_t>(m) + static_cast<std::size_t>(i)] =
            gs.inv[static_cast<std::size_t>(3 * i + 0)] * b[0][m] +
            gs.inv[static_cast<std::size_t>(3 * i + 1)] * b[1][m] +
            gs.inv[static_cast<std::size_t>(3 * i + 2)] * b[2][m];
      }
    }
  }

  limiter_->compute_limiters(mesh, prim, cell_grad_, phi_);
  (void)upwind_bound_;

  qL_out.resize(mesh.faces.size());
  qR_out.resize(mesh.faces.size());
  wL_out.resize(mesh.faces.size());
  wR_out.resize(mesh.faces.size());

  const double one_minus_kappa = 1.0 - kappa_;
  const double half_kappa = 0.5 * kappa_;

  auto extrap = [&](long long cell, const Primitive& q_nb,
                    const double r[3]) -> Primitive {
    const std::size_t ic = static_cast<std::size_t>(cell);
    const Primitive& q = prim[ic];
    auto comp = [&](int m, double qc, double qn) {
      const std::size_t gi = 15 * ic + 3 * static_cast<std::size_t>(m);
      const double grad_dot_r = cell_grad_[gi + 0] * r[0] +
                                cell_grad_[gi + 1] * r[1] +
                                cell_grad_[gi + 2] * r[2];
      const double ph = phi_[5 * ic + static_cast<std::size_t>(m)];
      return qc + ph * (one_minus_kappa * grad_dot_r + half_kappa * (qn - qc));
    };
    Primitive w{};
    w.rho = comp(0, q.rho, q_nb.rho);
    w.u = comp(1, q.u, q_nb.u);
    w.v = comp(2, q.v, q_nb.v);
    w.w = comp(3, q.w, q_nb.w);
    w.p = comp(4, q.p, q_nb.p);
    finish_and_check(w, gas, "muscl");
    return w;
  };

  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    const std::size_t il = static_cast<std::size_t>(f.owner);
    const std::size_t ir = static_cast<std::size_t>(f.neighbour);
    const double* xL = &mesh.cell_centroid[3 * il];
    const double* xR = &mesh.cell_centroid[3 * ir];
    const double rL[3] = {f.centroid[0] - xL[0], f.centroid[1] - xL[1], f.centroid[2] - xL[2]};
    const double rR[3] = {f.centroid[0] - xR[0], f.centroid[1] - xR[1], f.centroid[2] - xR[2]};
    const Primitive wL = extrap(f.owner, prim[ir], rL);
    const Primitive wR = extrap(f.neighbour, prim[il], rR);
    wL_out[idx] = wL;
    wR_out[idx] = wR;
    qL_out[idx] = gas.to_conservative(wL);
    qR_out[idx] = gas.to_conservative(wR);
  }

  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    const std::size_t ia = static_cast<std::size_t>(pp.face_a);
    const std::size_t ib = static_cast<std::size_t>(pp.face_b);
    const std::size_t il = static_cast<std::size_t>(pp.cell_a);
    const std::size_t ir = static_cast<std::size_t>(pp.cell_b);
    const FaceGeom& fa = mesh.faces[ia];
    const FaceGeom& fb = mesh.faces[ib];
    const double* xL = &mesh.cell_centroid[3 * il];
    const double* xR = &mesh.cell_centroid[3 * ir];
    const double rL[3] = {fa.centroid[0] - xL[0], fa.centroid[1] - xL[1], fa.centroid[2] - xL[2]};
    const double rR[3] = {fb.centroid[0] - xR[0], fb.centroid[1] - xR[1], fb.centroid[2] - xR[2]};
    const Primitive wL = extrap(pp.cell_a, prim[ir], rL);
    const Primitive wR = extrap(pp.cell_b, prim[il], rR);
    wL_out[ia] = wL;
    wR_out[ia] = wR;
    qL_out[ia] = gas.to_conservative(wL);
    qR_out[ia] = gas.to_conservative(wR);
  }
}

}  // namespace rans
