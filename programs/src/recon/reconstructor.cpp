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

#include <atomic>
#include <cmath>
#include <exception>

#include "rans/core/parallel_for.hpp"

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

long long pick_aligned_cell(const MeshTopology& topo, const Mesh& mesh,
                            long long cell, long long excl_face, long long excl_other,
                            const double target[3]) {
  long long best = -1;
  double best_dot = -1e300;
  const std::size_t uc = static_cast<std::size_t>(cell);
  for (std::size_t p = topo.cell_face_ptr[uc]; p < topo.cell_face_ptr[uc + 1]; ++p) {
    const CellFaceEdge& e = topo.cell_face_edges[p];
    if (e.other < 0 || e.face == excl_face || e.other == excl_other) continue;
    const FaceGeom& g = mesh.faces[static_cast<std::size_t>(e.face)];
    const double d = e.sign * (g.normal[0] * target[0] + g.normal[1] * target[1] + g.normal[2] * target[2]);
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
  // 出力は面別に一意 → 並列化してもスレッド数非依存・ビット一致。
  parallel_for(0, mesh.n_interior_faces, [&](long long fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    qL_out[idx] = states[static_cast<std::size_t>(f.owner)];
    qR_out[idx] = states[static_cast<std::size_t>(f.neighbour)];
    wL_out[idx] = prim[static_cast<std::size_t>(f.owner)];
    wR_out[idx] = prim[static_cast<std::size_t>(f.neighbour)];
  });
  parallel_for(0, static_cast<long long>(mesh.periodic_pairs.size()), [&](long long pi) {
    const PeriodicPair& pp = mesh.periodic_pairs[static_cast<std::size_t>(pi)];
    const std::size_t ia = static_cast<std::size_t>(pp.face_a);
    qL_out[ia] = states[static_cast<std::size_t>(pp.cell_a)];
    wL_out[ia] = prim[static_cast<std::size_t>(pp.cell_a)];
    if (!pp.is_rotational) {
      qR_out[ia] = states[static_cast<std::size_t>(pp.cell_b)];
      wR_out[ia] = prim[static_cast<std::size_t>(pp.cell_b)];
    } else {
      Primitive wb = prim[static_cast<std::size_t>(pp.cell_b)];
      const double vin[3] = {wb.u, wb.v, wb.w};
      double vrot[3];
      pp.rotate_b_to_a(vin, vrot);
      wb.u = vrot[0];
      wb.v = vrot[1];
      wb.w = vrot[2];
      wR_out[ia] = wb;
      Conservative qb = states[static_cast<std::size_t>(pp.cell_b)];
      qb.rho_u = qb.rho * vrot[0];
      qb.rho_v = qb.rho * vrot[1];
      qb.rho_w = qb.rho * vrot[2];
      qR_out[ia] = qb;
    }
  });
}

void Upwind4Reconstructor::ensure_cache(const Mesh& mesh) {
  if (cached_mesh_ == &mesh && cached_cells_ == mesh.n_cells &&
      cached_int_faces_ == mesh.n_interior_faces) return;
  const MeshTopology& topo = mesh.topology();

  auto make_st = [&](long long a, long long b, long long excl_face, const double n[3]) {
    FaceStencil st;
    const double neg[3] = {-n[0], -n[1], -n[2]};
    st.o1 = pick_aligned_cell(topo, mesh, a, excl_face, -1, neg);
    if (st.o1 >= 0) st.o2 = pick_aligned_cell(topo, mesh, st.o1, -1, a, neg);
    st.n1 = pick_aligned_cell(topo, mesh, b, excl_face, -1, n);
    if (st.n1 >= 0) st.n2 = pick_aligned_cell(topo, mesh, st.n1, -1, b, n);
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
  // fail-fast（設計 §7.2 案 A）: 等間隔 4 点 Lagrange 重みは非構造配置では成立しない。
  // 入口 1 回のガードで全経路・全ドライバに同じ保証を与える（ループ内分岐は作らない）。
  if (!mesh.topology().is_cartesian_regular) {
    throw SolverError(ErrCode::InvalidParameter,
                      "Upwind4 requires a Cartesian-regular mesh (4th-order Lagrange weights assume "
                      "axis-aligned layout)",
                      "Upwind4Reconstructor");
  }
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

  // 面別の出力のみ書く → 並列可。finish_and_check の例外は退避してループ後に再送出。
  std::atomic_flag failed = ATOMIC_FLAG_INIT;
  std::exception_ptr eptr;
  parallel_for(0, mesh.n_interior_faces, [&](long long fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    try {
      eval_pair(f.owner, f.neighbour, stencils_[idx], qL_out[idx], qR_out[idx],
                wL_out[idx], wR_out[idx]);
    } catch (...) {
      if (!failed.test_and_set()) eptr = std::current_exception();
    }
  });
  if (eptr) std::rethrow_exception(eptr);
  // 周期ペアごとに face インデックスは互いに素（周期ペア p の face_a/face_b は
  // 他のペアと共有されない）→ 並列化可。finish_and_check の例外は退避して再送出。
  {
    std::atomic_flag failed = ATOMIC_FLAG_INIT;
    std::exception_ptr eptr;
    parallel_for(0, static_cast<long long>(mesh.periodic_pairs.size()), [&](long long pi) {
      const PeriodicPair& pp = mesh.periodic_pairs[static_cast<std::size_t>(pi)];
      const std::size_t ia = static_cast<std::size_t>(pp.face_a);
      try {
        eval_pair(pp.cell_a, pp.cell_b, periodic_stencils_[static_cast<std::size_t>(pi)],
                  qL_out[ia], qR_out[ia], wL_out[ia], wR_out[ia]);
      } catch (...) {
        if (!failed.test_and_set()) eptr = std::current_exception();
      }
    });
    if (eptr) std::rethrow_exception(eptr);
  }
}

MusclReconstructor::MusclReconstructor(std::unique_ptr<SlopeLimiter> limiter,
                                       double kappa, bool upwind_bound,
                                       bool boundary_grad_extrap)
    : limiter_(std::move(limiter)),
      kappa_(kappa),
      upwind_bound_(upwind_bound),
      boundary_grad_extrap_(boundary_grad_extrap) {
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
  // 幾何ステンシル・擬似逆は共通部品 build_ls_stencils_csr に統一（平坦 CSR 配列）。
  grad_stencils_ = build_ls_stencils_csr(mesh);
  bnd_grad_corrs_.clear();
  if (boundary_grad_extrap_) {
    const MeshTopology& topo = mesh.topology();
    for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(mesh.faces.size()); ++fi) {
      if (topo.is_periodic_face[static_cast<std::size_t>(fi)]) continue;
      const FaceGeom& bf = mesh.faces[static_cast<std::size_t>(fi)];
      const double neg_n[3] = {-bf.normal[0], -bf.normal[1], -bf.normal[2]};
      const long long c1 = pick_aligned_cell(topo, mesh, bf.owner, -1, -1, neg_n);
      if (c1 < 0) continue;
      const long long c2 = pick_aligned_cell(topo, mesh, c1, -1, bf.owner, neg_n);
      if (c2 < 0) continue;
      const std::size_t i0 = 3 * static_cast<std::size_t>(bf.owner);
      const std::size_t i1 = 3 * static_cast<std::size_t>(c1);
      const std::size_t i2 = 3 * static_cast<std::size_t>(c2);
      const double d01 = std::fabs((mesh.cell_centroid[i0 + 0] - mesh.cell_centroid[i1 + 0]) * bf.normal[0] +
                                   (mesh.cell_centroid[i0 + 1] - mesh.cell_centroid[i1 + 1]) * bf.normal[1] +
                                   (mesh.cell_centroid[i0 + 2] - mesh.cell_centroid[i1 + 2]) * bf.normal[2]);
      const double d12 = std::fabs((mesh.cell_centroid[i1 + 0] - mesh.cell_centroid[i2 + 0]) * bf.normal[0] +
                                   (mesh.cell_centroid[i1 + 1] - mesh.cell_centroid[i2 + 1]) * bf.normal[1] +
                                   (mesh.cell_centroid[i1 + 2] - mesh.cell_centroid[i2 + 2]) * bf.normal[2]);
      if (d12 > 1e-30) {
        BndGradCorr corr;
        corr.own = bf.owner;
        corr.c1 = c1;
        corr.c2 = c2;
        corr.n[0] = bf.normal[0];
        corr.n[1] = bf.normal[1];
        corr.n[2] = bf.normal[2];
        corr.t = d01 / d12;
        bnd_grad_corrs_.push_back(corr);
      }
    }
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
  // resize: ランク<=0 のセルは 0.0 を明示的に書く（ゼロ埋めの余分な走査を省く）
  cell_grad_.resize(15 * nc);
  // phi_ は limiter が全セルに書く（NoLimiter は fill・Venkatakrishnan/VanAlbada は
  // 初期化+最終ループで全セル書き込み）ので resize で足りる。
  phi_.resize(5 * nc);

  // セル別の出力（cell_grad_[15c..15c+14]）が一意 → 並列化してもビット一致。
  parallel_for(0, nc, [&](std::size_t c) {
    if (grad_stencils_.rank[c] <= 0) {
      for (int m = 0; m < 5; ++m) {
        for (int i = 0; i < 3; ++i) {
          cell_grad_[15 * c + 3 * static_cast<std::size_t>(m) + static_cast<std::size_t>(i)] = 0.0;
        }
      }
      return;
    }
    const Primitive& qc = prim[c];
    const std::size_t pb = grad_stencils_.row_ptr[c];
    const std::size_t pe = grad_stencils_.row_ptr[c + 1];
    double b[3][5] = {{0, 0, 0, 0, 0}, {0, 0, 0, 0, 0}, {0, 0, 0, 0, 0}};
    for (std::size_t p = pb; p < pe; ++p) {
      const Primitive& qn = prim[static_cast<std::size_t>(grad_stencils_.neighbours[p])];
      double un = qn.u, vn = qn.v, wn = qn.w;
      const int rid = grad_stencils_.rot_id[p];
      if (rid > 0) {
        const double* M = &grad_stencils_.rot_mats[9 * static_cast<std::size_t>(rid)];
        un = M[0] * qn.u + M[1] * qn.v + M[2] * qn.w;
        vn = M[3] * qn.u + M[4] * qn.v + M[5] * qn.w;
        wn = M[6] * qn.u + M[7] * qn.v + M[8] * qn.w;
      }
      const double dq[5] = {qn.rho - qc.rho, un - qc.u, vn - qc.v, wn - qc.w, qn.p - qc.p};
      const double* d = &grad_stencils_.wdx[3 * p];
      for (int i = 0; i < 3; ++i)
        for (int m = 0; m < 5; ++m) b[i][m] += d[i] * dq[m];
    }
    const double* inv = &grad_stencils_.inv[9 * c];
    for (int m = 0; m < 5; ++m) {
      for (int i = 0; i < 3; ++i) {
        cell_grad_[15 * c + 3 * static_cast<std::size_t>(m) + static_cast<std::size_t>(i)] =
            inv[3 * i + 0] * b[0][m] +
            inv[3 * i + 1] * b[1][m] +
            inv[3 * i + 2] * b[2][m];
      }
    }
  });

  if (boundary_grad_extrap_ && !bnd_grad_corrs_.empty()) {
    std::vector<double> gn_new_buf(5 * bnd_grad_corrs_.size(), 0.0);
    for (std::size_t k = 0; k < bnd_grad_corrs_.size(); ++k) {
      const BndGradCorr& corr = bnd_grad_corrs_[k];
      const std::size_t i1 = 15 * static_cast<std::size_t>(corr.c1);
      const std::size_t i2 = 15 * static_cast<std::size_t>(corr.c2);
      for (int m = 0; m < 5; ++m) {
        const std::size_t mo = 3 * static_cast<std::size_t>(m);
        const double gn1 = cell_grad_[i1 + mo + 0] * corr.n[0] +
                           cell_grad_[i1 + mo + 1] * corr.n[1] +
                           cell_grad_[i1 + mo + 2] * corr.n[2];
        const double gn2 = cell_grad_[i2 + mo + 0] * corr.n[0] +
                           cell_grad_[i2 + mo + 1] * corr.n[1] +
                           cell_grad_[i2 + mo + 2] * corr.n[2];
        gn_new_buf[5 * k + static_cast<std::size_t>(m)] = gn1 + corr.t * (gn1 - gn2);
      }
    }
    for (std::size_t k = 0; k < bnd_grad_corrs_.size(); ++k) {
      const BndGradCorr& corr = bnd_grad_corrs_[k];
      const std::size_t i0 = 15 * static_cast<std::size_t>(corr.own);
      for (int m = 0; m < 5; ++m) {
        const std::size_t mo = 3 * static_cast<std::size_t>(m);
        const double gn0 = cell_grad_[i0 + mo + 0] * corr.n[0] +
                           cell_grad_[i0 + mo + 1] * corr.n[1] +
                           cell_grad_[i0 + mo + 2] * corr.n[2];
        const double dgn = gn_new_buf[5 * k + static_cast<std::size_t>(m)] - gn0;
        cell_grad_[i0 + mo + 0] += dgn * corr.n[0];
        cell_grad_[i0 + mo + 1] += dgn * corr.n[1];
        cell_grad_[i0 + mo + 2] += dgn * corr.n[2];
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

  // 面別の出力のみ書く → 並列可。extrap 内の finish_and_check（非物理状態で
  // NonPositiveState）は exception_ptr に退避してループ後に再送出する。
  std::atomic_flag failed = ATOMIC_FLAG_INIT;
  std::exception_ptr eptr;
  parallel_for(0, mesh.n_interior_faces, [&](long long fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& f = mesh.faces[idx];
    try {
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
    } catch (...) {
      if (!failed.test_and_set()) eptr = std::current_exception();
    }
  });
  if (eptr) std::rethrow_exception(eptr);

  // 周期ペアの face_a 側外挿（ペアごとに face インデックスは互いに素 → 並列化可・値同一）。
  {
    std::atomic_flag failed_p = ATOMIC_FLAG_INIT;
    std::exception_ptr eptr_p;
    parallel_for(0, static_cast<long long>(mesh.periodic_pairs.size()), [&](long long pi) {
      const PeriodicPair& pp = mesh.periodic_pairs[static_cast<std::size_t>(pi)];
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
      try {
        Primitive wL, wR;
        if (!pp.is_rotational) {
          wL = extrap(pp.cell_a, prim[ir], rL);
          wR = extrap(pp.cell_b, prim[il], rR);
        } else {
          Primitive pb_a = prim[ir];
          {
            const double vin[3] = {pb_a.u, pb_a.v, pb_a.w};
            double vrot[3];
            pp.rotate_b_to_a(vin, vrot);
            pb_a.u = vrot[0]; pb_a.v = vrot[1]; pb_a.w = vrot[2];
          }
          Primitive pa_b = prim[il];
          {
            const double vin[3] = {pa_b.u, pa_b.v, pa_b.w};
            double vrot[3];
            pp.rotate_a_to_b(vin, vrot);
            pa_b.u = vrot[0]; pa_b.v = vrot[1]; pa_b.w = vrot[2];
          }
          wL = extrap(pp.cell_a, pb_a, rL);
          wR = extrap(pp.cell_b, pa_b, rR);
          {
            const double vin[3] = {wR.u, wR.v, wR.w};
            double vrot[3];
            pp.rotate_b_to_a(vin, vrot);
            wR.u = vrot[0]; wR.v = vrot[1]; wR.w = vrot[2];
          }
        }
        wL_out[ia] = wL;
        wR_out[ia] = wR;
        qL_out[ia] = gas.to_conservative(wL);
        qR_out[ia] = gas.to_conservative(wR);
      } catch (...) {
        if (!failed_p.test_and_set()) eptr_p = std::current_exception();
      }
    });
    if (eptr_p) std::rethrow_exception(eptr_p);
  }
}

}  // namespace rans
