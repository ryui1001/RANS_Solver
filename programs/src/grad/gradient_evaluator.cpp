// ============================================================================
// ① 役割 (Role):
//    最小二乗セル勾配（周期境界オフセット対応・3x3 対称擬似逆行列）のセル一括実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - LeastSquaresGradient::LeastSquaresGradient(): 幾何オフセットと擬似逆行列の前計算
//    - LeastSquaresGradient::compute_gradients(): ∇u, ∇v, ∇w, ∇T の一括評価
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.3
// ============================================================================
#include "rans/grad/gradient_evaluator.hpp"

#include <cmath>

namespace rans {
namespace {

int jacobi_sym3_pinv(const double a[3][3], double inv[3][3]) {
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
    const double t = (theta >= 0.0 ? 1.0 : -1.0) /
                     (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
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

}  // namespace

LeastSquaresGradient::LeastSquaresGradient(const Mesh& mesh) : n_cells_(mesh.n_cells) {
  mesh.validate();
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  stencils_.resize(nc);

  auto add_edge = [&](long long c, long long other, long long face_c, long long face_o) {
    std::array<double, 3> d{};
    for (int k = 0; k < 3; ++k) {
      const std::size_t ic = 3 * static_cast<std::size_t>(c) + static_cast<std::size_t>(k);
      const std::size_t io = 3 * static_cast<std::size_t>(other) + static_cast<std::size_t>(k);
      d[static_cast<std::size_t>(k)] =
          (mesh.faces[static_cast<std::size_t>(face_c)].centroid[k] - mesh.cell_centroid[ic]) +
          (mesh.cell_centroid[io] - mesh.faces[static_cast<std::size_t>(face_o)].centroid[k]);
    }
    stencils_[static_cast<std::size_t>(c)].neighbours.push_back(other);
    stencils_[static_cast<std::size_t>(c)].offsets.push_back(d);
  };

  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    add_edge(f.owner, f.neighbour, fi, fi);
    add_edge(f.neighbour, f.owner, fi, fi);
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    if (pp.cell_a == pp.cell_b) continue;
    add_edge(pp.cell_a, pp.cell_b, pp.face_a, pp.face_b);
    add_edge(pp.cell_b, pp.cell_a, pp.face_b, pp.face_a);
  }

  for (std::size_t c = 0; c < nc; ++c) {
    Stencil& st = stencils_[c];
    double ata[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    for (const auto& d : st.offsets) {
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          ata[i][j] += d[static_cast<std::size_t>(i)] * d[static_cast<std::size_t>(j)];
    }
    double inv[3][3];
    st.rank = jacobi_sym3_pinv(ata, inv);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) st.inv[static_cast<std::size_t>(3 * i + j)] = inv[i][j];
  }
}

void LeastSquaresGradient::compute_gradients(const Mesh& mesh, std::span<const Primitive> prim,
                                             std::vector<double>& grad_u,
                                             std::vector<double>& grad_v,
                                             std::vector<double>& grad_w,
                                             std::vector<double>& grad_T) const {
  if (mesh.n_cells != n_cells_ || static_cast<long long>(prim.size()) != n_cells_) {
    throw SolverError(ErrCode::CountMismatch, "LeastSquaresGradient mesh/state size mismatch");
  }
  const std::size_t nc = static_cast<std::size_t>(n_cells_);
  grad_u.assign(3 * nc, 0.0);
  grad_v.assign(3 * nc, 0.0);
  grad_w.assign(3 * nc, 0.0);
  grad_T.assign(3 * nc, 0.0);

  for (std::size_t c = 0; c < nc; ++c) {
    const Stencil& st = stencils_[c];
    if (st.rank <= 0) continue;
    const Primitive& qc = prim[c];
    double b[3][4] = {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}};
    for (std::size_t k = 0; k < st.neighbours.size(); ++k) {
      const Primitive& qn = prim[static_cast<std::size_t>(st.neighbours[k])];
      const double dq[4] = {qn.u - qc.u, qn.v - qc.v, qn.w - qc.w, qn.T - qc.T};
      const auto& d = st.offsets[k];
      for (int i = 0; i < 3; ++i)
        for (int m = 0; m < 4; ++m) b[i][m] += d[static_cast<std::size_t>(i)] * dq[m];
    }
    double* dst[4] = {&grad_u[3 * c], &grad_v[3 * c], &grad_w[3 * c], &grad_T[3 * c]};
    for (int m = 0; m < 4; ++m) {
      for (int i = 0; i < 3; ++i) {
        dst[m][i] = st.inv[static_cast<std::size_t>(3 * i + 0)] * b[0][m] +
                    st.inv[static_cast<std::size_t>(3 * i + 1)] * b[1][m] +
                    st.inv[static_cast<std::size_t>(3 * i + 2)] * b[2][m];
      }
    }
  }
}

}  // namespace rans
