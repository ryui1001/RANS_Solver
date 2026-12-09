// ============================================================================
// ① 役割 (Role):
//    最小二乗勾配ステンシル（幾何）の共通構築。MUSCL 制限関数用と粘性項用で
//    重複していた隣接列挙・オフセット・対称 3x3 擬似逆の 1 実装化。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::sym3_pseudoinverse(): Jacobi 回転による対称擬似逆（旧 jacobi_sym3_pinv
//      / reconstructor 内 sym3_pseudoinverse と演算順序まで同一の転載）
//    - rans::build_ls_stencils(): d = (x_face - x_cell) + (x_other - x_other_face)
//      を内面→周期面順に列挙し、ATA = Σ d⊗d の擬似逆と rank をセル別に保存
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §7.1
//    - docs/superpowers/plans/2026-11-19-s5-performance.md Task 5
//    - 立石敦 博士論文 (2015) 第4章 §4.1.3
// ============================================================================
#include "rans/grad/ls_stencil.hpp"

#include <cmath>

namespace rans {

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

std::vector<LsStencil> build_ls_stencils(const Mesh& mesh) {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  std::vector<LsStencil> out(nc);

  auto add_edge = [&](long long c, long long other, long long face_c, long long face_o) {
    std::array<double, 3> d{};
    for (int k = 0; k < 3; ++k) {
      const std::size_t ic = 3 * static_cast<std::size_t>(c) + static_cast<std::size_t>(k);
      const std::size_t io = 3 * static_cast<std::size_t>(other) + static_cast<std::size_t>(k);
      d[static_cast<std::size_t>(k)] =
          (mesh.faces[static_cast<std::size_t>(face_c)].centroid[k] - mesh.cell_centroid[ic]) +
          (mesh.cell_centroid[io] - mesh.faces[static_cast<std::size_t>(face_o)].centroid[k]);
    }
    out[static_cast<std::size_t>(c)].neighbours.push_back(other);
    out[static_cast<std::size_t>(c)].offsets.push_back(d);
  };

  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    add_edge(f.owner, f.neighbour, fi, fi);
    add_edge(f.neighbour, f.owner, fi, fi);
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    if (pp.cell_a == pp.cell_b) continue;  // 同一セルの周期ペアは自己隣接なので除外
    add_edge(pp.cell_a, pp.cell_b, pp.face_a, pp.face_b);
    add_edge(pp.cell_b, pp.cell_a, pp.face_b, pp.face_a);
  }

  for (std::size_t c = 0; c < nc; ++c) {
    LsStencil& st = out[c];
    double ata[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    for (const auto& d : st.offsets) {
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          ata[i][j] += d[static_cast<std::size_t>(i)] * d[static_cast<std::size_t>(j)];
    }
    double inv[3][3];
    st.rank = sym3_pseudoinverse(ata, inv);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) st.inv[static_cast<std::size_t>(3 * i + j)] = inv[i][j];
  }
  return out;
}

LsStencilCsr build_ls_stencils_csr(const Mesh& mesh) {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  LsStencilCsr csr;
  csr.row_ptr.assign(nc + 1, 0);

  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    ++csr.row_ptr[static_cast<std::size_t>(f.owner) + 1];
    ++csr.row_ptr[static_cast<std::size_t>(f.neighbour) + 1];
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    if (pp.cell_a == pp.cell_b) continue;
    ++csr.row_ptr[static_cast<std::size_t>(pp.cell_a) + 1];
    ++csr.row_ptr[static_cast<std::size_t>(pp.cell_b) + 1];
  }
  for (std::size_t c = 0; c < nc; ++c) csr.row_ptr[c + 1] += csr.row_ptr[c];

  const std::size_t nnz = csr.row_ptr[nc];
  csr.neighbours.resize(nnz);
  csr.dx.resize(3 * nnz);
  std::vector<std::size_t> cursor(csr.row_ptr.begin(), csr.row_ptr.begin() + nc);

  auto add_edge = [&](long long c, long long other, long long face_c, long long face_o) {
    const std::size_t pos = cursor[static_cast<std::size_t>(c)]++;
    csr.neighbours[pos] = other;
    for (int k = 0; k < 3; ++k) {
      const std::size_t ic = 3 * static_cast<std::size_t>(c) + static_cast<std::size_t>(k);
      const std::size_t io = 3 * static_cast<std::size_t>(other) + static_cast<std::size_t>(k);
      csr.dx[3 * pos + static_cast<std::size_t>(k)] =
          (mesh.faces[static_cast<std::size_t>(face_c)].centroid[k] - mesh.cell_centroid[ic]) +
          (mesh.cell_centroid[io] - mesh.faces[static_cast<std::size_t>(face_o)].centroid[k]);
    }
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

  csr.wdx.resize(3 * nnz);
  csr.inv.resize(9 * nc);
  csr.rank.resize(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    const std::size_t b = csr.row_ptr[c];
    const std::size_t e = csr.row_ptr[c + 1];
    double ata[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    for (std::size_t p = b; p < e; ++p) {
      const double* d = &csr.dx[3 * p];
      const double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
      const double w2 = (r2 > 1e-300) ? (1.0 / r2) : 0.0;
      csr.wdx[3 * p + 0] = w2 * d[0];
      csr.wdx[3 * p + 1] = w2 * d[1];
      csr.wdx[3 * p + 2] = w2 * d[2];
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) ata[i][j] += w2 * d[i] * d[j];
    }
    double inv[3][3];
    csr.rank[c] = sym3_pseudoinverse(ata, inv);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        csr.inv[9 * c + static_cast<std::size_t>(3 * i + j)] = inv[i][j];
  }
  return csr;
}

}  // namespace rans
