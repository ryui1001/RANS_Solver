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

#include <algorithm>
#include <cmath>
#include <vector>

namespace rans {
namespace {

// Column-pivoted Householder QR for weighted m x 3 matrix A (row k = w_k * dx_k).
// Computes direct gradient weights c_{ik} = w_k * (R^{-1} Q^T)_{:,k} without forming A^T A.
// Returns rank in [0, 3], or -1 if a tilted rank-deficient plane requires SVD/Jacobi fallback.
int compute_cell_qr_weights(const double* dx_ptr, const double* w_ptr, std::size_t m,
                            double* weights_out) {
  if (m == 0) return 0;
  std::vector<double> a(m * 3, 0.0);
  for (std::size_t k = 0; k < m; ++k) {
    a[k * 3 + 0] = w_ptr[k] * dx_ptr[3 * k + 0];
    a[k * 3 + 1] = w_ptr[k] * dx_ptr[3 * k + 1];
    a[k * 3 + 2] = w_ptr[k] * dx_ptr[3 * k + 2];
  }

  int perm[3] = {0, 1, 2};
  std::vector<double> v_store(3 * m, 0.0);
  double betas[3] = {0.0, 0.0, 0.0};
  double max_col_norm = 0.0;
  for (int j = 0; j < 3; ++j) {
    double s = 0.0;
    for (std::size_t i = 0; i < m; ++i) s += a[i * 3 + static_cast<std::size_t>(j)] * a[i * 3 + static_cast<std::size_t>(j)];
    max_col_norm = std::fmax(max_col_norm, std::sqrt(s));
  }
  if (!(max_col_norm > 0.0)) return 0;
  const double tol = 1e-12 * max_col_norm;

  int rank = 0;
  const int max_cols = static_cast<int>(std::min<std::size_t>(m, 3));
  for (int j = 0; j < max_cols; ++j) {
    int piv = j;
    double best_norm2 = -1.0;
    for (int col = j; col < 3; ++col) {
      double s = 0.0;
      for (std::size_t i = static_cast<std::size_t>(j); i < m; ++i) {
        const double val = a[i * 3 + static_cast<std::size_t>(col)];
        s += val * val;
      }
      if (s > best_norm2) {
        best_norm2 = s;
        piv = col;
      }
    }
    if (std::sqrt(std::fmax(0.0, best_norm2)) <= tol) break;
    if (piv != j) {
      std::swap(perm[j], perm[piv]);
      for (std::size_t i = 0; i < m; ++i) {
        std::swap(a[i * 3 + static_cast<std::size_t>(j)],
                  a[i * 3 + static_cast<std::size_t>(piv)]);
      }
    }

    const double norm_x = std::sqrt(best_norm2);
    const double x0 = a[static_cast<std::size_t>(j) * 3 + static_cast<std::size_t>(j)];
    const double alpha = (x0 >= 0.0) ? -norm_x : norm_x;
    double* v = &v_store[static_cast<std::size_t>(j) * m];
    double vnorm2 = 0.0;
    for (std::size_t i = static_cast<std::size_t>(j); i < m; ++i) {
      v[i] = a[i * 3 + static_cast<std::size_t>(j)];
      if (i == static_cast<std::size_t>(j)) v[i] -= alpha;
      vnorm2 += v[i] * v[i];
    }
    const double beta = (vnorm2 > 0.0) ? (2.0 / vnorm2) : 0.0;
    betas[j] = beta;

    // Apply H_j = I - beta v v^T to remaining columns j..2
    for (int col = j; col < 3; ++col) {
      double dot = 0.0;
      for (std::size_t i = static_cast<std::size_t>(j); i < m; ++i) {
        dot += v[i] * a[i * 3 + static_cast<std::size_t>(col)];
      }
      const double scale = beta * dot;
      for (std::size_t i = static_cast<std::size_t>(j); i < m; ++i) {
        a[i * 3 + static_cast<std::size_t>(col)] -= scale * v[i];
      }
    }
    a[static_cast<std::size_t>(j) * 3 + static_cast<std::size_t>(j)] = alpha;
    ++rank;
  }

  if (rank == 0) return 0;

  // If rank < 3 and off-block R_{0:rank, rank:3} is non-negligible (tilted 2D/1D plane),
  // signal caller to use minimum-norm pseudoinverse so null-space component is strictly zero.
  if (rank < 3) {
    double off_max = 0.0;
    for (int i = 0; i < rank; ++i) {
      for (int j = rank; j < 3; ++j) {
        off_max = std::fmax(off_max, std::fabs(a[static_cast<std::size_t>(i) * 3 + static_cast<std::size_t>(j)]));
      }
    }
    if (off_max > 1e-12 * max_col_norm) return -1;
  }

  // Reconstruct thin Q (m x rank): column c = H_0 ... H_{rank-1} e_c
  std::vector<double> q(m * static_cast<std::size_t>(rank), 0.0);
  for (int c = 0; c < rank; ++c) {
    q[static_cast<std::size_t>(c) * static_cast<std::size_t>(rank) + static_cast<std::size_t>(c)] = 1.0;
    for (int j = rank - 1; j >= 0; --j) {
      const double beta = betas[j];
      if (beta == 0.0) continue;
      const double* v = &v_store[static_cast<std::size_t>(j) * m];
      double dot = 0.0;
      for (std::size_t i = static_cast<std::size_t>(j); i < m; ++i) {
        dot += v[i] * q[i * static_cast<std::size_t>(rank) + static_cast<std::size_t>(c)];
      }
      const double scale = beta * dot;
      for (std::size_t i = static_cast<std::size_t>(j); i < m; ++i) {
        q[i * static_cast<std::size_t>(rank) + static_cast<std::size_t>(c)] -= scale * v[i];
      }
    }
  }

  // Back-substitute R_{0:rank, 0:rank} z = Q_{k, 0:rank}^T for each stencil row k
  for (std::size_t k = 0; k < m; ++k) {
    double z[3] = {0.0, 0.0, 0.0};
    for (int i = rank - 1; i >= 0; --i) {
      double rhs = q[k * static_cast<std::size_t>(rank) + static_cast<std::size_t>(i)];
      for (int j = i + 1; j < rank; ++j) {
        rhs -= a[static_cast<std::size_t>(i) * 3 + static_cast<std::size_t>(j)] * z[j];
      }
      z[i] = rhs / a[static_cast<std::size_t>(i) * 3 + static_cast<std::size_t>(i)];
    }
    double g[3] = {0.0, 0.0, 0.0};
    for (int i = 0; i < rank; ++i) g[perm[i]] = z[i];
    weights_out[3 * k + 0] = w_ptr[k] * g[0];
    weights_out[3 * k + 1] = w_ptr[k] * g[1];
    weights_out[3 * k + 2] = w_ptr[k] * g[2];
  }
  return rank;
}

}  // namespace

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

  auto add_edge = [&](long long c, long long other, long long face_c, long long face_o,
                      const double* rot_o_to_c) {
    std::array<double, 3> d{};
    const std::size_t ic = 3 * static_cast<std::size_t>(c);
    const std::size_t io = 3 * static_cast<std::size_t>(other);
    const double ro[3] = {
        mesh.cell_centroid[io + 0] - mesh.faces[static_cast<std::size_t>(face_o)].centroid[0],
        mesh.cell_centroid[io + 1] - mesh.faces[static_cast<std::size_t>(face_o)].centroid[1],
        mesh.cell_centroid[io + 2] - mesh.faces[static_cast<std::size_t>(face_o)].centroid[2],
    };
    double ro_rot[3] = {ro[0], ro[1], ro[2]};
    if (rot_o_to_c != nullptr) {
      ro_rot[0] = rot_o_to_c[0] * ro[0] + rot_o_to_c[1] * ro[1] + rot_o_to_c[2] * ro[2];
      ro_rot[1] = rot_o_to_c[3] * ro[0] + rot_o_to_c[4] * ro[1] + rot_o_to_c[5] * ro[2];
      ro_rot[2] = rot_o_to_c[6] * ro[0] + rot_o_to_c[7] * ro[1] + rot_o_to_c[8] * ro[2];
    }
    for (int k = 0; k < 3; ++k) {
      d[static_cast<std::size_t>(k)] =
          (mesh.faces[static_cast<std::size_t>(face_c)].centroid[k] - mesh.cell_centroid[ic + static_cast<std::size_t>(k)]) +
          ro_rot[k];
    }
    out[static_cast<std::size_t>(c)].neighbours.push_back(other);
    out[static_cast<std::size_t>(c)].offsets.push_back(d);
  };

  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    add_edge(f.owner, f.neighbour, fi, fi, nullptr);
    add_edge(f.neighbour, f.owner, fi, fi, nullptr);
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    if (pp.cell_a == pp.cell_b) continue;  // 同一セルの周期ペアは自己隣接なので除外
    if (pp.is_rotational) {
      const double rt[9] = {
          pp.rot_a_to_b[0], pp.rot_a_to_b[3], pp.rot_a_to_b[6],
          pp.rot_a_to_b[1], pp.rot_a_to_b[4], pp.rot_a_to_b[7],
          pp.rot_a_to_b[2], pp.rot_a_to_b[5], pp.rot_a_to_b[8],
      };
      add_edge(pp.cell_a, pp.cell_b, pp.face_a, pp.face_b, rt);
      add_edge(pp.cell_b, pp.cell_a, pp.face_b, pp.face_a, pp.rot_a_to_b);
    } else {
      add_edge(pp.cell_a, pp.cell_b, pp.face_a, pp.face_b, nullptr);
      add_edge(pp.cell_b, pp.cell_a, pp.face_b, pp.face_a, nullptr);
    }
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
  csr.rot_id.assign(nnz, 0);
  csr.rot_mats = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  std::vector<std::size_t> cursor(csr.row_ptr.begin(), csr.row_ptr.begin() + nc);

  auto register_rot = [&](const double M[9]) -> int {
    const std::size_t n_mats = csr.rot_mats.size() / 9;
    for (std::size_t id = 0; id < n_mats; ++id) {
      bool same = true;
      for (int k = 0; k < 9; ++k) {
        if (std::fabs(csr.rot_mats[9 * id + static_cast<std::size_t>(k)] - M[k]) > 1e-12) {
          same = false;
          break;
        }
      }
      if (same) return static_cast<int>(id);
    }
    const int new_id = static_cast<int>(n_mats);
    for (int k = 0; k < 9; ++k) csr.rot_mats.push_back(M[k]);
    return new_id;
  };

  auto add_edge = [&](long long c, long long other, long long face_c, long long face_o,
                      int rid) {
    const std::size_t pos = cursor[static_cast<std::size_t>(c)]++;
    csr.neighbours[pos] = other;
    csr.rot_id[pos] = rid;
    const std::size_t ic = 3 * static_cast<std::size_t>(c);
    const std::size_t io = 3 * static_cast<std::size_t>(other);
    const double ro[3] = {
        mesh.cell_centroid[io + 0] - mesh.faces[static_cast<std::size_t>(face_o)].centroid[0],
        mesh.cell_centroid[io + 1] - mesh.faces[static_cast<std::size_t>(face_o)].centroid[1],
        mesh.cell_centroid[io + 2] - mesh.faces[static_cast<std::size_t>(face_o)].centroid[2],
    };
    double ro_rot[3] = {ro[0], ro[1], ro[2]};
    if (rid > 0) {
      const double* M = &csr.rot_mats[9 * static_cast<std::size_t>(rid)];
      ro_rot[0] = M[0] * ro[0] + M[1] * ro[1] + M[2] * ro[2];
      ro_rot[1] = M[3] * ro[0] + M[4] * ro[1] + M[5] * ro[2];
      ro_rot[2] = M[6] * ro[0] + M[7] * ro[1] + M[8] * ro[2];
    }
    for (int k = 0; k < 3; ++k) {
      csr.dx[3 * pos + static_cast<std::size_t>(k)] =
          (mesh.faces[static_cast<std::size_t>(face_c)].centroid[k] - mesh.cell_centroid[ic + static_cast<std::size_t>(k)]) +
          ro_rot[k];
    }
  };

  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    add_edge(f.owner, f.neighbour, fi, fi, 0);
    add_edge(f.neighbour, f.owner, fi, fi, 0);
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    if (pp.cell_a == pp.cell_b) continue;
    if (pp.is_rotational) {
      const double rt[9] = {
          pp.rot_a_to_b[0], pp.rot_a_to_b[3], pp.rot_a_to_b[6],
          pp.rot_a_to_b[1], pp.rot_a_to_b[4], pp.rot_a_to_b[7],
          pp.rot_a_to_b[2], pp.rot_a_to_b[5], pp.rot_a_to_b[8],
      };
      const int rid_b_to_a = register_rot(rt);
      const int rid_a_to_b = register_rot(pp.rot_a_to_b);
      add_edge(pp.cell_a, pp.cell_b, pp.face_a, pp.face_b, rid_b_to_a);
      add_edge(pp.cell_b, pp.cell_a, pp.face_b, pp.face_a, rid_a_to_b);
    } else {
      add_edge(pp.cell_a, pp.cell_b, pp.face_a, pp.face_b, 0);
      add_edge(pp.cell_b, pp.cell_a, pp.face_b, pp.face_a, 0);
    }
  }

  csr.wdx.resize(3 * nnz);
  csr.weights.assign(3 * nnz, 0.0);
  csr.inv.resize(9 * nc);
  csr.rank.resize(nc);
  std::vector<double> w_visc_buf;
  std::vector<double> w_muscl_buf;
  for (std::size_t c = 0; c < nc; ++c) {
    const std::size_t b = csr.row_ptr[c];
    const std::size_t e = csr.row_ptr[c + 1];
    const std::size_t m = e - b;
    w_visc_buf.resize(m);
    w_muscl_buf.resize(m);
    // Viscous/turbulence gradients use w = 1/r (w^2 = 1/r^2) for O(1) directional
    // conditioning on high-aspect-ratio curved boundary layers.
    // Inviscid MUSCL gradients use w = 1/sqrt(r) (w^2 = 1/r) via Householder QR:
    // on a 1D stretched grid this yields the exact central difference
    // (q_{i+1} - q_{i-1}) / (dx_- + dx_+), eliminating the stretched-grid sawtooth
    // instability of w = 1/r while avoiding normal-equation condition-number squaring.
    for (std::size_t k = 0; k < m; ++k) {
      const std::size_t p = b + k;
      const double* d = &csr.dx[3 * p];
      const double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
      if (r2 > 1e-300) {
        const double r = std::sqrt(r2);
        w_visc_buf[k] = 1.0 / r;
        w_muscl_buf[k] = 1.0 / std::sqrt(r);
      } else {
        w_visc_buf[k] = 0.0;
        w_muscl_buf[k] = 0.0;
      }
    }

    const int muscl_qr_rank =
        (m > 0) ? compute_cell_qr_weights(&csr.dx[3 * b], w_muscl_buf.data(), m, &csr.wdx[3 * b])
                : 0;
    if (muscl_qr_rank >= 0) {
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          csr.inv[9 * c + static_cast<std::size_t>(3 * i + j)] = (i == j) ? 1.0 : 0.0;
    } else {
      double ata_m[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
      for (std::size_t k = 0; k < m; ++k) {
        const std::size_t p = b + k;
        const double* d = &csr.dx[3 * p];
        const double w2 = w_muscl_buf[k] * w_muscl_buf[k];
        csr.wdx[3 * p + 0] = w2 * d[0];
        csr.wdx[3 * p + 1] = w2 * d[1];
        csr.wdx[3 * p + 2] = w2 * d[2];
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j) ata_m[i][j] += w2 * d[i] * d[j];
      }
      double inv_m[3][3];
      sym3_pseudoinverse(ata_m, inv_m);
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          csr.inv[9 * c + static_cast<std::size_t>(3 * i + j)] = inv_m[i][j];
    }

    const int qr_rank =
        (m > 0) ? compute_cell_qr_weights(&csr.dx[3 * b], w_visc_buf.data(), m, &csr.weights[3 * b])
                : 0;
    if (qr_rank >= 0) {
      csr.rank[c] = qr_rank;
    } else {
      double ata_v[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
      for (std::size_t k = 0; k < m; ++k) {
        const std::size_t p = b + k;
        const double* d = &csr.dx[3 * p];
        const double w2 = w_visc_buf[k] * w_visc_buf[k];
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j) ata_v[i][j] += w2 * d[i] * d[j];
      }
      double inv_v[3][3];
      csr.rank[c] = sym3_pseudoinverse(ata_v, inv_v);
      for (std::size_t k = 0; k < m; ++k) {
        const std::size_t p = b + k;
        const double* d = &csr.dx[3 * p];
        const double w2 = w_visc_buf[k] * w_visc_buf[k];
        const double wd[3] = {w2 * d[0], w2 * d[1], w2 * d[2]};
        for (int i = 0; i < 3; ++i) {
          csr.weights[3 * p + static_cast<std::size_t>(i)] =
              inv_v[i][0] * wd[0] + inv_v[i][1] * wd[1] + inv_v[i][2] * wd[2];
        }
      }
    }
  }
  return csr;
}

bool solve_constrained_wlsq_qr(const double dx_b[3], double dq_b,
                               const double* nb_dx, const double* nb_dq,
                               std::size_t n_nb, double grad_out[3]) {
  const double db_norm = std::sqrt(dx_b[0] * dx_b[0] + dx_b[1] * dx_b[1] + dx_b[2] * dx_b[2]);
  if (!(db_norm > 1e-30)) return false;
  const double nc[3] = {dx_b[0] / db_norm, dx_b[1] / db_norm, dx_b[2] / db_norm};
  const double g_n = dq_b / db_norm;

  // Orthonormal tangent basis [t1, t2] perpendicular to nc
  double t1[3] = {0.0, 0.0, 0.0};
  if (std::fabs(nc[2]) < 0.9) { t1[0] = -nc[1]; t1[1] = nc[0]; }
  else { t1[1] = -nc[2]; t1[2] = nc[1]; }
  const double t1_len = std::sqrt(t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]);
  t1[0] /= t1_len; t1[1] /= t1_len; t1[2] /= t1_len;
  const double t2[3] = {nc[1] * t1[2] - nc[2] * t1[1], nc[2] * t1[0] - nc[0] * t1[2],
                        nc[0] * t1[1] - nc[1] * t1[0]};
  if (n_nb == 0) {
    for (int k = 0; k < 3; ++k) grad_out[k] = g_n * nc[k];
    return true;
  }
  std::vector<double> at(n_nb * 2, 0.0), rhs(n_nb, 0.0);
  for (std::size_t k = 0; k < n_nb; ++k) {
    const double* d = &nb_dx[3 * k];
    const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    const double w = (r > 1e-30) ? (1.0 / r) : 0.0;
    const double dn = d[0] * nc[0] + d[1] * nc[1] + d[2] * nc[2];
    at[2 * k + 0] = w * (d[0] * t1[0] + d[1] * t1[1] + d[2] * t1[2]);
    at[2 * k + 1] = w * (d[0] * t2[0] + d[1] * t2[1] + d[2] * t2[2]);
    rhs[k] = w * (nb_dq[k] - g_n * dn);
  }

  // Householder QR on n_nb x 2
  const int max_c = static_cast<int>(std::min<std::size_t>(n_nb, 2));
  int rank = 0;
  double max_n = 0.0;
  for (int j = 0; j < 2; ++j) {
    double s = 0.0;
    for (std::size_t i = 0; i < n_nb; ++i) s += at[2 * i + static_cast<std::size_t>(j)] * at[2 * i + static_cast<std::size_t>(j)];
    max_n = std::fmax(max_n, std::sqrt(s));
  }
  const double tol = 1e-12 * max_n;
  int perm[2] = {0, 1};
  std::vector<double> v(n_nb, 0.0);
  for (int j = 0; j < max_c; ++j) {
    int piv = j;
    double best = -1.0;
    for (int col = j; col < 2; ++col) {
      double s = 0.0;
      for (std::size_t i = static_cast<std::size_t>(j); i < n_nb; ++i) {
        const double val = at[2 * i + static_cast<std::size_t>(col)];
        s += val * val;
      }
      if (s > best) { best = s; piv = col; }
    }
    if (std::sqrt(std::fmax(0.0, best)) <= tol) break;
    if (piv != j) {
      std::swap(perm[j], perm[piv]);
      for (std::size_t i = 0; i < n_nb; ++i) std::swap(at[2 * i + 0], at[2 * i + 1]);
    }
    const double nx = std::sqrt(best);
    const std::size_t jj = static_cast<std::size_t>(j);
    const double alpha = (at[2 * jj + jj] >= 0.0) ? -nx : nx;
    double v2 = 0.0;
    for (std::size_t i = jj; i < n_nb; ++i) {
      v[i] = at[2 * i + jj] - (i == jj ? alpha : 0.0);
      v2 += v[i] * v[i];
    }
    const double beta = (v2 > 0.0) ? (2.0 / v2) : 0.0;
    for (int col = j; col < 2; ++col) {
      double dot = 0.0;
      for (std::size_t i = jj; i < n_nb; ++i) dot += v[i] * at[2 * i + static_cast<std::size_t>(col)];
      for (std::size_t i = jj; i < n_nb; ++i) at[2 * i + static_cast<std::size_t>(col)] -= beta * dot * v[i];
    }
    double rdot = 0.0;
    for (std::size_t i = jj; i < n_nb; ++i) rdot += v[i] * rhs[i];
    for (std::size_t i = jj; i < n_nb; ++i) rhs[i] -= beta * rdot * v[i];
    at[2 * jj + jj] = alpha;
    ++rank;
  }
  double gt[2] = {0.0, 0.0}, z[2] = {0.0, 0.0};
  for (int i = rank - 1; i >= 0; --i) {
    const std::size_t ii = static_cast<std::size_t>(i);
    double val = rhs[ii];
    for (int j = i + 1; j < rank; ++j) val -= at[2 * ii + static_cast<std::size_t>(j)] * z[j];
    z[i] = val / at[2 * ii + ii];
  }
  for (int i = 0; i < rank; ++i) gt[perm[i]] = z[i];
  for (int k = 0; k < 3; ++k) grad_out[k] = g_n * nc[k] + gt[0] * t1[k] + gt[1] * t2[k];
  return true;
}

}  // namespace rans
