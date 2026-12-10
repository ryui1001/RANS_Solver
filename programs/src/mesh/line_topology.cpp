// ============================================================================
// ① 役割 (Role):
//    Mavriplis (1999) 重み付きグラフによる座標軸非依存ライン抽出と
//    ライン単位貪欲マルチカラーリングの実装（ジャグ配列ゼロの平坦 CSR 構築）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - LineTopology::build(mesh, aniso_beta):
//      1. 各内面重み w_f = A_f / |x_R - x_L| と各セルの異方性比 w_max / w_min を算出。
//      2. 異方性領域（w_max / w_min >= aniso_beta）では、最大重み辺から開始し
//         対向面（単位ベクトル内積 < -0.5）に沿って座標軸非依存にラインを延伸する。
//      3. 等方矩形領域では壁法線 |n_y| > |n_x|, |n_y| >= |n_z| で決定論的に接続。
//      4. 残余の等方セル（テトラ等）は長さ 1 ラインとして全セルを漏れなく分割。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/redesign_traceability.md W3-01
// ============================================================================
#include "rans/mesh/line_topology.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>

#include "rans/mesh/mesh_topology.hpp"

namespace rans {
namespace {

inline double cell_dist(const Mesh& mesh, std::size_t a, std::size_t b) {
  const double dx = mesh.cell_centroid[3 * b + 0] - mesh.cell_centroid[3 * a + 0];
  const double dy = mesh.cell_centroid[3 * b + 1] - mesh.cell_centroid[3 * a + 1];
  const double dz = mesh.cell_centroid[3 * b + 2] - mesh.cell_centroid[3 * a + 2];
  return std::sqrt(dx * dx + dy * dy + dz * dz);
}

inline void unit_vec(const Mesh& mesh, std::size_t a, std::size_t b, double u[3]) {
  const double dx = mesh.cell_centroid[3 * b + 0] - mesh.cell_centroid[3 * a + 0];
  const double dy = mesh.cell_centroid[3 * b + 1] - mesh.cell_centroid[3 * a + 1];
  const double dz = mesh.cell_centroid[3 * b + 2] - mesh.cell_centroid[3 * a + 2];
  const double len = std::sqrt(dx * dx + dy * dy + dz * dz);
  if (len > 1e-30) {
    const double inv = 1.0 / len;
    u[0] = dx * inv;
    u[1] = dy * inv;
    u[2] = dz * inv;
  } else {
    u[0] = u[1] = u[2] = 0.0;
  }
}

}  // namespace

LineTopology LineTopology::build(const Mesh& mesh, double aniso_beta) {
  LineTopology out;
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (nc == 0) return out;

  const MeshTopology& topo = mesh.topology();
  const long long n_int = mesh.n_interior_faces;

  // 1) 内面の幾何重み w_f = A_f / |x_R - x_L| と各セルの異方性比 w_max / w_min を算出。
  std::vector<double> face_w(static_cast<std::size_t>(n_int), 0.0);
  std::vector<double> cell_w_max(nc, 0.0);
  std::vector<double> cell_w_min(nc, std::numeric_limits<double>::max());
  std::vector<long long> cell_best_nb(nc, -1);

  for (long long fi = 0; fi < n_int; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    const std::size_t a = static_cast<std::size_t>(f.owner);
    const std::size_t b = static_cast<std::size_t>(f.neighbour);
    const double d = std::fmax(cell_dist(mesh, a, b), 1e-30);
    const double w = f.area / d;
    face_w[static_cast<std::size_t>(fi)] = w;
    if (w > cell_w_max[a]) {
      cell_w_max[a] = w;
      cell_best_nb[a] = f.neighbour;
    }
    if (w > cell_w_max[b]) {
      cell_w_max[b] = w;
      cell_best_nb[b] = f.owner;
    }
    if (w < cell_w_min[a]) cell_w_min[a] = w;
    if (w < cell_w_min[b]) cell_w_min[b] = w;
  }

  double global_max_ratio = 1.0;
  std::vector<double> cell_ratio(nc, 1.0);
  for (std::size_t c = 0; c < nc; ++c) {
    if (cell_w_max[c] > 0.0 && cell_w_min[c] < std::numeric_limits<double>::max() &&
        cell_w_min[c] > 1e-30) {
      cell_ratio[c] = cell_w_max[c] / cell_w_min[c];
      if (cell_ratio[c] > global_max_ratio) global_max_ratio = cell_ratio[c];
    }
  }

  // 2) ライン抽出（平坦バッファ raw_ptr / raw_cells へ直接格納）。
  std::vector<unsigned char> visited(nc, 0);
  std::vector<int> raw_ptr;
  std::vector<long long> raw_cells;
  raw_ptr.reserve(nc + 1);
  raw_cells.reserve(nc);
  raw_ptr.push_back(0);

  if (global_max_ratio >= aniso_beta) {
    // 異方性比降順でシードセルを選び、最大重み辺から両方向に対向面（dot > 0.5）で延伸する。
    // これにより、壁近傍の強い異方性方向をそのまま外縁まで真っ直ぐ追跡し、
    // テトラ等方領域（対向面なし）では自然に停止する。
    std::vector<std::size_t> order(nc);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
      if (std::fabs(cell_ratio[a] - cell_ratio[b]) > 1e-12 * std::fmax(cell_ratio[a], cell_ratio[b])) {
        return cell_ratio[a] > cell_ratio[b];
      }
      if (std::fabs(cell_w_max[a] - cell_w_max[b]) > 1e-12 * std::fmax(cell_w_max[a], cell_w_max[b])) {
        return cell_w_max[a] > cell_w_max[b];
      }
      return a < b;
    });

    auto pick_collinear_next = [&](std::size_t cur, const double dir[3]) -> long long {
      long long best = -1;
      double best_score = 0.0;
      for (std::size_t k = topo.cell_face_ptr[cur]; k < topo.cell_face_ptr[cur + 1]; ++k) {
        const CellFaceEdge& e = topo.cell_face_edges[k];
        if (e.other < 0 || e.face >= n_int) continue;
        const std::size_t nb = static_cast<std::size_t>(e.other);
        if (visited[nb]) continue;
        double u[3];
        unit_vec(mesh, cur, nb, u);
        const double align = u[0] * dir[0] + u[1] * dir[1] + u[2] * dir[2];
        if (align > 0.5) {
          const double score = align * face_w[static_cast<std::size_t>(e.face)];
          if (score > best_score) {
            best_score = score;
            best = e.other;
          }
        }
      }
      return best;
    };

    std::vector<long long> back_chain;
    std::vector<long long> fwd_chain;
    for (std::size_t seed : order) {
      if (visited[seed]) continue;
      if (cell_ratio[seed] < aniso_beta || cell_best_nb[seed] < 0) continue;

      const long long first_nb = cell_best_nb[seed];
      if (visited[static_cast<std::size_t>(first_nb)]) continue;

      double fwd_dir[3];
      unit_vec(mesh, seed, static_cast<std::size_t>(first_nb), fwd_dir);
      double bwd_dir[3] = {-fwd_dir[0], -fwd_dir[1], -fwd_dir[2]};

      visited[seed] = 1;
      fwd_chain.clear();
      back_chain.clear();

      // 前方延伸（seed -> first_nb -> ...）
      long long cur = first_nb;
      double dir[3] = {fwd_dir[0], fwd_dir[1], fwd_dir[2]};
      while (cur >= 0) {
        const std::size_t uc = static_cast<std::size_t>(cur);
        if (visited[uc]) break;
        visited[uc] = 1;
        fwd_chain.push_back(cur);
        const long long nxt = pick_collinear_next(uc, dir);
        if (nxt >= 0) unit_vec(mesh, uc, static_cast<std::size_t>(nxt), dir);
        cur = nxt;
      }

      // 後方延伸（seed -> opposite -> ...）
      double bdir[3] = {bwd_dir[0], bwd_dir[1], bwd_dir[2]};
      long long bcur = pick_collinear_next(seed, bdir);
      while (bcur >= 0) {
        const std::size_t uc = static_cast<std::size_t>(bcur);
        if (visited[uc]) break;
        visited[uc] = 1;
        back_chain.push_back(bcur);
        const long long nxt = pick_collinear_next(uc, bdir);
        if (nxt >= 0) unit_vec(mesh, uc, static_cast<std::size_t>(nxt), bdir);
        bcur = nxt;
      }

      const int begin_pos = static_cast<int>(raw_cells.size());
      for (auto it = back_chain.rbegin(); it != back_chain.rend(); ++it) raw_cells.push_back(*it);
      raw_cells.push_back(static_cast<long long>(seed));
      for (long long c : fwd_chain) raw_cells.push_back(c);
      const int end_pos = static_cast<int>(raw_cells.size());
      if (end_pos - begin_pos >= 2) {
        const std::size_t cf = static_cast<std::size_t>(raw_cells[static_cast<std::size_t>(begin_pos)]);
        const std::size_t cb = static_cast<std::size_t>(raw_cells[static_cast<std::size_t>(end_pos - 1)]);
        if (mesh.cell_centroid[3 * cf + 1] > mesh.cell_centroid[3 * cb + 1] + 1e-14) {
          std::reverse(raw_cells.begin() + begin_pos, raw_cells.begin() + end_pos);
        }
      }
      raw_ptr.push_back(end_pos);
    }

    // 未訪問の等方セルは長さ 1 ラインとして包含（全領域フォールバックなし）。
    for (std::size_t c = 0; c < nc; ++c) {
      if (visited[c]) continue;
      visited[c] = 1;
      raw_cells.push_back(static_cast<long long>(c));
      raw_ptr.push_back(static_cast<int>(raw_cells.size()));
    }
  } else {
    // 等方メッシュ: |n_y| > |n_x|, |n_y| >= |n_z| による決定論的な壁法線鎖。
    std::vector<std::array<long long, 2>> line_nb(nc, {-1, -1});
    std::vector<int> line_deg(nc, 0);
    for (long long fi = 0; fi < n_int; ++fi) {
      const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
      const double ax = std::fabs(f.normal[0]);
      const double ay = std::fabs(f.normal[1]);
      const double az = std::fabs(f.normal[2]);
      if (!(ay > ax && ay >= az)) continue;
      const std::size_t a = static_cast<std::size_t>(f.owner);
      const std::size_t b = static_cast<std::size_t>(f.neighbour);
      if (line_deg[a] < 2 && line_deg[b] < 2) {
        line_nb[a][static_cast<std::size_t>(line_deg[a]++)] = f.neighbour;
        line_nb[b][static_cast<std::size_t>(line_deg[b]++)] = f.owner;
      }
    }
    auto trace_from = [&](std::size_t start) {
      const int begin_pos = static_cast<int>(raw_cells.size());
      long long cur = static_cast<long long>(start);
      long long prev = -1;
      while (cur >= 0) {
        const std::size_t uc = static_cast<std::size_t>(cur);
        if (visited[uc]) break;
        visited[uc] = 1;
        raw_cells.push_back(cur);
        long long next = -1;
        for (int k = 0; k < line_deg[uc]; ++k) {
          const long long cand = line_nb[uc][static_cast<std::size_t>(k)];
          if (cand != prev && !visited[static_cast<std::size_t>(cand)]) {
            next = cand;
            break;
          }
        }
        prev = cur;
        cur = next;
      }
      const int end_pos = static_cast<int>(raw_cells.size());
      if (end_pos - begin_pos >= 2) {
        const std::size_t cf = static_cast<std::size_t>(raw_cells[static_cast<std::size_t>(begin_pos)]);
        const std::size_t cb = static_cast<std::size_t>(raw_cells[static_cast<std::size_t>(end_pos - 1)]);
        if (mesh.cell_centroid[3 * cf + 1] > mesh.cell_centroid[3 * cb + 1] + 1e-14) {
          std::reverse(raw_cells.begin() + begin_pos, raw_cells.begin() + end_pos);
        }
      }
      raw_ptr.push_back(end_pos);
    };
    for (std::size_t s = 0; s < nc; ++s) {
      if (!visited[s] && line_deg[s] <= 1) trace_from(s);
    }
    for (std::size_t s = 0; s < nc; ++s) {
      if (!visited[s]) trace_from(s);
    }
  }

  const int n_raw = static_cast<int>(raw_ptr.size()) - 1;

  // 3) ラインを (z 層, 平均 x, 先頭セル ID) 昇順に整列。
  struct LineMeta {
    int idx = 0;
    double mean_x = 0.0;
    double mean_z = 0.0;
    long long first_cell = 0;
  };
  std::vector<LineMeta> meta(static_cast<std::size_t>(n_raw));
  double x_min = 0.0, x_max = 0.0, z_min = 0.0, z_max = 0.0;
  for (int i = 0; i < n_raw; ++i) {
    const int b = raw_ptr[static_cast<std::size_t>(i)];
    const int e = raw_ptr[static_cast<std::size_t>(i + 1)];
    double sx = 0.0, sz = 0.0;
    for (int p = b; p < e; ++p) {
      const std::size_t c = static_cast<std::size_t>(raw_cells[static_cast<std::size_t>(p)]);
      sx += mesh.cell_centroid[3 * c + 0];
      sz += mesh.cell_centroid[3 * c + 2];
    }
    const double inv = 1.0 / static_cast<double>(e - b);
    meta[static_cast<std::size_t>(i)] =
        LineMeta{i, sx * inv, sz * inv, raw_cells[static_cast<std::size_t>(b)]};
    if (i == 0) {
      x_min = x_max = meta[0].mean_x;
      z_min = z_max = meta[0].mean_z;
    } else {
      x_min = std::fmin(x_min, meta[static_cast<std::size_t>(i)].mean_x);
      x_max = std::fmax(x_max, meta[static_cast<std::size_t>(i)].mean_x);
      z_min = std::fmin(z_min, meta[static_cast<std::size_t>(i)].mean_z);
      z_max = std::fmax(z_max, meta[static_cast<std::size_t>(i)].mean_z);
    }
  }
  const double tol = 1e-9 * std::fmax(1.0, std::fmax(x_max - x_min, z_max - z_min));
  const bool multi_z = (z_max - z_min) > tol;
  std::sort(meta.begin(), meta.end(), [&](const LineMeta& a, const LineMeta& b) {
    if (multi_z && std::fabs(a.mean_z - b.mean_z) > tol) return a.mean_z < b.mean_z;
    if (std::fabs(a.mean_x - b.mean_x) > tol) return a.mean_x < b.mean_x;
    return a.first_cell < b.first_cell;
  });

  // 4) 最終 CSR を構築。
  out.n_lines = n_raw;
  out.line_ptr.assign(static_cast<std::size_t>(n_raw) + 1, 0);
  out.line_cells.resize(nc);
  out.cell_to_line.assign(nc, -1);
  out.cell_pos.assign(nc, -1);

  int offset = 0;
  bool all_same_len = true;
  int first_len = 0;
  for (int l = 0; l < n_raw; ++l) {
    const int src = meta[static_cast<std::size_t>(l)].idx;
    const int b = raw_ptr[static_cast<std::size_t>(src)];
    const int e = raw_ptr[static_cast<std::size_t>(src + 1)];
    const int len = e - b;
    if (l == 0) first_len = len;
    else if (len != first_len) all_same_len = false;
    if (len > out.max_line_len) out.max_line_len = len;
    if (len >= 2) ++out.n_multi_cell_lines;
    out.line_ptr[static_cast<std::size_t>(l)] = offset;
    for (int j = 0; j < len; ++j) {
      const long long c = raw_cells[static_cast<std::size_t>(b + j)];
      out.line_cells[static_cast<std::size_t>(offset + j)] = c;
      out.cell_to_line[static_cast<std::size_t>(c)] = l;
      out.cell_pos[static_cast<std::size_t>(c)] = j;
    }
    offset += len;
  }
  out.line_ptr[static_cast<std::size_t>(n_raw)] = offset;

  if (all_same_len && first_len >= 2 && n_raw >= 1) {
    out.uniform_x_fast = true;
    const std::size_t unx = static_cast<std::size_t>(n_raw);
    const std::size_t uny = static_cast<std::size_t>(first_len);
    for (std::size_t i = 0; i < unx && out.uniform_x_fast; ++i) {
      for (std::size_t j = 0; j < uny; ++j) {
        if (out.line_cells[i * uny + j] != static_cast<long long>(i + unx * j)) {
          out.uniform_x_fast = false;
          break;
        }
      }
    }
  }

  // 5) ライン単位貪欲マルチカラーリング。
  std::vector<int> line_color(static_cast<std::size_t>(n_raw), -1);
  std::vector<int> used_stamp(static_cast<std::size_t>(std::max(n_raw, 16)), -1);
  int max_color = 0;
  out.rb_safe = true;

  for (int l = 0; l < n_raw; ++l) {
    const int b = out.line_ptr[static_cast<std::size_t>(l)];
    const int e = out.line_ptr[static_cast<std::size_t>(l + 1)];
    for (int p = b; p < e; ++p) {
      const std::size_t c = static_cast<std::size_t>(out.line_cells[static_cast<std::size_t>(p)]);
      for (std::size_t k = topo.cell_face_ptr[c]; k < topo.cell_face_ptr[c + 1]; ++k) {
        const CellFaceEdge& edge = topo.cell_face_edges[k];
        if (edge.other < 0) continue;
        const int nb_l = out.cell_to_line[static_cast<std::size_t>(edge.other)];
        if (nb_l == l || nb_l < 0) continue;
        if (edge.face < n_int && (nb_l & 1) == (l & 1)) out.rb_safe = false;
        const int c_nb = line_color[static_cast<std::size_t>(nb_l)];
        if (c_nb >= 0 && static_cast<std::size_t>(c_nb) < used_stamp.size()) {
          used_stamp[static_cast<std::size_t>(c_nb)] = l;
        }
      }
    }
    int col = 0;
    while (static_cast<std::size_t>(col) < used_stamp.size() &&
           used_stamp[static_cast<std::size_t>(col)] == l) {
      ++col;
    }
    line_color[static_cast<std::size_t>(l)] = col;
    if (col + 1 > max_color) max_color = col + 1;
  }

  out.n_colors = max_color;
  out.color_ptr.assign(static_cast<std::size_t>(max_color) + 1, 0);
  for (int l = 0; l < n_raw; ++l) {
    ++out.color_ptr[static_cast<std::size_t>(line_color[static_cast<std::size_t>(l)]) + 1];
  }
  for (int c = 0; c < max_color; ++c) {
    out.color_ptr[static_cast<std::size_t>(c + 1)] += out.color_ptr[static_cast<std::size_t>(c)];
  }
  out.color_lines.resize(static_cast<std::size_t>(n_raw));
  std::vector<int> cur(out.color_ptr.begin(), out.color_ptr.begin() + max_color);
  for (int l = 0; l < n_raw; ++l) {
    const int col = line_color[static_cast<std::size_t>(l)];
    out.color_lines[static_cast<std::size_t>(cur[static_cast<std::size_t>(col)]++)] = l;
  }

  return out;
}

}  // namespace rans
