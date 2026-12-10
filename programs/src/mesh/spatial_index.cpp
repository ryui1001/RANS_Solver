// ============================================================================
// ① 役割 (Role):
//    SpatialIndex3D（平坦配列 3D KD-tree）の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - SpatialIndex3D::build(), nearest(), k_nearest()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md (非構造 4 層アーキテクチャ Layer 4)
//    - docs/redesign_traceability.md W1-01
// ============================================================================
#include "rans/mesh/spatial_index.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace rans {
namespace {
constexpr std::size_t kLeafSize = 12;
}  // namespace

void SpatialIndex3D::build(std::span<const double> coords_xyz, std::size_t n_points) {
  n_points_ = n_points;
  coords_.assign(coords_xyz.begin(), coords_xyz.begin() + static_cast<std::ptrdiff_t>(3 * n_points));
  order_.resize(n_points);
  std::iota(order_.begin(), order_.end(), 0);
  nodes_.clear();
  if (n_points == 0) return;
  nodes_.reserve(2 * (n_points / kLeafSize + 1));
  build_node(0, n_points);
}

int SpatialIndex3D::build_node(std::size_t begin, std::size_t end) {
  const int id = static_cast<int>(nodes_.size());
  nodes_.emplace_back();
  Node& n = nodes_.back();
  n.begin = begin;
  n.end = end;
  for (int d = 0; d < 3; ++d) {
    n.bbox_min[d] = std::numeric_limits<double>::infinity();
    n.bbox_max[d] = -std::numeric_limits<double>::infinity();
  }
  for (std::size_t i = begin; i < end; ++i) {
    const std::size_t idx = order_[i];
    for (int d = 0; d < 3; ++d) {
      const double v = coords_[3 * idx + static_cast<std::size_t>(d)];
      n.bbox_min[d] = std::fmin(n.bbox_min[d], v);
      n.bbox_max[d] = std::fmax(n.bbox_max[d], v);
    }
  }
  if (end - begin <= kLeafSize) return id;

  int axis = 0;
  double best_spread = n.bbox_max[0] - n.bbox_min[0];
  for (int d = 1; d < 3; ++d) {
    const double sp = n.bbox_max[d] - n.bbox_min[d];
    if (sp > best_spread) {
      best_spread = sp;
      axis = d;
    }
  }
  const std::size_t mid = begin + (end - begin) / 2;
  std::nth_element(order_.begin() + static_cast<std::ptrdiff_t>(begin),
                   order_.begin() + static_cast<std::ptrdiff_t>(mid),
                   order_.begin() + static_cast<std::ptrdiff_t>(end),
                   [&](std::size_t a, std::size_t b) {
                     return coords_[3 * a + static_cast<std::size_t>(axis)] <
                            coords_[3 * b + static_cast<std::size_t>(axis)];
                   });
  const int l = build_node(begin, mid);
  const int r = build_node(mid, end);
  nodes_[static_cast<std::size_t>(id)].left = l;
  nodes_[static_cast<std::size_t>(id)].right = r;
  return id;
}

double SpatialIndex3D::bbox_dist2(const Node& n, const double p[3]) const {
  double d2 = 0.0;
  for (int d = 0; d < 3; ++d) {
    double v = 0.0;
    if (p[d] < n.bbox_min[d]) v = n.bbox_min[d] - p[d];
    else if (p[d] > n.bbox_max[d]) v = p[d] - n.bbox_max[d];
    d2 += v * v;
  }
  return d2;
}

void SpatialIndex3D::search_one(int node_idx, const double p[3], double& best_d2,
                                std::size_t& best_idx) const {
  const Node& n = nodes_[static_cast<std::size_t>(node_idx)];
  if (bbox_dist2(n, p) >= best_d2) return;
  if (n.left < 0 && n.right < 0) {
    for (std::size_t i = n.begin; i < n.end; ++i) {
      const std::size_t idx = order_[i];
      const double dx = coords_[3 * idx + 0] - p[0];
      const double dy = coords_[3 * idx + 1] - p[1];
      const double dz = coords_[3 * idx + 2] - p[2];
      const double d2 = dx * dx + dy * dy + dz * dz;
      if (d2 < best_d2) {
        best_d2 = d2;
        best_idx = idx;
      }
    }
    return;
  }
  const double dl = bbox_dist2(nodes_[static_cast<std::size_t>(n.left)], p);
  const double dr = bbox_dist2(nodes_[static_cast<std::size_t>(n.right)], p);
  if (dl <= dr) {
    if (dl < best_d2) search_one(n.left, p, best_d2, best_idx);
    if (dr < best_d2) search_one(n.right, p, best_d2, best_idx);
  } else {
    if (dr < best_d2) search_one(n.right, p, best_d2, best_idx);
    if (dl < best_d2) search_one(n.left, p, best_d2, best_idx);
  }
}

void SpatialIndex3D::search_k(int node_idx, const double p[3], std::size_t k,
                              std::vector<std::pair<double, std::size_t>>& best) const {
  const Node& n = nodes_[static_cast<std::size_t>(node_idx)];
  const double bound =
      (best.size() < k) ? std::numeric_limits<double>::infinity() : best.back().first;
  if (bbox_dist2(n, p) > bound) return;
  if (n.left < 0 && n.right < 0) {
    for (std::size_t i = n.begin; i < n.end; ++i) {
      const std::size_t idx = order_[i];
      const double dx = coords_[3 * idx + 0] - p[0];
      const double dy = coords_[3 * idx + 1] - p[1];
      const double dz = coords_[3 * idx + 2] - p[2];
      const double d2 = dx * dx + dy * dy + dz * dz;
      if (best.size() < k || d2 < best.back().first) {
        best.emplace_back(d2, idx);
        std::sort(best.begin(), best.end(), [](const auto& a, const auto& b) {
          if (a.first != b.first) return a.first < b.first;
          return a.second < b.second;
        });
        if (best.size() > k) best.pop_back();
      }
    }
    return;
  }
  const double dl = bbox_dist2(nodes_[static_cast<std::size_t>(n.left)], p);
  const double dr = bbox_dist2(nodes_[static_cast<std::size_t>(n.right)], p);
  if (dl <= dr) {
    search_k(n.left, p, k, best);
    search_k(n.right, p, k, best);
  } else {
    search_k(n.right, p, k, best);
    search_k(n.left, p, k, best);
  }
}

std::pair<double, std::size_t> SpatialIndex3D::nearest(const double p[3]) const {
  if (nodes_.empty()) return {std::numeric_limits<double>::infinity(), 0};
  double best_d2 = std::numeric_limits<double>::infinity();
  std::size_t best_idx = 0;
  search_one(0, p, best_d2, best_idx);
  return {best_d2, best_idx};
}

void SpatialIndex3D::k_nearest(const double p[3], std::size_t k,
                               std::vector<std::pair<double, std::size_t>>& out) const {
  out.clear();
  if (nodes_.empty() || k == 0) return;
  out.reserve(k + 1);
  search_k(0, p, k, out);
}

}  // namespace rans
