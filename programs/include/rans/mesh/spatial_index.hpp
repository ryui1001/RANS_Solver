#pragma once
// ============================================================================
// ① 役割 (Role):
//    3 次元点群に対する共通空間探索インデックス（平坦配列 KD-tree）。
//    wall_distance（壁面近傍探索）およびリスタート補間（セル重心近傍探索）の
//    二重実装を 1 箇所へ統一する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::SpatialIndex3D
//      - build(coords_xyz, n_points)
//      - nearest(p[3]) -> std::pair<double, std::size_t> (dist2, index)
//      - k_nearest(p[3], k, out)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md (非構造 4 層アーキテクチャ Layer 4)
//    - docs/redesign_traceability.md W1-01
// ============================================================================
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

namespace rans {

class SpatialIndex3D {
 public:
  SpatialIndex3D() = default;

  // coords_xyz has length 3 * n_points (x0, y0, z0, x1, y1, z1, ...)
  void build(std::span<const double> coords_xyz, std::size_t n_points);

  bool empty() const { return nodes_.empty(); }
  std::size_t size() const { return n_points_; }

  // Returns {squared_distance, point_index}.
  std::pair<double, std::size_t> nearest(const double p[3]) const;

  // Fills out with up to k pairs of {squared_distance, point_index} sorted ascending.
  void k_nearest(const double p[3], std::size_t k,
                 std::vector<std::pair<double, std::size_t>>& out) const;

 private:
  struct Node {
    double bbox_min[3]{};
    double bbox_max[3]{};
    int left = -1;
    int right = -1;
    std::size_t begin = 0;
    std::size_t end = 0;
  };

  int build_node(std::size_t begin, std::size_t end);
  double bbox_dist2(const Node& n, const double p[3]) const;
  void search_one(int node_idx, const double p[3], double& best_d2,
                  std::size_t& best_idx) const;
  void search_k(int node_idx, const double p[3], std::size_t k,
                std::vector<std::pair<double, std::size_t>>& best) const;

  std::size_t n_points_ = 0;
  std::vector<double> coords_;
  std::vector<std::size_t> order_;
  std::vector<Node> nodes_;
};

}  // namespace rans
