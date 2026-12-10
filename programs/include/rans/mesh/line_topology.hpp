#pragma once
// ============================================================================
// ① 役割 (Role):
//    Mavriplis (1999) 重み付きグラフによる座標軸非依存ライン抽出と
//    ライン単位マルチカラーリングを提供する非構造トポロジ部品。
//    平均流 LineSgsPreconditioner と乱流 ScalarLineSgs で単一実装を共有する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::LineTopology:
//      - 辺重み w_f = A_f / |x_R - x_L| に基づき異方性領域（w_f/w_avg >= beta）の
//        壁法線ラインを任意 3D 方向（O-grid・曲壁・ハイブリッド格子含む）に抽出。
//      - 等方領域（テトラ等）の未訪問セルは長さ 1 のラインとして包含し、
//        全セルを漏れなく分割する（全領域 Block-Jacobi フォールバックを不要化）。
//      - 平坦 CSR 配列: line_ptr, line_cells, cell_to_line, cell_pos
//      - ライン単位貪欲マルチカラー: color_ptr, color_lines（同色ライン間は完全独立）
// ③ 対応する設計書セクション (Design Reference):
//    - docs/redesign_traceability.md W3-01
//    - Mavriplis (1999), NASA/CR-1999-209523 (Weighted-Graph Line Construction)
// ============================================================================
#include <vector>

#include "rans/mesh/mesh.hpp"

namespace rans {

struct LineTopology {
  int n_lines = 0;
  int max_line_len = 0;
  int n_multi_cell_lines = 0;
  int n_colors = 0;
  bool rb_safe = false;
  bool uniform_x_fast = false;

  // 平坦 CSR ライン配列: ライン l のセルは line_cells[line_ptr[l] .. line_ptr[l+1])
  std::vector<int> line_ptr;
  std::vector<long long> line_cells;
  std::vector<int> cell_to_line;
  std::vector<int> cell_pos;

  // ライン単位マルチカラー CSR: 色 c のライン群は color_lines[color_ptr[c] .. color_ptr[c+1])
  std::vector<int> color_ptr;
  std::vector<int> color_lines;

  static LineTopology build(const Mesh& mesh, double aniso_beta = 1.8);
};

}  // namespace rans
