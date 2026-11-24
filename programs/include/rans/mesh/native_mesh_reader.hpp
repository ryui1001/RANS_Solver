#pragma once
// ============================================================================
// ① 役割 (Role):
//   内部バイナリ .rmesh(Python 側 processing/rmesh.py が書く HEXA_8 格子)を読み、
//   UnstructuredMeshBuilder 経由で rans::Mesh へ変換する部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//   - struct rans::RawRMesh { source, coords(交差 3/節点), cells(8/セル), patches,
//       bface_patch, bface_nodes(4/面) }  : 変換前の素の読み取り結果
//   - read_rmesh_binary(path) -> RawRMesh : リトルエンディアン固定レイアウト展開と検証
//       magic "RMESH1" / header "<iiiqqqi"(version,nnpe,n_nodes i32; n_cells,n_bfaces,
//       n_patches i64; src_len i32) / source / coords / cells / patches / bfaces
//   - class rans::NativeMeshReader : MeshBuilder (build() は read + builder + validate)
//   境界面の 4 頂点は正準順(winding 外向き保証なし)でよい — 面幾何は owner セル側から計算。
// ③ 対応する設計書セクション (Design Reference):
//   - docs/mesh_io_gap_20261121.md ⑦(.rmesh レイアウトと A 案)
//   - docs/architecture_design.md §6.1
// ============================================================================
#include <string>
#include <vector>

#include "rans/mesh/mesh.hpp"

namespace rans {

struct RawRMesh {
  std::string source;
  std::vector<double> coords;          // 節点ごとに (x, y, z)
  std::vector<long long> cells;        // セルごとに 8 頂点(0 始まり)
  std::vector<std::string> patches;
  std::vector<int> bface_patch;        // 境界面ごとの patch index
  std::vector<long long> bface_nodes;  // 境界面ごとに 4 頂点(0 始まり)

  long long n_nodes() const { return static_cast<long long>(coords.size() / 3); }
  long long n_cells() const { return static_cast<long long>(cells.size() / 8); }
  long long n_bfaces() const { return static_cast<long long>(bface_patch.size()); }
};

RawRMesh read_rmesh_binary(const std::string& path);

class NativeMeshReader : public MeshBuilder {
 public:
  explicit NativeMeshReader(std::string path);
  Mesh build() const override;

 private:
  std::string path_;
};

}  // namespace rans
