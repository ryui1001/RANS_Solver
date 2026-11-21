#pragma once
// ============================================================================
// ① 役割 (Role):
//   体積セル(HEXA_8 / TETRA_4)と境界面の patch 宣言から rans::Mesh を組み立てる
//   共有ビルダ。面センサス(整列頂点集合ハッシュ)と倍々精度補償幾何(DD)を
//   CGNS 経路(CgnsMeshReader)と内部バイナリ経路(NativeMeshReader)で共有する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//   - enum rans::CellKind { Hex, Tet }
//   - class rans::UnstructuredMeshBuilder
//       add_node(x,y,z)                     : 0 始まり節点番号は追加順
//       add_cell(kind, nodes)               : 0 始まり頂点 id(セルの外向き節点順)
//       add_patch_face(name, nodes, n)      : 境界面の patch 割当(n=3/4、 winding 不問)
//       set_default_patch(name)             : 宣言が 0 件のとき全境界面を束ねる名前
//       build()                             : 内面先行の faces + patches + validate()
//     幾何: S_f = 1/2 Σ (p_i-a)×(p_{i+1}-a), V = 1/3 Σ_f S_f·(p_{f0}-p_0) (TwoSum/TwoProd)
//     面の面積・重心・ΔS は必ず owner セルのループから計算する(宣言側の winding に依存しない)。
// ③ 対応する設計書セクション (Design Reference):
//   - docs/architecture_design.md §6.1, §7.1
//   - docs/mesh_io_gap_20261121.md ⑦(共有ビルダ抽出の方針)
// ============================================================================
#include <array>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "rans/mesh/mesh.hpp"

namespace rans {

enum class CellKind : std::uint8_t { Hex, Tet };
int nodes_per_element(CellKind kind);

// 一度だけ build() できる組み立て器。add_node した節点 id(0 始まり)でセル・境界面を参照する。
class UnstructuredMeshBuilder {
 public:
  explicit UnstructuredMeshBuilder(std::string origin = "<mesh>");

  void add_node(double x, double y, double z);
  void add_cell(CellKind kind, const long long* nodes);
  void add_patch_face(const std::string& patch_name, const long long* nodes, int n);
  void set_default_patch(std::string name) { default_patch_ = std::move(name); }

  long long n_cells() const { return n_cells_; }

  // 内面(隣接あり)を先頭に並べた faces、patch 割当まで行い Mesh::validate() する。
  // パッチ宣言が 1 件も無く set_default_patch も無い場合、境界面は無所属となり
  // validate() が「未カバー」で失敗する(黙って通さない)。
  Mesh build();

 private:
  struct FaceCandidate {
    std::uint64_t key = 0;
    std::array<long long, 4> sorted_v{-1, -1, -1, -1};
    int n_v = 0;
    long long owner = -1, neighbour = -1;
    double area_vec[3]{}, centroid[3]{}, area = 0.0;
    double radius = 0.0;
  };
  struct PatchDecl {
    std::string name;
    std::array<long long, 4> sorted{-1, -1, -1, -1};
    int n_v = 0;
  };

  // proto が未登録なら複製を末尾へ追加し、既存ならその参照を返す(幾何は owner 側のみ採用)。
  FaceCandidate& find_or_insert_face(const FaceCandidate& proto);

  std::string origin_;
  std::vector<double> coords_;  // 節点ごとに (x, y, z) の 3 連
  long long n_cells_ = 0;
  std::vector<FaceCandidate> cands_;
  std::unordered_map<std::uint64_t, std::vector<std::size_t>> face_buckets_;
  std::vector<double> cell_volume_, cell_inv_volume_, cell_centroid_, cell_h_;
  std::vector<PatchDecl> patch_decls_;
  std::string default_patch_;
  bool built_ = false;
};

}  // namespace rans
