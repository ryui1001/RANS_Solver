// ============================================================================
// ① 役割 (Role):
//   内部バイナリ .rmesh 経路(NativeMeshReader + UnstructuredMeshBuilder 共有化)の
//   統合 Gate テスト(tasks 2.6)。CGNS 経路の回帰は s1_mesh_gate が引き続き見る。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//   - 合成 2 列箱格子(.rmesh バイト列をこの場で書く): 体積・重心・面数・patch 割当・
//     閉合(Mesh::validate)・壁距離(平面壁で厳密 0.5)
//   - 破損ファイルの拒否: magic / version / nnpe / 切り詰め / 末尾残余 / patch index /
//     節点 id 超過 / 負体巻 / patch 宣言が実在しない面 / 未カバー境界面
// ③ 対応する設計書セクション (Design Reference):
//   - openspec/changes/s6-turbulence-2d/tasks.md 2.6
//   - docs/mesh_io_gap_20261121.md ⑦(.rmesh レイアウト)
// ============================================================================
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "rans/core/state.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/native_mesh_reader.hpp"
#include "rans/mesh/wall_distance.hpp"

#define GATE_CHECK(cond)                                                     \
  do {                                                                       \
    if (!(cond)) {                                                           \
      std::cerr << "FAIL at " << __FILE__ << ":" << __LINE__ << ": " #cond   \
                << "\n";                                                     \
      std::exit(1);                                                          \
    }                                                                        \
  } while (0)

namespace {

const char* kTmp = "s6_rmesh_gate_tmp.rmesh";

void put32(std::ofstream& f, std::int32_t v) { f.write(reinterpret_cast<const char*>(&v), 4); }
void put64(std::ofstream& f, std::int64_t v) { f.write(reinterpret_cast<const char*>(&v), 8); }
void putd(std::ofstream& f, double v) { f.write(reinterpret_cast<const char*>(&v), 8); }

// 2 列の単位立方(1x2x1)。Python の extrude_2d と同じ HEXA_8 節点順(下面 CCW + 真上)。
//   id: 0(0,0,0) 1(1,0,0) 2(1,1,0) 3(0,1,0) 4..7 = z=1 側
//       8(2,0,0) 9(2,1,0) 10(2,1,1) 11(2,0,1)
std::vector<double> box_coords() {
  return {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1,
          2, 0, 0, 2, 1, 0, 2, 1, 1, 2, 0, 1};
}

std::vector<std::int64_t> box_cells() {
  return {0, 1, 2, 3, 4, 5, 6, 7, 1, 8, 9, 2, 5, 11, 10, 6};
}

// patch 名 -> 境界面の頂点組(4 個)。winding は正準順(Python の書き出しと同じ想定)。
struct Decl { const char* patch; std::int64_t v[4]; };

std::vector<Decl> box_bfaces() {
  return {
      {"xmin", {0, 3, 7, 4}},
      {"xmax", {8, 9, 10, 11}},
      {"ymin", {0, 1, 5, 4}},
      {"ymin", {1, 8, 11, 5}},
      {"ymax", {3, 2, 6, 7}},
      {"ymax", {2, 9, 10, 6}},
      {"zmin", {0, 3, 2, 1}},
      {"zmin", {1, 2, 9, 8}},
      {"zmax", {4, 5, 6, 7}},
      {"zmax", {5, 11, 10, 6}},
  };
}

void write_rmesh(const std::string& path, const std::vector<double>& coords,
                 const std::vector<std::int64_t>& cells, const std::vector<std::string>& patches,
                 const std::vector<Decl>& bfaces) {
  std::ofstream f(path, std::ios::binary | std::ios::trunc);
  f.write("RMESH1", 6);
  put32(f, 1);                                              // version
  put32(f, 8);                                              // nnpe
  put32(f, static_cast<std::int32_t>(coords.size() / 3));   // n_nodes
  put64(f, static_cast<std::int64_t>(cells.size() / 8));    // n_cells
  put64(f, static_cast<std::int64_t>(bfaces.size()));       // n_bfaces
  put64(f, static_cast<std::int64_t>(patches.size()));      // n_patches
  put32(f, 7);                                              // src_len
  f.write("s6-gate.", 7);                                   // source
  for (double v : coords) putd(f, v);
  for (std::int64_t v : cells) put64(f, v);
  for (const std::string& name : patches) {
    put32(f, static_cast<std::int32_t>(name.size()));
    f.write(name.data(), static_cast<std::streamsize>(name.size()));
  }
  for (const Decl& b : bfaces) {
    auto it = std::find(patches.begin(), patches.end(), std::string(b.patch));
    put32(f, static_cast<std::int32_t>(it - patches.begin()));
    for (int i = 0; i < 4; ++i) put64(f, b.v[i]);
  }
  GATE_CHECK(f.good());
  f.close();
}

// 上の既定内容で一時ファイルを作り、指定 lambda で 1  byte だけ壊して読むヘルパ。
template <class F>
void expect_reject(F&& tamper) {
  write_rmesh(kTmp, box_coords(), box_cells(), {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"},
              box_bfaces());
  tamper();
  bool caught = false;
  try {
    (void)rans::NativeMeshReader(kTmp).build();
  } catch (const rans::SolverError&) {
    caught = true;
  }
  GATE_CHECK(caught);
}

void tamper_bytes(std::size_t offset, const void* data, std::size_t n) {
  std::FILE* fh = std::fopen(kTmp, "r+b");
  GATE_CHECK(fh != nullptr);
  GATE_CHECK(std::fseek(fh, static_cast<long>(offset), SEEK_SET) == 0);
  GATE_CHECK(std::fwrite(data, 1, n, fh) == n);
  std::fclose(fh);
}

// ファイルレイアウト(既定の箱格子): magic6 + header40 + source7 + coords + cells + 名前表。
constexpr std::size_t kHeadBytes = 6 + 40 + 7;
constexpr std::size_t kCoordsBytes = sizeof(double) * 3 * 12;  // 12 節点
constexpr std::size_t kCellsBytes = sizeof(std::int64_t) * 8 * 2;  // 2 セル

std::size_t bfaces_offset() {
  std::size_t off = kHeadBytes + kCoordsBytes + kCellsBytes;
  for (const char* name : {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"}) {
    off += sizeof(std::int32_t) + std::strlen(name);
  }
  return off;
}

}  // namespace

int main() {
  using namespace rans;
  static_assert(std::endian::native == std::endian::little, "gate assumes little-endian host");
  const std::vector<std::string> patches = {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"};

  // 1. 正常系: 2 列箱格子の幾何・面 census・patch 割当・validate 閉合
  write_rmesh(kTmp, box_coords(), box_cells(), patches, box_bfaces());
  Mesh mesh = NativeMeshReader(kTmp).build();
  GATE_CHECK(mesh.n_cells == 2);
  GATE_CHECK(mesh.n_interior_faces == 1);
  GATE_CHECK(mesh.n_boundary_faces == 10);
  GATE_CHECK(std::fabs(mesh.cell_volume[0] - 1.0) < 1e-13);
  GATE_CHECK(std::fabs(mesh.cell_volume[1] - 1.0) < 1e-13);
  GATE_CHECK(std::fabs(mesh.cell_centroid[3] - 1.5) < 1e-13 &&
             std::fabs(mesh.cell_centroid[4] - 0.5) < 1e-13);
  GATE_CHECK(mesh.patches.size() == 6);
  for (const BoundaryPatch& p : mesh.patches) {
    const long long want = (p.name == "xmin" || p.name == "xmax") ? 1 : 2;
    GATE_CHECK(static_cast<long long>(p.face_ids.size()) == want);
  }
  {
    const FaceGeom& f = mesh.faces[0];  // 内面は x=1 平面、owner=cell0
    GATE_CHECK(f.owner == 0 && f.neighbour == 1);
    GATE_CHECK(std::fabs(f.area - 1.0) < 1e-13);
    GATE_CHECK(std::fabs(std::fabs(f.normal[0]) - 1.0) < 1e-13);
    GATE_CHECK(f.d_owner > 0.49 && f.d_owner < 0.51);
    GATE_CHECK(f.d_neighbour > 0.49 && f.d_neighbour < 0.51);
  }

  // 2. 壁距離: 平面壁(ymin)で全セル d = セル中心 y = 0.5(機械精度)
  {
    WallDistanceSpec spec;
    spec.wall_patch_names = {"ymin"};
    WallDistance engine(spec);
    const WallDistanceField& field = engine.compute(mesh);
    GATE_CHECK(field.n_wall_faces == 2);
    GATE_CHECK(field.all_defined());
    for (long long c = 0; c < mesh.n_cells; ++c) {
      GATE_CHECK(std::fabs(field.distance[static_cast<std::size_t>(c)] - 0.5) < 1e-12);
    }
  }

  // 3. 破損ファイルはすべて SolverError(read_rmesh_binary / builder)
  expect_reject([] { tamper_bytes(0, "RMESX1", 6); });                    // magic
  expect_reject([] {
    const std::int32_t v = 2;
    tamper_bytes(6, &v, 4);                                               // version
  });
  expect_reject([] {
    const std::int32_t v = 4;
    tamper_bytes(6 + 4, &v, 4);                                           // nnpe
  });
  expect_reject([] {                                                      // 切り詰め
    std::ifstream in(kTmp, std::ios::binary);
    std::vector<char> buf((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    std::ofstream out(kTmp, std::ios::binary | std::ios::trunc);
    out.write(buf.data(), static_cast<std::streamsize>(buf.size() - 8));
  });
  expect_reject([] {                                                      // 末尾残余
    std::ofstream out(kTmp, std::ios::binary | std::ios::app);
    out.write("XXXX", 4);
  });
  expect_reject([] {                                                      // patch index 超過
    const std::int32_t bad = 42;
    tamper_bytes(bfaces_offset(), &bad, 4);
  });
  expect_reject([] {                                                      // 節点 id 超過(セル内)
    const std::size_t off = kHeadBytes + kCoordsBytes + 8;                // cell0 の 2 番目の頂点
    const std::int64_t bad = 999;
    tamper_bytes(off, &bad, 8);
  });
  expect_reject([] {  // 負体積: cell0 の節点順を反転(全 id は妥当、winding だけ壊す)
    const std::int64_t flipped[8] = {1, 0, 3, 2, 5, 4, 7, 6};
    tamper_bytes(kHeadBytes + kCoordsBytes, flipped, sizeof(flipped));
  });

  // 4. 宣言不整合: 実在しない面 / 未カバー境界面は黙って通さない
  {
    std::vector<Decl> bad = box_bfaces();
    bad[0].v[3] = 9;  // (0,3,7,9) はどのセルの面でもない
    bool caught = false;
    try {
      write_rmesh(kTmp, box_coords(), box_cells(), patches, bad);
      (void)NativeMeshReader(kTmp).build();
    } catch (const SolverError&) {
      caught = true;
    }
    GATE_CHECK(caught);
  }
  {
    std::vector<Decl> fewer = box_bfaces();
    fewer.erase(fewer.begin() + 6);  // zmin 宣言 1 枚不足 -> validate が未カバーを検出
    bool caught = false;
    try {
      write_rmesh(kTmp, box_coords(), box_cells(), patches, fewer);
      (void)NativeMeshReader(kTmp).build();
    } catch (const SolverError&) {
      caught = true;
    }
    GATE_CHECK(caught);
  }

  std::remove(kTmp);
  std::cout << "s6_rmesh_gate: ALL PASS\n";
  return 0;
}
