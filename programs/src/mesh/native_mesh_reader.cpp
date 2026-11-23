// ============================================================================
// ① 役割 (Role):
//   内部バイナリ .rmesh のバイトレベル展開(little-endian)と rans::Mesh への変換実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//   - ByteReader: 固定幅 little-endian 読み取り。ファイル末尾超えは SolverError。
//   - read_rmesh_binary(): ヘッダ整合(magic/version/nnpe) -> 寸法妥当性 ->
//     source/coords/cells/patches/bfaces を順に展開 -> 末尾残余チェック -> id 範囲検証。
//   - NativeMeshReader::build(): UnstructuredMeshBuilder に節点・HEXA_8・境界面を流し込み
//     validate() 済みの Mesh を返す(幾何は共有ビルダの補償演算)。
// ③ 対応する設計書セクション (Design Reference):
//   - docs/mesh_io_gap_20261121.md ⑦
//   - programs/tools/processing/rmesh.py write_rmesh()(レイアウトの書き手側)
// ============================================================================
#include "rans/mesh/native_mesh_reader.hpp"

#include <sys/stat.h>

#include <bit>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <string>
#include <type_traits>
#include <vector>

#include "rans/core/state.hpp"
#include "rans/mesh/unstructured_builder.hpp"

namespace rans {
namespace {

constexpr char kMagic[6] = {'R', 'M', 'E', 'S', 'H', '1'};
constexpr std::int32_t kSupportedVersion = 1;

// little-endian 固定レイアウトの読み取り器。越境読みはしない(残Byte数を都度確認)。
class ByteReader {
 public:
  ByteReader(const std::uint8_t* data, std::size_t size, const std::string& path)
      : p_(data), off_(0), size_(size), path_(path) {}

  std::size_t remaining() const { return size_ - off_; }

  template <class T>
  T pod() {
    static_assert(std::is_trivially_copyable_v<T>);
    need(sizeof(T), "scalar field");
    T v;
    std::memcpy(&v, p_ + off_, sizeof(T));
    off_ += sizeof(T);
    return v;
  }

  std::vector<char> bytes(std::size_t n, const char* what) {
    need(n, what);
    std::vector<char> out(p_ + off_, p_ + off_ + n);
    off_ += n;
    return out;
  }

  void finish() const {
    if (off_ != size_) {
      throw SolverError(ErrCode::InvalidMesh, ".rmesh has trailing bytes", path_);
    }
  }

 private:
  void need(std::size_t n, const char* what) {
    if (remaining() < n) {
      throw SolverError(ErrCode::InvalidMesh, std::string("truncated .rmesh (") + what + ")", path_);
    }
  }

  const std::uint8_t* p_;
  std::size_t off_;
  std::size_t size_;
  std::string path_;
};

}  // namespace

RawRMesh read_rmesh_binary(const std::string& path) {
  if (std::endian::native != std::endian::little) {
    throw SolverError(ErrCode::InvalidMesh, ".rmesh reader supports little-endian hosts only", path);
  }
  struct stat st;
  if (::stat(path.c_str(), &st) != 0) {
    throw SolverError(ErrCode::InvalidMesh, ".rmesh file does not exist", path);
  }
  std::ifstream fh(path, std::ios::binary);
  if (!fh) throw SolverError(ErrCode::InvalidMesh, "cannot open .rmesh", path);
  const std::size_t size = static_cast<std::size_t>(st.st_size);
  std::vector<std::uint8_t> raw(size);
  if (size > 0) fh.read(reinterpret_cast<char*>(raw.data()), static_cast<std::streamsize>(size));
  if (!fh) throw SolverError(ErrCode::InvalidMesh, "failed to read .rmesh", path);

  ByteReader r(raw.data(), size, path);
  char magic[6];
  for (int i = 0; i < 6; ++i) magic[i] = r.pod<char>();
  if (std::memcmp(magic, kMagic, 6) != 0) {
    throw SolverError(ErrCode::InvalidMesh, "bad .rmesh magic", path);
  }
  const std::int32_t version = r.pod<std::int32_t>();
  const std::int32_t nnpe = r.pod<std::int32_t>();
  const std::int32_t n_nodes32 = r.pod<std::int32_t>();
  const std::int64_t n_cells = r.pod<std::int64_t>();
  const std::int64_t n_bfaces = r.pod<std::int64_t>();
  const std::int64_t n_patches = r.pod<std::int64_t>();
  const std::int32_t src_len = r.pod<std::int32_t>();
  if (version != kSupportedVersion) {
    throw SolverError(ErrCode::InvalidMesh, "unsupported .rmesh version " + std::to_string(version), path);
  }
  if (nnpe != 8) {
    throw SolverError(ErrCode::InvalidMesh, ".rmesh nnpe must be 8 (HEXA_8)", path);
  }
  if (n_nodes32 < 8 || n_cells < 1 || n_bfaces < 1 || n_patches < 1 || src_len < 0) {
    throw SolverError(ErrCode::InvalidMesh, ".rmesh header counts are non-positive", path);
  }
  // 配列展開前に残余バイト数と照合して、壊れた寸法での巨大確保や乗算オーバーフローを防ぐ。
  const long long n_nodes = n_nodes32;
  const long long avail = static_cast<long long>(r.remaining());
  if (n_nodes > avail / 24 || n_cells > avail / 64 || n_bfaces > avail / 36) {
    throw SolverError(ErrCode::InvalidMesh, "truncated .rmesh (header counts exceed file)", path);
  }

  RawRMesh out;
  out.source.assign(r.bytes(static_cast<std::size_t>(src_len), "source string").data(),
                    static_cast<std::size_t>(src_len));

  out.coords.assign(static_cast<std::size_t>(3 * n_nodes), 0.0);
  for (double& v : out.coords) v = r.pod<double>();

  out.cells.assign(static_cast<std::size_t>(8 * n_cells), 0);
  for (long long& v : out.cells) v = r.pod<std::int64_t>();

  out.patches.reserve(static_cast<std::size_t>(n_patches));
  for (std::int64_t p = 0; p < n_patches; ++p) {
    const std::int32_t len = r.pod<std::int32_t>();
    if (len < 0) throw SolverError(ErrCode::InvalidMesh, ".rmesh patch name length is negative", path);
    const std::vector<char> name = r.bytes(static_cast<std::size_t>(len), "patch name");
    out.patches.emplace_back(name.data(), static_cast<std::size_t>(len));
  }

  out.bface_patch.reserve(static_cast<std::size_t>(n_bfaces));
  out.bface_nodes.assign(static_cast<std::size_t>(4 * n_bfaces), 0);
  for (std::int64_t b = 0; b < n_bfaces; ++b) {
    const std::int32_t pid = r.pod<std::int32_t>();
    if (pid < 0 || pid >= n_patches) {
      throw SolverError(ErrCode::InvalidMesh, ".rmesh boundary face patch index out of range", path);
    }
    out.bface_patch.push_back(pid);
    for (int i = 0; i < 4; ++i) out.bface_nodes[4 * static_cast<std::size_t>(b) + static_cast<std::size_t>(i)] = r.pod<std::int64_t>();
  }
  r.finish();

  for (long long v : out.cells) {
    if (v < 0 || v >= n_nodes) throw SolverError(ErrCode::InvalidMesh, ".rmesh cell node id out of range", path);
  }
  for (long long v : out.bface_nodes) {
    if (v < 0 || v >= n_nodes) throw SolverError(ErrCode::InvalidMesh, ".rmesh boundary node id out of range", path);
  }
  return out;
}

NativeMeshReader::NativeMeshReader(std::string path) : path_(std::move(path)) {}

Mesh NativeMeshReader::build() const {
  const RawRMesh raw = read_rmesh_binary(path_);
  UnstructuredMeshBuilder builder(path_);
  for (long long k = 0; k < raw.n_nodes(); ++k) {
    builder.add_node(raw.coords[3 * static_cast<std::size_t>(k)],
                     raw.coords[3 * static_cast<std::size_t>(k) + 1],
                     raw.coords[3 * static_cast<std::size_t>(k) + 2]);
  }
  for (long long c = 0; c < raw.n_cells(); ++c) {
    builder.add_cell(CellKind::Hex, &raw.cells[8 * static_cast<std::size_t>(c)]);
  }
  for (long long b = 0; b < raw.n_bfaces(); ++b) {
    builder.add_patch_face(raw.patches[static_cast<std::size_t>(raw.bface_patch[static_cast<std::size_t>(b)])],
                           &raw.bface_nodes[4 * static_cast<std::size_t>(b)], 4);
  }
  return builder.build();
}

}  // namespace rans
