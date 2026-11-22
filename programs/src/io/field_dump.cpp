// ============================================================================
// ① 役割 (Role):
//    FieldDump 三表の組み立て、小端二進出力、メタ JSON、および検証付き読み込み。
// ② 主な公開 API・数式 (Public API & Equations):
//    write_field_dump / read_field_dump、FNV-1a 64（列名と全列データが対象）。
//    residual_density = ||R/V||₂、y_plus = d_A1 sqrt(tau_w/rho) rho/mu_mol。
// ③ 対応する設計書セクション (Design Reference):
//    docs/architecture_design.md §4.1、解場可視化計画 Task 2（二進ダンプ）。
// ============================================================================
#include "rans/io/field_dump.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>

namespace rans {
namespace {
using Table = std::vector<std::vector<double>>;
constexpr std::uint64_t kExactIdLimit = std::uint64_t{1} << 53U;

void require(bool valid, const std::string& message) {
  if (!valid) throw SolverError(ErrCode::InvalidMesh, message, "FieldDump");
}

template <unsigned Width>
void put_uint(std::vector<char>& bytes, std::uint64_t value) {
  for (unsigned i = 0; i < Width; ++i) {
    bytes.push_back(std::bit_cast<char>(static_cast<unsigned char>(value & 0xffU)));
    value >>= 8U;
  }
}

std::uint64_t get_uint(std::span<const char> bytes, std::size_t& offset, unsigned width) {
  require(offset <= bytes.size() && width <= bytes.size() - offset, "二進データが途中で終了しました");
  std::uint64_t value = 0;
  for (unsigned i = 0; i < width; ++i) {
    value |= static_cast<std::uint64_t>(static_cast<unsigned char>(bytes[offset++])) << (8 * i);
  }
  return value;
}

std::vector<char> read_bytes(const std::string& path) {
  std::ifstream file(path, std::ios::binary | std::ios::ate);
  require(file.good(), "ファイルを開けません: " + path);
  const auto length = file.tellg();
  require(length >= 0, "ファイル長を取得できません: " + path);
  std::vector<char> bytes(static_cast<std::size_t>(length));
  file.seekg(0);
  file.read(bytes.data(), static_cast<std::streamsize>(bytes.size()));
  require(file.good(), "ファイルを読み込めません: " + path);
  return bytes;
}

std::vector<long long> wall_face_ids(const Mesh& mesh, const std::vector<std::string>& patches) {
  require(mesh.n_cells >= 0 && static_cast<std::uint64_t>(mesh.n_cells) < kExactIdLimit,
          "セル数が範囲外です");
  std::vector<long long> ids;
  std::vector<bool> seen(mesh.faces.size(), false);
  for (const auto& name : patches) {
    const BoundaryPatch* patch = mesh.find_patch(name);
    require(patch != nullptr, "壁 patch がありません: " + name);
    for (long long id : patch->face_ids) {
      require(id >= mesh.n_interior_faces && id >= 0 &&
                  static_cast<std::size_t>(id) < mesh.faces.size(), "壁面 id が範囲外です");
      const auto f = static_cast<std::size_t>(id);
      require(!seen[f], "壁面の指定が重複しています");
      const FaceGeom& face = mesh.faces[f];
      require(face.neighbour == -1 && face.owner >= 0 && face.owner < mesh.n_cells,
              "壁面の接続が不正です");
      seen[f] = true;
      ids.push_back(id);
    }
  }
  return ids;
}

void validate_inputs(const FieldDumpInputs& in) {
  require(in.mesh && in.gas && in.states && in.wall, "入力ポインタが未設定です");
  const Mesh& mesh = *in.mesh;
  require(mesh.n_cells >= 0 && static_cast<std::uint64_t>(mesh.n_cells) < kExactIdLimit,
          "セル数が範囲外です");
  const auto n = static_cast<std::size_t>(mesh.n_cells);
  require(in.states->size() == n && in.mu_mol.size() == n && in.mu_t.size() == n &&
              in.residual.size() == n && in.wall->n_cells == mesh.n_cells &&
              in.wall->distance.size() == n && in.wall->defined.size() == n &&
              mesh.cell_volume.size() == n && mesh.cell_inv_volume.size() == n &&
              mesh.cell_h.size() == n && mesh.cell_centroid.size() == 3 * n,
          "セル入力の件数が一致しません");
  require(mesh.n_interior_faces >= 0 && mesh.n_boundary_faces >= 0 &&
              static_cast<std::uint64_t>(mesh.n_interior_faces) <= mesh.faces.size() &&
              static_cast<std::uint64_t>(mesh.n_boundary_faces) ==
                  mesh.faces.size() - static_cast<std::size_t>(mesh.n_interior_faces) &&
              mesh.faces.size() < kExactIdLimit, "面入力の件数が一致しません");
  for (std::size_t f = 0; f < mesh.faces.size(); ++f) {
    const FaceGeom& face = mesh.faces[f];
    require(face.owner >= 0 && face.owner < mesh.n_cells, "面 owner が範囲外です");
    const bool interior = f < static_cast<std::size_t>(mesh.n_interior_faces);
    require(interior ? face.neighbour >= 0 && face.neighbour < mesh.n_cells
                     : face.neighbour == -1, "面 neighbour が範囲外です");
  }
}

std::string json_string(std::string_view value) {
  std::ostringstream os;
  os << '"';
  for (unsigned char c : value) {
    if (c == '"' || c == '\\') os << '\\' << static_cast<char>(c);
    else if (c < 0x20) os << "\\u00" << std::hex << std::setw(2) << std::setfill('0')
                          << static_cast<unsigned>(c);
    else os << static_cast<char>(c);
  }
  os << '"';
  return os.str();
}

// メタだけの契約。二進表の NaN 検証・保存には適用しない。
struct JsonNumber { double value; };
std::ostream& operator<<(std::ostream& os, JsonNumber number) {
  if (std::isfinite(number.value)) return os << number.value;
  return os << "null";
}

template <class Names>
void json_names(std::ostream& os, const Names& names) {
  os << '[';
  const char* separator = "";
  for (const auto& name : names) {
    os << separator << json_string(name);
    separator = ",";
  }
  os << ']';
}

std::string metadata(const FieldDumpSpec& spec, const FieldDumpInputs& in,
                     const Table& walls, double residual_l2) {
  const auto& fs = spec.fs;
  const auto& run = spec.run;
  const auto& wall = *in.wall;
  std::ostringstream os;
  os.imbue(std::locale::classic());
  os << std::setprecision(std::numeric_limits<double>::max_digits10) << std::boolalpha
     << "{\n\"schema_version\":1,\n\"case\":" << json_string(spec.case_name)
     << ",\n\"mesh\":" << json_string(spec.mesh_name) << ",\n\"wall_patches\":";
  json_names(os, spec.wall_patch_names);
  os << ",\n\"n_cells\":" << in.mesh->n_cells << ",\n\"n_wall_rows\":" << walls.front().size()
     << ",\n\"n_face_rows\":" << in.mesh->faces.size() << ",\n\"columns\":{\"cell\":";
  json_names(os, kFieldDumpCellColumns);
  os << ",\"wall\":";
  json_names(os, kFieldDumpWallColumns);
  os << ",\"face\":";
  json_names(os, kFieldDumpFaceColumns);
  os << "},\n\"freestream\":{\"p_inf\":" << JsonNumber{fs.p_inf} << ",\"T_inf\":" << JsonNumber{fs.T_inf}
     << ",\"rho_inf\":" << JsonNumber{fs.rho_inf} << ",\"q_inf\":" << JsonNumber{fs.q_inf}
     << ",\"gamma\":" << JsonNumber{fs.gamma} << ",\"R\":" << JsonNumber{fs.R}
     << ",\"mu_inf\":" << JsonNumber{fs.mu_inf} << ",\"nu_inf\":" << JsonNumber{fs.nu_inf}
     << ",\"U_inf\":[" << JsonNumber{fs.U_inf[0]} << ',' << JsonNumber{fs.U_inf[1]} << ','
     << JsonNumber{fs.U_inf[2]} << "]},\n\"run\":{\"steps\":" << run.steps
     << ",\"initial_residual_l2\":" << JsonNumber{run.initial_residual_l2}
     << ",\"final_residual_l2\":" << JsonNumber{run.final_residual_l2}
     << ",\"converged\":" << run.converged << ",\"aborted\":" << run.aborted
     << ",\"abort_detail\":" << json_string(run.abort_detail)
     << "},\n\"dump\":{\"residual_l2_of_field\":" << JsonNumber{residual_l2}
     << ",\"d_min\":" << JsonNumber{wall.d_min} << ",\"d_max\":" << JsonNumber{wall.d_max}
     << ",\"n_undefined\":" << wall.n_undefined << ",\"n_wall_faces\":"
     << wall.n_wall_faces << "}\n}\n";
  return os.str();
}

template <std::size_t N>
void put_names(std::vector<char>& bytes, const std::array<std::string_view, N>& names) {
  for (const auto name : names) {
    bytes.insert(bytes.end(), name.begin(), name.end());
    bytes.insert(bytes.end(), kFieldDumpNameBytes - name.size(), '\0');
  }
}

void put_table(std::vector<char>& bytes, const Table& table) {
  for (const auto& column : table) {
    for (double value : column) put_uint<8>(bytes, std::bit_cast<std::uint64_t>(value));
  }
}

template <std::size_t N>
std::vector<std::string> get_names(std::span<const char> bytes, std::size_t& offset,
                                 const std::array<std::string_view, N>& expected) {
  std::vector<std::string> names;
  for (const auto name : expected) {
    require(offset <= bytes.size() && kFieldDumpNameBytes <= bytes.size() - offset,
            "列名ブロックが途中で終了しました");
    const std::string_view block(bytes.data() + offset, kFieldDumpNameBytes);
    require(block.substr(0, name.size()) == name &&
                std::all_of(block.begin() + static_cast<std::ptrdiff_t>(name.size()), block.end(),
                            [](char c) { return c == '\0'; }), "列名または列順が一致しません");
    names.emplace_back(name);
    offset += kFieldDumpNameBytes;
  }
  return names;
}

Table get_table(std::span<const char> bytes, std::size_t& offset, std::size_t columns,
                long long rows) {
  Table table(columns, std::vector<double>(static_cast<std::size_t>(rows)));
  for (auto& column : table) {
    for (double& value : column) value = std::bit_cast<double>(get_uint(bytes, offset, 8));
  }
  return table;
}
}  // namespace

std::uint64_t fnv1a64(const char* data, std::size_t n) {
  std::uint64_t hash = 14695981039346656037ULL;
  for (std::size_t i = 0; i < n; ++i) {
    hash ^= static_cast<unsigned char>(data[i]);
    hash *= 1099511628211ULL;
  }
  return hash;
}

std::vector<long long> count_wall_faces(const Mesh& mesh, const std::vector<std::string>& patches) {
  const auto ids = wall_face_ids(mesh, patches);
  std::vector<long long> counts(static_cast<std::size_t>(mesh.n_cells), 0);
  for (long long id : ids) ++counts[static_cast<std::size_t>(mesh.faces[static_cast<std::size_t>(id)].owner)];
  return counts;
}

void write_field_dump(const std::string& stem, const FieldDumpSpec& spec, const FieldDumpInputs& in) {
  validate_inputs(in);
  const Mesh& mesh = *in.mesh;
  const auto ids = wall_face_ids(mesh, spec.wall_patch_names);
  const auto counts = count_wall_faces(mesh, spec.wall_patch_names);
  const auto n = static_cast<std::size_t>(mesh.n_cells);
  Table cells(20, std::vector<double>(n));
  Table walls(10, std::vector<double>(ids.size()));
  Table faces(5, std::vector<double>(mesh.faces.size()));
  double residual_sum2 = 0.0;
  for (std::size_t c = 0; c < n; ++c) {
    const Primitive q = in.gas->to_primitive((*in.states)[c], static_cast<long long>(c));
    const Flux5& r = in.residual[c];
    const double inv = mesh.cell_inv_volume[c];
    const double m = r.mass * inv, x = r.mx * inv, y = r.my * inv;
    const double z = r.mz * inv, e = r.energy * inv;
    const double density = std::sqrt(m * m + x * x + y * y + z * z + e * e);
    const std::array<double, 20> row{
        static_cast<double>(c), mesh.cell_centroid[3 * c], mesh.cell_centroid[3 * c + 1],
        mesh.cell_centroid[3 * c + 2], mesh.cell_volume[c], mesh.cell_h[c], in.wall->distance[c],
        static_cast<double>(in.wall->defined[c]), static_cast<double>(counts[c]),
        q.rho, q.u, q.v, q.p, q.T, q.a, in.mu_mol[c], in.mu_t[c], density,
        std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN()};
    for (std::size_t k = 0; k < row.size(); ++k) cells[k][c] = row[k];
    residual_sum2 += mesh.cell_volume[c] * density * density;
  }
  // 検証を別ループに置き、予約列に手を加えない。
  for (std::size_t k = 0; k < 18; ++k) {
    for (double value : cells[k]) {
      if (std::isnan(value)) throw SolverError(ErrCode::NonFiniteState, "必須セル列に NaN があります");
    }
  }
  std::vector<const WallMeasure*> measures(mesh.faces.size(), nullptr);
  for (const WallMeasure& measure : in.wall_measures) {
    require(measure.face >= 0 && static_cast<std::size_t>(measure.face) < measures.size(),
            "壁面計測値の face が範囲外です");
    const auto f = static_cast<std::size_t>(measure.face);
    require(measures[f] == nullptr, "壁面計測値が重複しています");
    measures[f] = &measure;
  }
  for (long long id : ids) {
    const auto f = static_cast<std::size_t>(id);
    const auto c = static_cast<std::size_t>(mesh.faces[f].owner);
    require(measures[f] != nullptr, "指定壁面の計測値がありません");
    require(in.wall->defined[c] != 0 && in.wall->distance[c] != kWallDistanceUndefined,
            "壁面 owner の A1 壁距離が未定義です");
  }
  for (std::size_t row = 0; row < ids.size(); ++row) {
    const auto f = static_cast<std::size_t>(ids[row]);
    const FaceGeom& face = mesh.faces[f];
    const auto c = static_cast<std::size_t>(face.owner);
    const double tau = measures[f]->tau_t, d = in.wall->distance[c];
    const double rho = cells[9][c], u_tau = std::sqrt(tau / rho);
    const std::array<double, 10> values{static_cast<double>(ids[row]), static_cast<double>(face.owner),
        face.centroid[0], face.centroid[1], face.centroid[2], tau, u_tau,
        d * u_tau * rho / in.mu_mol[c], tau / spec.fs.q_inf, d};
    for (std::size_t k = 0; k < values.size(); ++k) walls[k][row] = values[k];
  }
  for (std::size_t f = 0; f < mesh.faces.size(); ++f) {
    const FaceGeom& face = mesh.faces[f];
    faces[0][f] = static_cast<double>(face.owner);
    faces[1][f] = static_cast<double>(face.neighbour);
    for (std::size_t k = 0; k < 3; ++k) faces[k + 2][f] = face.area_vec[k];
  }
  std::vector<char> payload;
  put_names(payload, kFieldDumpCellColumns);
  put_names(payload, kFieldDumpWallColumns);
  put_names(payload, kFieldDumpFaceColumns);
  put_table(payload, cells);
  put_table(payload, walls);
  put_table(payload, faces);
  std::vector<char> bytes(kFieldDumpMagic.begin(), kFieldDumpMagic.end());
  put_uint<4>(bytes, kFieldDumpVersion);
  put_uint<4>(bytes, ids.empty() ? 0 : 1);
  put_uint<8>(bytes, n);
  put_uint<8>(bytes, ids.size());
  put_uint<8>(bytes, mesh.faces.size());
  put_uint<4>(bytes, cells.size());
  put_uint<4>(bytes, walls.size());
  put_uint<4>(bytes, faces.size());
  put_uint<8>(bytes, fnv1a64(payload.data(), payload.size()));
  bytes.insert(bytes.end(), payload.begin(), payload.end());
  const std::string path = stem + ".rsfld";
  std::FILE* file = std::fopen(path.c_str(), "wb");
  require(file != nullptr, "ファイルを開けません: " + path);
  const std::size_t written = std::fwrite(bytes.data(), 1, bytes.size(), file);
  const int closed = std::fclose(file);
  require(written == bytes.size() && closed == 0, "二進ファイルを書き込めません: " + path);
  std::ofstream meta(path + ".meta.json");
  meta << metadata(spec, in, walls, std::sqrt(residual_sum2));
  meta.close();
  require(!meta.fail(), "メタ JSON を書き込めません: " + path);
}

FieldDumpFile read_field_dump(const std::string& stem) {
  const auto bytes = read_bytes(stem + ".rsfld");
  require(bytes.size() >= kFieldDumpHeaderBytes, "ヘッダが途中で終了しました");
  require(std::string_view(bytes.data(), 8) == kFieldDumpMagic, "magic が一致しません");
  std::size_t offset = 8;
  require(get_uint(bytes, offset, 4) == kFieldDumpVersion, "version が一致しません");
  const auto flags = get_uint(bytes, offset, 4);
  std::array<long long, 3> rows{};
  for (auto& count : rows) {
    const auto value = get_uint(bytes, offset, 8);
    require(value < kExactIdLimit, "行数が範囲外です");
    count = static_cast<long long>(value);
  }
  require((flags & 1U) == (rows[1] > 0 ? 1U : 0U), "flags と壁面行数が一致しません");
  const std::array<std::size_t, 3> columns{20, 10, 5};
  for (const auto count : columns) require(get_uint(bytes, offset, 4) == count, "列数が一致しません");
  const auto checksum = get_uint(bytes, offset, 8);
  require(checksum == fnv1a64(bytes.data() + offset, bytes.size() - offset), "checksum が一致しません");
  constexpr std::size_t name_bytes = std::size_t{20 + 10 + 5} * kFieldDumpNameBytes;
  require(bytes.size() - offset >= name_bytes, "列名ブロックが不足しています");
  std::size_t remaining = bytes.size() - offset - name_bytes;
  for (std::size_t i = 0; i < rows.size(); ++i) {
    const auto count = static_cast<std::size_t>(rows[i]);
    require(count <= remaining / (columns[i] * 8), "データ行が不足しています");
    remaining -= count * columns[i] * 8;
  }
  require(remaining == 0, "末尾に余剰データがあります");
  FieldDumpFile out;
  out.n_cells = rows[0]; out.n_wall_rows = rows[1]; out.n_face_rows = rows[2];
  out.cell_columns = get_names(bytes, offset, kFieldDumpCellColumns);
  out.wall_columns = get_names(bytes, offset, kFieldDumpWallColumns);
  out.face_columns = get_names(bytes, offset, kFieldDumpFaceColumns);
  out.cell_data = get_table(bytes, offset, 20, rows[0]);
  out.wall_data = get_table(bytes, offset, 10, rows[1]);
  out.face_data = get_table(bytes, offset, 5, rows[2]);
  const auto meta = read_bytes(stem + ".rsfld.meta.json");
  out.meta_json.assign(meta.begin(), meta.end());
  return out;
}
}  // namespace rans
