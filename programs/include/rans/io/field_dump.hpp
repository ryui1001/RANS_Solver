// ============================================================================
// ① 役割 (Role):
//    セル・壁面・全面の三表を保存する列指向二進ダンプの公開契約。
// ② 主な公開 API・数式 (Public API & Equations):
//    write_field_dump / read_field_dump、count_wall_faces、fnv1a64。
//    residual_density = ||R/V||₂、u_tau = sqrt(tau_w/rho)、y_plus = d u_tau rho/mu_mol。
// ③ 対応する設計書セクション (Design Reference):
//    docs/architecture_design.md §4.1、解場可視化計画 Task 2（二進ダンプ）。
// ============================================================================
#pragma once
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/wall_distance.hpp"

namespace rans {
inline constexpr std::string_view kFieldDumpMagic = "RSFLD001";
inline constexpr int kFieldDumpVersion = 1;
inline constexpr int kFieldDumpHeaderBytes = 60;
inline constexpr int kFieldDumpNameBytes = 32;

struct FieldDumpFreestream {
  double p_inf = 0.0, T_inf = 0.0, rho_inf = 0.0, q_inf = 0.0;
  double gamma = 1.4, R = 287.05, mu_inf = 0.0, nu_inf = 0.0;
  double U_inf[3] = {0.0, 0.0, 0.0};
};
struct FieldDumpRun {
  long long steps = 0;
  double initial_residual_l2 = 0.0, final_residual_l2 = 0.0;
  bool converged = false, aborted = false;
  std::string abort_detail;
};
struct FieldDumpSpec {
  std::string case_name, mesh_name;
  std::vector<std::string> wall_patch_names;
  FieldDumpFreestream fs;
  FieldDumpRun run;
};
struct FieldDumpInputs {
  const Mesh* mesh = nullptr;
  const IdealGas* gas = nullptr;
  const StateField* states = nullptr;
  const WallDistanceField* wall = nullptr;
  std::span<const double> mu_mol;
  std::span<const double> mu_t;
  std::span<const Flux5> residual;
  std::span<const WallMeasure> wall_measures;
};

inline constexpr std::array<std::string_view, 20> kFieldDumpCellColumns = {
    "cell_id", "x", "y", "z", "volume", "h", "d", "d_defined", "n_wall_faces",
    "rho", "u", "v", "p", "T", "a", "mu_mol", "mu_t", "residual_density", "k", "omega"};
inline constexpr std::array<std::string_view, 10> kFieldDumpWallColumns = {
    "face_id", "cell_id", "x", "y", "z", "tau_w", "u_tau", "y_plus", "cf", "d"};
inline constexpr std::array<std::string_view, 5> kFieldDumpFaceColumns = {
    "owner", "neighbour", "area_x", "area_y", "area_z"};

// 必須セル列の NaN は拒否する。予約列 k / omega は quiet_NaN のまま保存する。
// メタ JSON の数値だけは、非有限値（NaN / ±Inf）を null として保存する。
void write_field_dump(const std::string& stem, const FieldDumpSpec& spec, const FieldDumpInputs& in);

struct FlatColumnTable {
  std::size_t n_cols = 0;
  std::size_t n_rows = 0;
  std::vector<double> data;  // column-major: col * n_rows + row

  FlatColumnTable() = default;
  FlatColumnTable(std::size_t cols, std::size_t rows)
      : n_cols(cols), n_rows(rows), data(cols * rows, 0.0) {}

  void resize(std::size_t cols, std::size_t rows) {
    n_cols = cols;
    n_rows = rows;
    data.assign(cols * rows, 0.0);
  }
  std::size_t size() const noexcept { return n_cols; }
  bool empty() const noexcept { return n_cols == 0; }
  std::span<double> operator[](std::size_t col) noexcept {
    return {data.data() + col * n_rows, n_rows};
  }
  std::span<const double> operator[](std::size_t col) const noexcept {
    return {data.data() + col * n_rows, n_rows};
  }
  std::span<const double> front() const noexcept { return (*this)[0]; }
};

struct FieldDumpFile {
  std::string meta_json;
  long long n_cells = 0, n_wall_rows = 0, n_face_rows = 0;
  std::vector<std::string> cell_columns, wall_columns, face_columns;
  FlatColumnTable cell_data;
  FlatColumnTable wall_data;
  FlatColumnTable face_data;
};
// 書式・件数・列名・checksum・行数の不整合は InvalidMesh を送出する。
FieldDumpFile read_field_dump(const std::string& stem);
std::vector<long long> count_wall_faces(const Mesh& mesh, const std::vector<std::string>& patches);
std::uint64_t fnv1a64(const char* data, std::size_t n);
}  // namespace rans
