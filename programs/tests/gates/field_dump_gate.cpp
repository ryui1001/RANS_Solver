// ============================================================================
// ① 役割 (Role):
//    FieldDump の三表二進書式と、ソルバが供給する場の保存を検査する統合 Gate。
// ② 主な公開 API・数式 (Public API & Equations):
//    write_field_dump / read_field_dump、sqrt(Σ V residual_density²) = residual L2。
// ③ 対応する設計書セクション (Design Reference):
//    docs/architecture_design.md §4.1、解場可視化計画 Task 2（二進ダンプ）。
// ============================================================================
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <memory>
#include <set>
#include <string>
#include <vector>

#include "rans/bc/farfield_bc.hpp"
#include "rans/bc/wall_bc.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/io/field_dump.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/flat_plate_generator.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/solver/solver.hpp"
#include "rans/time/lusgs_integrator.hpp"

namespace {
std::vector<std::string> g_cases;

void check(bool passed, const char* expression, int line) {
  if (!passed) {
    std::cerr << "FAIL at " << __FILE__ << ':' << line << ": " << expression << '\n';
    std::exit(1);
  }
}
#define GATE_CHECK(cond) check((cond), #cond, __LINE__)

void report(const std::string& name) {
  g_cases.push_back(name);
  std::cout << "  " << name << ": PASS\n";
}

template <class Action>
bool rejects(Action&& action, rans::ErrCode code = rans::ErrCode::InvalidMesh) {
  try {
    action();
  } catch (const rans::SolverError& error) {
    return error.code == code;
  }
  return false;
}

template <unsigned Width>
std::uint64_t raw_uint(const std::vector<char>& bytes, std::size_t offset) {
  std::uint64_t value = 0;
  for (unsigned i = 0; i < Width; ++i) {
    value += static_cast<std::uint64_t>(static_cast<unsigned char>(bytes.at(offset + i))) << (8U * i);
  }
  return value;
}

void check_binary_contract(const std::string& stem, const rans::Mesh& mesh, std::size_t wall_rows) {
  using namespace rans;
  std::ifstream binary(stem + ".rsfld", std::ios::binary);
  GATE_CHECK(binary.good());
  const std::vector<char> bytes{std::istreambuf_iterator<char>(binary), {}};
  binary.close();
  GATE_CHECK(bytes.size() == std::size_t{60} + std::size_t{35} * 32 +
                            (std::size_t{20} * 96 + 10 * wall_rows + 5 * mesh.faces.size()) * 8);
  GATE_CHECK(std::string(bytes.data(), 8) == "RSFLD001");
  GATE_CHECK(raw_uint<4>(bytes, 8) == 1 && raw_uint<4>(bytes, 12) == 1);
  GATE_CHECK(raw_uint<8>(bytes, 16) == 96 && raw_uint<8>(bytes, 24) == wall_rows);
  GATE_CHECK(raw_uint<8>(bytes, 32) == mesh.faces.size());
  GATE_CHECK(raw_uint<4>(bytes, 40) == 20 && raw_uint<4>(bytes, 44) == 10);
  GATE_CHECK(raw_uint<4>(bytes, 48) == 5);
  GATE_CHECK(fnv1a64("hello", 5) == 0xa430d84680aabd0bULL);
  GATE_CHECK(raw_uint<8>(bytes, 52) == fnv1a64(bytes.data() + 60, bytes.size() - 60));
  GATE_CHECK(std::string(bytes.data() + 60, 7) == "cell_id");
  GATE_CHECK(std::bit_cast<double>(raw_uint<8>(bytes, 60 + 35 * 32)) == 0.0);

  const auto reject_corruption = [&](std::vector<char> damaged, bool rehash) {
    if (rehash) {
      const auto hash = fnv1a64(damaged.data() + 60, damaged.size() - 60);
      for (unsigned i = 0; i < 8; ++i) {
        damaged[52 + i] = std::bit_cast<char>(static_cast<unsigned char>((hash >> (8U * i)) & 0xffU));
      }
    }
    std::ofstream output(stem + ".rsfld", std::ios::binary);
    output.write(damaged.data(), static_cast<std::streamsize>(damaged.size()));
    output.close();
    GATE_CHECK(!output.fail());
    GATE_CHECK(rejects([&] { (void)read_field_dump(stem); }));
  };
  // ヘッダの各項目は checksum の対象外でも検証される。
  for (std::size_t offset : {0U, 8U, 12U, 16U, 24U, 32U, 40U, 44U, 48U}) {
    auto damaged = bytes;
    damaged[offset] = std::bit_cast<char>(static_cast<unsigned char>(
        static_cast<unsigned char>(damaged[offset]) ^ 1U));
    reject_corruption(std::move(damaged), false);
  }
  auto damaged = bytes;
  damaged[23] = std::bit_cast<char>(static_cast<unsigned char>(0xffU));
  reject_corruption(std::move(damaged), false);
  damaged = bytes;
  damaged.resize(59);
  reject_corruption(std::move(damaged), false);
  damaged = bytes;
  damaged.pop_back();
  reject_corruption(std::move(damaged), true);
  damaged = bytes;
  damaged.push_back('\0');
  reject_corruption(std::move(damaged), true);
  for (std::size_t offset : {60U, 91U, 700U, 1020U}) {
    damaged = bytes;
    damaged[offset] = 'X';
    reject_corruption(std::move(damaged), true);
  }
  std::ofstream restore(stem + ".rsfld", std::ios::binary);
  restore.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
  restore.close();
  GATE_CHECK(!restore.fail());
  GATE_CHECK(read_field_dump(stem).n_cells == 96);
}

void check_corner_distance(const std::string& stem, const rans::IdealGas& gas,
                           const rans::FieldDumpSpec& plate_spec, const rans::Conservative& state) {
  using namespace rans;
  // xmin 面への距離 2、ymin 面への距離 0.5。A1 はどちらの壁面行でも 0.5。
  const Mesh corner = BoxMeshGenerator({.nx = 1, .ny = 1, .nz = 1,
                                        .lx = 4.0, .ly = 1.0, .lz = 1.0}).build();
  FieldDumpSpec spec = plate_spec;
  spec.wall_patch_names = {"xmin", "ymin"};
  WallDistance wall({.wall_patch_names = spec.wall_patch_names});
  const WallDistanceField& distance = wall.compute(corner);
  const StateField states{state};
  // 非零の渦粘性を与えても y_plus の分母は分子粘性だけ。
  const std::vector<double> mol{plate_spec.fs.mu_inf}, turb{7.0 * plate_spec.fs.mu_inf};
  // 体積 4 で割ると (1,2,3,4,5)。平板では零になる成分も独立に検査する。
  const std::vector<Flux5> residual{{4.0, 8.0, 12.0, 16.0, 20.0}};
  std::vector<WallMeasure> measures;
  measures.reserve(spec.wall_patch_names.size());
  for (const auto& name : spec.wall_patch_names) {
    measures.push_back({.face = corner.find_patch(name)->face_ids[0], .tau_t = 2.0});
  }
  FieldDumpInputs in{&corner, &gas, &states, &distance, mol, turb, residual, measures};
  write_field_dump(stem, spec, in);
  const auto dump = read_field_dump(stem);
  GATE_CHECK(dump.n_cells == 1 && dump.n_wall_rows == 2);
  GATE_CHECK(dump.cell_data[17][0] == std::sqrt(55.0));
  GATE_CHECK(dump.wall_data[9][0] == 0.5 && dump.wall_data[9][1] == 0.5);
  GATE_CHECK(corner.faces[static_cast<std::size_t>(measures[0].face)].d_owner == 2.0);
  for (std::size_t row = 0; row < measures.size(); ++row) {
    GATE_CHECK(dump.wall_data[9][row] == dump.cell_data[6][0]);
    const double expected = 0.5 * std::sqrt(2.0 / state.rho) * state.rho / mol[0];
    GATE_CHECK(dump.wall_data[7][row] == expected);
  }
  WallDistanceField undefined = distance;
  undefined.defined[0] = 0;
  undefined.distance[0] = kWallDistanceUndefined;
  undefined.n_undefined = 1;
  in.wall = &undefined;
  GATE_CHECK(rejects([&] { write_field_dump(stem, spec, in); }));
  // defined との不整合があっても sentinel を壁表へ出さない。
  undefined.defined[0] = 1;
  GATE_CHECK(rejects([&] { write_field_dump(stem, spec, in); }));
  GATE_CHECK(wall.compute_calls() == 1);
  std::filesystem::remove(stem + ".rsfld");
  std::filesystem::remove(stem + ".rsfld.meta.json");
}

std::string check_aborted_metadata(const std::string& stem, rans::FieldDumpSpec spec,
                                   rans::FieldDumpInputs in) {
  using namespace rans;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  spec.fs = {nan, inf, -inf, inf, nan, -inf, nan, inf, {nan, inf, -inf}};
  spec.run.aborted = true;
  spec.run.initial_residual_l2 = -inf;
  spec.run.final_residual_l2 = nan;
  spec.run.abort_detail = "停止: \"反復\" C:\\logs\\state\n\r\t\b\f";
  spec.run.abort_detail.append("\0\x01\x1f", 3);
  WallDistanceField wall = *in.wall;
  wall.d_min = inf;
  wall.d_max = -inf;
  in.wall = &wall;
  std::vector<Flux5> residual(in.residual.begin(), in.residual.end());
  residual[0].energy = inf;
  in.residual = residual;
  write_field_dump(stem, spec, in);
  GATE_CHECK(std::filesystem::is_regular_file(stem + ".rsfld"));
  GATE_CHECK(std::filesystem::is_regular_file(stem + ".rsfld.meta.json"));
  const auto dump = read_field_dump(stem);
  const std::string& meta = dump.meta_json;
  GATE_CHECK(meta.find("\"aborted\":true") != std::string::npos);
  for (const auto token : {"nan", "inf", "NaN", "Infinity", "-inf", "-Infinity"}) {
    for (const auto prefix : {":", "[", ","}) {
      GATE_CHECK(meta.find(std::string(prefix) + token) == std::string::npos);
    }
  }
  for (const auto key : {"p_inf", "T_inf", "rho_inf", "q_inf", "gamma", "R", "mu_inf", "nu_inf",
                         "initial_residual_l2", "final_residual_l2", "residual_l2_of_field", "d_min", "d_max"}) {
    GATE_CHECK(meta.find(std::string("\"") + key + "\":null") != std::string::npos);
  }
  GATE_CHECK(meta.find("\"U_inf\":[null,null,null]") != std::string::npos);
  std::cout << "  非有限メタ: final_residual_l2=null, d_min=null, aborted=true、両ファイル保存\n";
  report("aborted_metadata_nonfinite_null");
  // 書き手とは独立に、出力文字列の引用・逆斜線・ASCII 制御文字を復号する。
  const std::string marker = "\"abort_detail\":\"";
  const auto start = meta.find(marker);
  GATE_CHECK(start != std::string::npos);
  std::string decoded;
  for (std::size_t i = start + marker.size(); meta.at(i) != '"'; ++i) {
    char c = meta.at(i);
    GATE_CHECK(static_cast<unsigned char>(c) >= 0x20U);
    if (c == '\\') {
      c = meta.at(++i);
      if (c == 'u') {
        GATE_CHECK(meta.substr(i + 1, 2) == "00");
        c = static_cast<char>(std::stoul(meta.substr(i + 3, 2), nullptr, 16));
        i += 4;
      } else GATE_CHECK(c == '"' || c == '\\');
    }
    decoded.push_back(c);
  }
  GATE_CHECK(decoded == spec.run.abort_detail);
  report("abort_detail_json_escape_roundtrip");
  std::filesystem::remove(stem + ".rsfld");
  std::filesystem::remove(stem + ".rsfld.meta.json");
  return meta;
}

void write_json(const std::string& path, double field_l2, double solver_l2,
                const std::string& metadata, const std::string& aborted_metadata) {
  std::ofstream os(path);
  GATE_CHECK(os.good());
  os << std::setprecision(17)
     << "{\n  \"gate\": \"s6_field_dump_gate\",\n  \"cases\": [";
  for (std::size_t i = 0; i < g_cases.size(); ++i) {
    os << (i == 0 ? "\n" : ",\n") << "    {\"name\": \"" << g_cases[i]
       << "\", \"pass\": true}";
  }
  os << "\n  ],\n  \"residual_l2_of_field\": " << field_l2
     << ",\n  \"residual_l2_of_solver\": " << solver_l2
     << ",\n  \"field_meta\": " << metadata
     << ",\n  \"aborted_meta\": " << aborted_metadata << "\n}\n";
  os.close();
  GATE_CHECK(!os.fail());
}
}  // namespace

int main(int argc, char** argv) {
  using namespace rans;
  try {
    std::string json_path;
    for (int i = 1; i < argc; ++i) {
      if (std::string(argv[i]) == "--json" && i + 1 < argc) json_path = argv[++i];
    }
    std::cout << "s6_field_dump_gate: 解場ダンプの統合 Gate\n";
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto dir = std::filesystem::temp_directory_path() /
                     ("field_dump_gate_" + std::to_string(stamp));
    GATE_CHECK(std::filesystem::create_directory(dir));
    const std::string stem = (dir / "plate").string();

    const IdealGas gas(1.4, 287.05, 0.72);
    const double p_inf = 101325.0, T_inf = 300.0, U_inf = 39.5326, mu_inf = 1.8e-5;
    const double rho_inf = p_inf / (gas.R() * T_inf);
    Mesh mesh = FlatPlateGenerator({.nx = 12, .ny = 8, .nz = 1,
                                   .L = 0.3048, .U = U_inf, .nu = mu_inf / rho_inf}).build();
    const FreestreamState fs{p_inf, T_inf, U_inf, 0.0, 0.0};
    BoundarySet bcs;
    bcs.add("inflow", std::make_unique<SubsonicInflowBc>(fs));
    bcs.add("outflow", std::make_unique<SubsonicOutflowBc>(p_inf));
    bcs.add("farfield", std::make_unique<FarfieldBc>(fs));
    bcs.add("symmetry", std::make_unique<SlipWallBc>());
    bcs.add("plate", std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));
    EquationSystem eq(
        std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                       std::make_unique<RoeFlux>()),
        std::make_unique<ViscousTerm>(std::make_unique<LeastSquaresGradient>(mesh),
                                      std::make_unique<ConstantViscosity>(mu_inf),
                                      std::make_unique<LaminarModel>()),
        nullptr, std::move(bcs), std::make_unique<SteadyLocalTimeTerm>(8.0));
    StateField states = make_uniform_field(
        mesh.n_cells, gas.to_conservative({rho_inf, U_inf, 0.0, 0.0, p_inf, T_inf, 0.0}));
    Solver solver(mesh, gas, std::move(eq), std::make_unique<LusgsIntegrator>(1.0));
    const StepReport run = solver.run(states, {.max_steps = 5, .residual_tol = 0.0});
    GATE_CHECK(!run.aborted && run.steps == 5);
    const ViscousTerm* visc = solver.equation().viscous();
    GATE_CHECK(visc != nullptr);
    WallDistance wall({.wall_patch_names = {"plate"}});
    const WallDistanceField& distance = wall.compute(mesh);
    FieldDumpSpec spec;
    spec.case_name = "plate";
    spec.mesh_name = "12x8";
    spec.wall_patch_names = {"plate"};
    spec.fs = {.p_inf = p_inf, .T_inf = T_inf, .rho_inf = rho_inf,
               .q_inf = 0.5 * rho_inf * U_inf * U_inf, .gamma = gas.gamma(),
               .R = gas.R(), .mu_inf = mu_inf, .nu_inf = mu_inf / rho_inf,
               .U_inf = {U_inf, 0.0, 0.0}};
    spec.run = {run.steps, run.initial_residual_l2, run.final_residual_l2,
                run.converged, run.aborted, run.abort_detail};
    FieldDumpInputs in{&mesh, &gas, &states, &distance, visc->mu_mol(), visc->mu_t(),
                       solver.workspace().residual, visc->wall_measures()};

    // 列欠落・列順変更・件数の取り違えを往復で検出する。
    write_field_dump(stem, spec, in);
    const FieldDumpFile dump = read_field_dump(stem);
    GATE_CHECK(dump.n_cells == 96);
    GATE_CHECK(std::equal(dump.cell_columns.begin(), dump.cell_columns.end(),
                          kFieldDumpCellColumns.begin(), kFieldDumpCellColumns.end()));
    GATE_CHECK(dump.cell_data.size() == 20 && dump.cell_data[0].size() == 96);
    report("format_roundtrip");

    // 体積の割り忘れ、五成分の欠落をソルバの既存ノルムと照合する。
    double sum2 = 0.0;
    for (std::size_t c = 0; c < states.size(); ++c) {
      const double density = dump.cell_data[17][c];
      sum2 += mesh.cell_volume[c] * density * density;
    }
    const double field_l2 = std::sqrt(sum2);
    const double solver_l2 = solver.workspace().l2_norm(mesh);
    GATE_CHECK(solver_l2 > 0.0);
    GATE_CHECK(std::abs(field_l2 - solver_l2) / solver_l2 < 1e-12);
    std::cout << std::setprecision(17) << "  residual L2: field=" << field_l2
              << " solver=" << solver_l2 << '\n';
    report("residual_consistency");

    // 行の欠落・壁面 id の取り違え・分子粘性以外の採用を検出する。
    const BoundaryPatch* plate = mesh.find_patch("plate");
    GATE_CHECK(plate != nullptr);
    GATE_CHECK(dump.n_wall_rows == static_cast<long long>(plate->face_ids.size()));
    GATE_CHECK(std::equal(dump.wall_columns.begin(), dump.wall_columns.end(),
                          kFieldDumpWallColumns.begin(), kFieldDumpWallColumns.end()));
    std::set<long long> wall_ids;
    for (std::size_t row = 0; row < plate->face_ids.size(); ++row) {
      const auto face = static_cast<long long>(dump.wall_data[0][row]);
      const auto owner = static_cast<std::size_t>(dump.wall_data[1][row]);
      GATE_CHECK(owner < states.size());
      GATE_CHECK(face >= 0 && static_cast<std::size_t>(face) < mesh.faces.size());
      GATE_CHECK(mesh.faces[static_cast<std::size_t>(face)].owner == static_cast<long long>(owner));
      GATE_CHECK(wall_ids.insert(face).second);
      GATE_CHECK(dump.wall_data[7][row] > 0.0 && dump.wall_data[8][row] > 0.0);
      GATE_CHECK(dump.wall_data[9][row] == dump.cell_data[6][owner]);
      GATE_CHECK(dump.wall_data[6][row] == std::sqrt(dump.wall_data[5][row] / states[owner].rho));
      GATE_CHECK(dump.wall_data[7][row] == distance.distance[owner] * dump.wall_data[6][row] *
                                             states[owner].rho / visc->mu_mol()[owner]);
      GATE_CHECK(dump.wall_data[8][row] == dump.wall_data[5][row] / spec.fs.q_inf);
    }
    GATE_CHECK(wall_ids == std::set<long long>(plate->face_ids.begin(), plate->face_ids.end()));
    {
      std::ifstream binary(stem + ".rsfld", std::ios::binary);
      binary.seekg(12);
      char flags[4]{};
      binary.read(flags, 4);
      GATE_CHECK(binary.good());
      GATE_CHECK(flags[0] == 1 && flags[1] == 0 && flags[2] == 0 && flags[3] == 0);
    }
    check_corner_distance((dir / "corner").string(), gas, spec, states[0]);
    report("wall_table_A1_distance_and_undefined_owner");

    // 面数・接続・面積ベクトルの欠落や符号変更を格子と照合する。
    GATE_CHECK(dump.n_face_rows == static_cast<long long>(mesh.faces.size()));
    GATE_CHECK(std::equal(dump.face_columns.begin(), dump.face_columns.end(),
                          kFieldDumpFaceColumns.begin(), kFieldDumpFaceColumns.end()));
    double saved_area = 0.0, mesh_area = 0.0;
    for (std::size_t f = 0; f < mesh.faces.size(); ++f) {
      GATE_CHECK(dump.face_data[0][f] == static_cast<double>(mesh.faces[f].owner));
      GATE_CHECK(dump.face_data[1][f] == static_cast<double>(mesh.faces[f].neighbour));
      for (std::size_t k = 0; k < 3; ++k) {
        GATE_CHECK(dump.face_data[k + 2][f] == mesh.faces[f].area_vec[k]);
      }
      saved_area += std::hypot(dump.face_data[2][f], dump.face_data[3][f], dump.face_data[4][f]);
      mesh_area += mesh.faces[f].area;
    }
    for (std::size_t f = 0; f < static_cast<std::size_t>(mesh.n_interior_faces); ++f) {
      GATE_CHECK(dump.face_data[0][f] >= 0.0 && dump.face_data[1][f] >= 0.0);
    }
    GATE_CHECK(std::abs(saved_area - mesh_area) / mesh_area < 1e-12);
    report("face_table_connectivity_and_area");

    std::vector<long long> expected_counts(states.size(), 0);
    for (long long f : plate->face_ids) {
      ++expected_counts[static_cast<std::size_t>(mesh.faces[static_cast<std::size_t>(f)].owner)];
    }
    GATE_CHECK(count_wall_faces(mesh, {"plate"}) == expected_counts);
    for (std::size_t c = 0; c < states.size(); ++c) {
      GATE_CHECK(dump.cell_data[0][c] == static_cast<double>(c));
      GATE_CHECK(dump.cell_data[8][c] == static_cast<double>(expected_counts[c]));
      GATE_CHECK(dump.cell_data[15][c] == visc->mu_mol()[c] && dump.cell_data[15][c] > 0.0);
      GATE_CHECK(dump.cell_data[16][c] == 0.0);
      GATE_CHECK(std::isnan(dump.cell_data[18][c]) && std::isnan(dump.cell_data[19][c]));
      const Primitive q = gas.to_primitive(states[c]);
      const std::array<double, 9> exact{mesh.cell_centroid[3 * c], mesh.cell_centroid[3 * c + 1],
          mesh.cell_centroid[3 * c + 2], mesh.cell_volume[c], mesh.cell_h[c],
          distance.distance[c], static_cast<double>(distance.defined[c]),
          static_cast<double>(expected_counts[c]), q.rho};
      for (std::size_t k = 0; k < exact.size(); ++k) GATE_CHECK(dump.cell_data[k + 1][c] == exact[k]);
      GATE_CHECK(dump.cell_data[10][c] == q.u && dump.cell_data[11][c] == q.v);
      GATE_CHECK(dump.cell_data[12][c] == q.p && dump.cell_data[13][c] == q.T);
      GATE_CHECK(dump.cell_data[14][c] == q.a);
    }
    report("laminar_viscosity_and_reserved_NaN");

    const std::string invalid_stem = (dir / "invalid").string();
    StateField invalid_states = states;
    invalid_states[0].rho_u = std::numeric_limits<double>::quiet_NaN();
    FieldDumpInputs invalid = in;
    invalid.states = &invalid_states;
    GATE_CHECK(rejects([&] { write_field_dump(invalid_stem, spec, invalid); }, ErrCode::NonFiniteState));
    invalid = in;
    std::vector<double> invalid_mu = visc->mu_mol();
    invalid_mu[0] = std::numeric_limits<double>::quiet_NaN();
    invalid.mu_mol = invalid_mu;
    GATE_CHECK(rejects([&] { write_field_dump(invalid_stem, spec, invalid); }, ErrCode::NonFiniteState));
    GATE_CHECK(!std::filesystem::exists(invalid_stem + ".rsfld"));
    report("reject_nonfinite_state_and_required_cell_NaN");

    const auto aborted_meta = check_aborted_metadata((dir / "aborted").string(), spec, in);

    WallDistance no_wall;
    const WallDistanceField& undefined = no_wall.compute(mesh);
    FieldDumpSpec no_wall_spec = spec;
    no_wall_spec.wall_patch_names.clear();
    FieldDumpInputs no_wall_in = in;
    no_wall_in.wall = &undefined;
    no_wall_in.wall_measures = {};
    const std::string no_wall_stem = (dir / "no_wall").string();
    write_field_dump(no_wall_stem, no_wall_spec, no_wall_in);
    const auto no_wall_dump = read_field_dump(no_wall_stem);
    GATE_CHECK(no_wall_dump.n_wall_rows == 0 && no_wall_dump.wall_data[0].empty());
    for (std::size_t c = 0; c < states.size(); ++c) {
      GATE_CHECK(no_wall_dump.cell_data[6][c] == kWallDistanceUndefined);
      GATE_CHECK(no_wall_dump.cell_data[7][c] == 0.0 && no_wall_dump.cell_data[8][c] == 0.0);
    }
    {
      std::ifstream binary(no_wall_stem + ".rsfld", std::ios::binary);
      binary.seekg(12);
      GATE_CHECK(binary.get() == 0);
    }
    std::filesystem::remove(no_wall_stem + ".rsfld");
    std::filesystem::remove(no_wall_stem + ".rsfld.meta.json");
    report("undefined_distance_without_wall_patch");

    check_binary_contract(stem, mesh, plate->face_ids.size());
    report("little_endian_header_names_counts_and_row_validation");

    // payload の一ビット改ざんを checksum で拒否する。
    {
      std::fstream file(stem + ".rsfld", std::ios::binary | std::ios::in | std::ios::out);
      GATE_CHECK(file.good());
      file.seekg(-1, std::ios::end);
      char value = 0;
      file.get(value);
      GATE_CHECK(file.good());
      value = std::bit_cast<char>(static_cast<unsigned char>(std::bit_cast<unsigned char>(value) ^ 1U));
      file.seekp(-1, std::ios::end);
      file.put(value);
      file.close();
      GATE_CHECK(!file.fail());
    }
    bool rejected = false;
    try {
      (void)read_field_dump(stem);
    } catch (const SolverError& error) {
      rejected = error.code == ErrCode::InvalidMesh;
    }
    GATE_CHECK(rejected);
    report("checksum_corruption");

    if (!json_path.empty()) write_json(json_path, field_l2, solver_l2, dump.meta_json, aborted_meta);
    std::filesystem::remove(stem + ".rsfld");
    std::filesystem::remove(stem + ".rsfld.meta.json");
    std::filesystem::remove(dir);
    std::cout << "s6_field_dump_gate: ALL PASS\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
}
