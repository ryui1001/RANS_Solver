// ============================================================================
// ① 役割 (Role):
//    .rmesh 格子および保存場バイナリ (.rfield) の診断ダンプ・VTK 変換ドライバ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::app::run_rmesh_dump_cli()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1
// ============================================================================
#include "rans/app/rmesh_dump_driver.hpp"

#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "rans/core/state.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/native_mesh_reader.hpp"
#include "rans/mesh/wall_distance.hpp"

namespace rans::app {
namespace {

struct Args {
  std::string mesh, out, json;
  std::vector<std::string> walls;
};

std::vector<std::string> split_csv(const std::string& s) {
  std::vector<std::string> out;
  std::stringstream ss(s);
  std::string item;
  while (std::getline(ss, item, ',')) {
    if (!item.empty()) out.push_back(item);
  }
  return out;
}

bool parse_args(int argc, char** argv, Args& a) {
  for (int i = 1; i < argc; ++i) {
    const std::string key = argv[i];
    auto next = [&](std::string& dst) {
      if (i + 1 >= argc) return false;
      dst = argv[++i];
      return true;
    };
    if (key == "--mesh") { if (!next(a.mesh)) return false; }
    else if (key == "--out") { if (!next(a.out)) return false; }
    else if (key == "--json") { if (!next(a.json)) return false; }
    else if (key == "--wall") {
      std::string v;
      if (!next(v)) return false;
      a.walls = split_csv(v);
    } else {
      return false;
    }
  }
  return !a.mesh.empty() && !a.out.empty();
}

}  // namespace

int run_rmesh_dump_cli(int argc, char** argv) {
  Args a;
  if (!parse_args(argc, argv, a)) {
    std::cerr << "usage: rmesh_field_dump --mesh x.rmesh --out stem.csv "
                 "[--wall patch1,patch2] [--json meta.json]\n";
    return 2;
  }
  try {
    const RawRMesh raw = read_rmesh_binary(a.mesh);
    const Mesh mesh = NativeMeshReader(a.mesh).build();

    WallDistanceSpec spec;
    spec.wall_patch_names = a.walls;
    WallDistance engine(spec);
    const WallDistanceField& field = engine.compute(mesh);

    std::vector<long long> n_wall_faces(static_cast<std::size_t>(mesh.n_cells), 0);
    for (const std::string& name : a.walls) {
      const BoundaryPatch* patch = mesh.find_patch(name);
      if (patch == nullptr) throw SolverError(ErrCode::InvalidBc, "wall patch not found", name);
      for (long long fid : patch->face_ids) {
        const FaceGeom& face = mesh.faces[static_cast<std::size_t>(fid)];
        if (face.owner >= 0) ++n_wall_faces[static_cast<std::size_t>(face.owner)];
        if (face.neighbour >= 0) ++n_wall_faces[static_cast<std::size_t>(face.neighbour)];
      }
    }

    std::ofstream csv(a.out);
    if (!csv) throw SolverError(ErrCode::InvalidMesh, "cannot open output CSV", a.out);
    csv << "cell,x,y,z,volume,h,d,d_defined,n_wall_faces\n";
    csv.precision(17);
    for (long long c = 0; c < mesh.n_cells; ++c) {
      const std::size_t i = static_cast<std::size_t>(c);
      csv << c << ',' << mesh.cell_centroid[3 * i] << ',' << mesh.cell_centroid[3 * i + 1] << ','
          << mesh.cell_centroid[3 * i + 2] << ',' << mesh.cell_volume[i] << ',' << mesh.cell_h[i]
          << ',' << field.distance[i] << ',' << (field.defined[i] ? 1 : 0) << ','
          << n_wall_faces[i] << '\n';
    }
    csv.close();
    if (!csv) throw SolverError(ErrCode::InvalidMesh, "failed writing CSV", a.out);

    if (!a.json.empty()) {
      std::ofstream js(a.json);
      if (!js) throw SolverError(ErrCode::InvalidMesh, "cannot open output JSON", a.json);
      js << "{\n";
      js << " \"mesh\": \"" << a.mesh << "\",\n";
      js << " \"source\": \"" << raw.source << "\",\n";
      js << " \"n_cells\": " << mesh.n_cells << ",\n";
      js << " \"n_interior_faces\": " << mesh.n_interior_faces << ",\n";
      js << " \"n_boundary_faces\": " << mesh.n_boundary_faces << ",\n";
      js << " \"patches\": [";
      for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        const BoundaryPatch& patch = mesh.patches[p];
        double area = 0.0;
        for (long long fid : patch.face_ids) area += mesh.faces[static_cast<std::size_t>(fid)].area;
        js << (p ? ", " : "") << "{\"name\": \"" << patch.name << "\", \"n_faces\": "
           << patch.face_ids.size() << ", \"area\": " << area << "}";
      }
      js << "],\n";
      js << " \"wall_patches\": [";
      for (std::size_t p = 0; p < a.walls.size(); ++p) js << (p ? ", " : "") << "\"" << a.walls[p] << "\"";
      js << "],\n";
      js << " \"wall\": {\"n_wall_faces\": " << field.n_wall_faces << ", \"n_undefined\": "
         << field.n_undefined << ", \"d_min\": " << field.d_min << ", \"d_max\": " << field.d_max
         << ", \"curv_rms\": " << field.curv_rms << ", \"fit_fallback\": "
         << field.n_curvature_fit_fallback << "}\n";
      js << "}\n";
      js.close();
      if (!js) throw SolverError(ErrCode::InvalidMesh, "failed writing JSON", a.json);
    }

    std::cout << "cells " << mesh.n_cells << ", interior faces " << mesh.n_interior_faces
              << ", boundary faces " << mesh.n_boundary_faces << ", patches "
              << mesh.patches.size() << "\n";
    std::cout << "wall patches: " << (a.walls.empty() ? "(none)" : [&] {
      std::string s;
      for (const std::string& w : a.walls) { if (!s.empty()) s += ','; s += w; }
      return s;
    }()) << "\n";
    std::cout << "d_min=" << field.d_min << " d_max=" << field.d_max
              << " n_undefined=" << field.n_undefined << "\n";
    std::cout << "wrote " << a.out << (a.json.empty() ? "" : " and " + a.json) << "\n";
    return 0;
  } catch (const SolverError& e) {
    std::cerr << "ERROR(" << static_cast<int>(e.code) << "): " << e.what()
              << (e.context.empty() ? "" : " [" + e.context + "]") << "\n";
    return 3;
  }
}

}  // namespace rans::app
