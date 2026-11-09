// s1_cli.cpp - single CLI for the S1 acceptance driver.
// Usage: s1_mesh_cli <cmd> [flags]   cmds: backend|info|topology|geometry|bc|roundtrip|analyze|build
// Flags: --mesh|--input FILE (repeatable), --bc-config TOML, --out FILE, --per-cell,
//        --spec-file FILE (analyze/build), --jac N (27|1|0), --lenient (no strict geometry).
// Output: one JSON envelope {ok,cmd,tool,version,inputs,measured,errors[]} on stdout.
// Exit: 0 ok, 1 structured error, 2 usage error (file never opened).
#include <cgnslib.h>

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "s1_core.hpp"
#include "s1_geom_internal.hpp"
#include "s1_mesh.hpp"

namespace {

const char* kTool = "s1_mesh_cli";
const char* kVersion = "1.0";

struct Args {
  std::string cmd, bc_config, out, spec_file, workdir, only;
  std::vector<std::string> meshes;
  bool per_cell = false, lenient = false;
  int jac = 27;
};

void usage_err(const std::string& why) {
  s1::Json j;
  j.obj();
  j.key("ok");
  j.value(false);
  j.key("cmd");
  j.value("");
  j.key("tool");
  j.value(kTool);
  j.key("version");
  j.value(kVersion);
  j.key("inputs");
  j.arr();
  j.endArr();
  j.key("measured");
  j.obj();
  j.endObj();
  j.key("errors");
  j.arr();
  j.obj();
  j.key("code");
  j.value("Usage");
  j.key("message");
  j.value("--input");
  j.key("context");
  j.value(why);
  j.key("cause");
  j.value("");
  j.endObj();
  j.endArr();
  j.endObj();
  std::cout << j.str() << "\n";
  std::exit(2);
}

void parse(int argc, char** argv, Args& a) {
  if (argc < 2) usage_err("missing subcommand");
  static const std::vector<std::string> kCmds = {"backend", "info", "counts", "topology",
                                                 "geometry", "bc", "roundtrip", "analyze", "build"};
  a.cmd = argv[1];
  bool known = false;
  for (auto& c : kCmds)
    if (c == a.cmd) known = true;
  if (!known) usage_err("unknown subcommand '" + a.cmd + "'");
  for (int i = 2; i < argc; ++i) {
    std::string f = argv[i];
    auto next = [&](const char* what) -> std::string {
      if (i + 1 >= argc) usage_err(std::string(what) + " needs a value");
      return argv[++i];
    };
    if (f == "--mesh" || f == "--input" || f == "--in")
      a.meshes.push_back(next("--mesh"));
    else if (f == "--bc-config")
      a.bc_config = next("--bc-config");
    else if (f == "--out")
      a.out = next("--out");
    else if (f == "--spec-file" || f == "--spec")
      a.spec_file = next("--spec-file");
    else if (f == "--workdir")
      a.workdir = next("--workdir");
    else if (f == "--only")
      a.only = next("--only");
    else if (f == "--per-cell")
      a.per_cell = true;
    else if (f == "--lenient")
      a.lenient = true;
    else if (f == "--jac" || f == "--jacobian") {
      const std::string value = next("--jac");
      if (value == "full") a.jac = 27;
      else if (value == "center") a.jac = 1;
      else a.jac = std::atoi(value.c_str());
      if (a.jac != 0 && a.jac != 1 && a.jac != 27)
        usage_err("--jacobian must be full, center, 27, 1, or 0");
    }
    else
      usage_err("unknown flag '" + f + "'");
  }
  bool needs_file = a.cmd != "analyze" && a.cmd != "build";
  if (needs_file && a.meshes.empty()) usage_err("--input");
  if ((a.cmd == "analyze" || a.cmd == "build") && a.spec_file.empty())
    usage_err("--spec-file");
  if (a.cmd == "build" && a.out.empty()) usage_err("--out");
}

void emit_error(const std::string& cmd, const Args& a, const s1::S1Error& e) {
  s1::Json j;
  j.obj();
  j.key("ok");
  j.value(false);
  j.key("cmd");
  j.value(cmd);
  j.key("tool");
  j.value(kTool);
  j.key("version");
  j.value(kVersion);
  j.key("inputs");
  j.arr();
  for (auto& m : a.meshes) j.value(m);
  if (!a.bc_config.empty()) j.value(a.bc_config);
  j.endArr();
  j.key("measured");
  j.obj();
  j.endObj();
  j.key("errors");
  j.arr();
  j.obj();
  j.key("code");
  j.value(s1::name(e.code));
  j.key("message");
  j.value(e.what());
  j.key("context");
  j.value(e.context);
  j.key("cause");
  j.value(e.cause);
  j.endObj();
  j.endArr();
  j.endObj();
  std::cout << j.str() << "\n";
}

void emit_ok(const std::string& cmd, const Args& a, s1::Json& measured) {
  s1::Json j;
  j.obj();
  j.key("ok");
  j.value(true);
  j.key("cmd");
  j.value(cmd);
  j.key("tool");
  j.value(kTool);
  j.key("version");
  j.value(kVersion);
  j.key("inputs");
  j.arr();
  for (auto& m : a.meshes) j.value(m);
  if (!a.bc_config.empty()) j.value(a.bc_config);
  j.endArr();
  j.key("measured");
  j.raw(measured.str());
  j.key("errors");
  j.arr();
  j.endArr();
  j.endObj();
  std::cout << j.str() << "\n";
}

void measured_mesh_summary(s1::Json& m, const s1::MeshModel& mm) {
  m.key("file");
  m.value(mm.file);
  m.key("base");
  m.value(mm.base_name);
  m.key("cell_dim");
  m.value(mm.cell_dim);
  m.key("physical_dim");
  m.value(mm.physical_dim);
  m.key("cgns_version");
  m.value(mm.cgns_version);
  m.key("nzones");
  m.value((long long)mm.zones.size());
  m.key("n_nodes");
  long long nn = 0;
  for (auto& z : mm.zones) nn += z.n_node;
  m.value(nn);
  m.key("nodes");
  m.value(nn);
  m.key("n_cells");
  m.value(mm.total_cells());
  m.key("cells");
  m.value(mm.total_cells());
  m.key("n_boco_faces");
  m.value(mm.total_boco_faces());
  long long ne = 0;
  for (const auto& z : mm.zones) ne += z.n_elements;
  m.key("n_elements");
  m.value(ne);
  m.key("sha256");
  m.value(s1::sha256_file(mm.file));
  m.key("zones");
  m.arr();
  for (auto& z : mm.zones) {
    long long volume_cells = 0, volume_conn = 0, boundary_elements = 0;
    bool sections_valid = true;
    std::string first_volume_type;
    for (const auto& s : z.sections) {
      const int npe = s1::kind_nodes(s.kind);
      const long long conn_size = static_cast<long long>(s.conn.size());
      if (npe <= 0 || conn_size != s.n_elem() * npe) sections_valid = false;
      if (s1::kind_is_volume(s.kind)) {
        volume_cells += s.n_elem();
        volume_conn += conn_size;
        if (first_volume_type.empty()) first_volume_type = s1::kind_name(s.kind);
      } else {
        boundary_elements += s.n_elem();
      }
    }
    bool coord_lengths_ok = z.coords.size() == static_cast<std::size_t>(3 * z.n_node);
    const std::string coordinate_type =
        z.coord_datatypes.size() == 3 && z.coord_datatypes[0] == z.coord_datatypes[1] &&
                z.coord_datatypes[0] == z.coord_datatypes[2]
            ? z.coord_datatypes[0]
            : "mixed";
    double lo[3] = {0, 0, 0}, hi[3] = {0, 0, 0};
    if (z.n_node > 0 && z.coords.size() == static_cast<std::size_t>(3 * z.n_node)) {
      for (int a = 0; a < 3; ++a) {
        lo[a] = hi[a] = z.coords[static_cast<std::size_t>(a) * z.n_node];
        for (std::int64_t i = 1; i < z.n_node; ++i) {
          const double v = z.coords[static_cast<std::size_t>(a) * z.n_node + i];
          lo[a] = std::min(lo[a], v);
          hi[a] = std::max(hi[a], v);
        }
      }
    }
    m.obj();
    m.key("name");
    m.value(z.name);
    m.key("type");
    m.value(z.zone_type);
    m.key("zone_type");
    m.value(z.zone_type);
    m.key("n_node");
    m.value(z.n_node);
    m.key("n_nodes");
    m.value(z.n_node);
    m.key("nodes");
    m.value(z.n_node);
    m.key("declared_nodes");
    m.value(z.n_node);
    m.key("n_cell");
    m.value(z.n_cell);
    m.key("n_cells");
    m.value(z.n_cell);
    m.key("cells");
    m.value(z.n_cell);
    m.key("declared_cells");
    m.value(z.n_cell_declared);
    m.key("n_cell_declared");
    m.value(z.n_cell_declared);
    m.key("n_boundary_vertices");
    m.value(z.n_boundary_vertices);
    m.key("n_elements");
    m.value(z.n_elements);
    m.key("element_id_max");
    m.value(z.element_id_max);
    m.key("n_bnd_elem");
    m.value(boundary_elements);
    m.key("element_type");
    m.value(first_volume_type);
    m.key("coordinates_datatype");
    m.value(coordinate_type);
    m.key("coordinate_names");
    m.arr();
    for (const auto& name : z.coord_names) m.value(name);
    m.endArr();
    m.key("coordinate_datatypes");
    m.arr();
    for (const auto& name : z.coord_datatypes) m.value(name);
    m.endArr();
    m.key("coordinate_array_lengths");
    m.arr();
    for (int a = 0; a < 3; ++a) m.value(z.n_node);
    m.endArr();
    m.key("connectivity_length");
    m.value(volume_conn);
    m.key("declared_vs_actual_ok");
    m.value(coord_lengths_ok && sections_valid && volume_cells == z.n_cell_declared &&
            z.n_cell == z.n_cell_declared);
    m.key("bbox");
    m.obj();
    m.key("min");
    m.arr();
    for (double v : lo) m.value(v);
    m.endArr();
    m.key("max");
    m.arr();
    for (double v : hi) m.value(v);
    m.endArr();
    m.endObj();
    m.key("element_sections");
    m.arr();
    for (const auto& s : z.sections) {
      m.obj();
      m.key("name"); m.value(s.name);
      m.key("element_type"); m.value(s1::kind_name(s.kind));
      m.key("type"); m.value(s1::kind_name(s.kind));
      m.key("first"); m.value(s.first);
      m.key("last"); m.value(s.last);
      m.key("count"); m.value(s.n_elem());
      m.key("connectivity_length"); m.value(static_cast<long long>(s.conn.size()));
      m.endObj();
    }
    m.endArr();
    m.key("sections");
    m.arr();
    for (auto& s : z.sections) {
      m.obj();
      m.key("name");
      m.value(s.name);
      m.key("type");
      m.value(s1::kind_name(s.kind));
      m.key("first");
      m.value(s.first);
      m.key("last");
      m.value(s.last);
      m.key("n_elem");
      m.value(s.n_elem());
      m.key("n_nodes_conn");
      m.value((long long)s.conn.size());
      m.key("connectivity_length");
      m.value((long long)s.conn.size());
      m.key("nbndry");
      m.value(s.nbndry);
      m.endObj();
    }
    m.endArr();
    m.key("bocos");
    m.arr();
    for (auto& b : z.bocos) {
      m.obj();
      m.key("name");
      m.value(b.name);
      m.key("zone");
      m.value(z.name);
      m.key("type");
      m.value(b.type);
      m.key("bc_type");
      m.value(b.type);
      m.key("family");
      m.value(b.family);
      m.key("pointset");
      m.value(b.pointset);
      m.key("pointset_type");
      m.value(b.pointset);
      m.key("first");
      m.value(b.first);
      m.key("last");
      m.value(b.last);
      m.key("range");
      if (b.pointset.find("Range") != std::string::npos) {
        m.arr(); m.value(b.first); m.value(b.last); m.endArr();
      } else {
        m.arr(); for (auto v : b.points) m.value(v); m.endArr();
      }
      m.key("n_points");
      m.value((long long)b.points.size());
      m.key("n_faces");
      m.value(b.n_faces());
      m.key("face_count");
      m.value(b.n_faces());
      m.key("points");
      m.arr();
      for (auto v : b.points) m.value(v);
      m.endArr();
      m.key("grid_location");
      m.value(b.grid_location);
      m.endObj();
    }
    m.endArr();
    m.key("interfaces");
    m.arr();
    for (const auto& gc : z.interfaces) {
      m.obj();
      m.key("name"); m.value(gc.name);
      m.key("donor"); m.value(gc.donor_name);
      m.key("donor_name"); m.value(gc.donor_name);
      m.key("type"); m.value(gc.type);
      m.key("location"); m.value(gc.location);
      m.key("pointset_type"); m.value(gc.pointset_type);
      m.key("points"); m.arr(); for (auto v : gc.points) m.value(v); m.endArr();
      m.key("npnts"); m.value(static_cast<long long>(gc.points.size()));
      m.key("donor_zone_type"); m.value(gc.donor_zone_type);
      m.key("donor_pointset_type"); m.value(gc.donor_pointset_type);
      m.key("donor_points"); m.arr(); for (auto v : gc.donor_points) m.value(v); m.endArr();
      m.endObj();
    }
    m.endArr();
    m.endObj();
  }
  m.endArr();
}

std::string slurp(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  std::ostringstream ss;
  ss << f.rdbuf();
  return ss.str();
}

}  // namespace

int main(int argc, char** argv) {
  Args a;
  parse(argc, argv, a);
  try {
    if (a.cmd == "analyze") {
      const std::string spec_json = slurp(a.spec_file);
      const bool is_analytical_document = spec_json.find("\"fixtures\"") != std::string::npos;
      std::string out = (a.only.empty() && !is_analytical_document)
                            ? s1::analyze_fixture_json(spec_json)
                            : s1::analyze_analytical_document_json(spec_json, a.only);
      std::cout << out << "\n";
      return 0;
    }
    if (a.cmd == "build") {
      std::string out = s1::build_fixture_from_spec(slurp(a.spec_file), a.out);
      std::cout << out << "\n";
      return 0;
    }
    if (a.cmd == "backend") {
      if (a.meshes.empty()) usage_err("--input");
      s1::Json m;
      m.obj();
      m.key("files");
      m.arr();
      for (auto& p : a.meshes) {
        std::string head;
        if (!s1::read_file_head(p, 8, head) || head.size() < 4)
          throw s1::S1Error(s1::ErrCode::FileNotFound, "cannot read file", p);
        char magic[16];
        std::snprintf(magic, sizeof magic, "%02x%02x%02x%02x", (unsigned char)head[0],
                      (unsigned char)head[1], (unsigned char)head[2], (unsigned char)head[3]);
        m.obj();
        m.key("file");
        m.value(p);
        m.key("magic");
        m.value(std::string(magic));
        m.key("backend");
        const char* backend = std::strcmp(magic, "c0a8a3a9") == 0 ? "ADF"
                              : std::strcmp(magic, "89484646") == 0 ? "HDF5" : "UNKNOWN";
        m.value(backend);
        m.key("hdf5");
        m.value(std::strcmp(backend, "HDF5") == 0);
        m.key("size_bit");
        m.value(static_cast<long long>(sizeof(cgsize_t) * 8));
        float cgns_version = 0.0f;
        int cgns_fn = -1;
        std::string cgns_version_text;
        if (cg_open(p.c_str(), CG_MODE_READ, &cgns_fn) == CG_OK) {
          if (cg_version(cgns_fn, &cgns_version) == CG_OK) {
            char version[32];
            std::snprintf(version, sizeof version, "%.3f", static_cast<double>(cgns_version));
            cgns_version_text = version;
          }
          cg_close(cgns_fn);
        }
        m.key("cgns_version");
        m.value(cgns_version_text);
        m.key("sha256");
        m.value(s1::sha256_file(p));
        m.endObj();
      }
      m.endArr();
      m.endObj();
      emit_ok(a.cmd, a, m);
      return 0;
    }

    // read every input (finite check only for geometry, so info never drops NaNs)
    std::vector<s1::MeshModel> models;
    for (auto& p : a.meshes) {
      s1::MeshModel mm;
      s1::read_mesh(p, mm, a.cmd == "geometry");
      models.push_back(std::move(mm));
    }

    if (a.cmd == "info" || a.cmd == "counts") {
      for (auto& mm : models) s1::check_bc_ranges(mm);  // frozen: info validates ranges
      s1::Json m;
      m.obj();
      m.key("meshes");
      m.arr();
      for (auto& mm : models) {
        m.obj();
        measured_mesh_summary(m, mm);
        m.endObj();
      }
      m.endArr();
      m.endObj();
      emit_ok(a.cmd, a, m);
      return 0;
    }

    if (a.cmd == "topology") {
      s1::Json m;
      m.obj();
      m.key("meshes");
      m.arr();
      for (auto& mm : models) {
        s1::LightCensus lc;
        s1::build_light_census(mm, lc);
        s1::GeometryOut g;
        // topology reports ownership/orientation only; face areas and eta_f are
        // not part of its output, so skip that pass (measured ~2x speedup).
        s1::analyze_geometry_with_census(mm, lc, g, !a.lenient, false, 0, false);
        s1::BcConfig no_rules;
        std::vector<const s1::MeshModel*> one_model{&mm};
        s1::BcCoverage bc_coverage;
        s1::map_bc(one_model, no_rules, bc_coverage, false, &lc);
        m.obj();
        m.key("file");
        m.value(mm.file);
        m.key("cells");
        m.value(g.n_cells);
        m.key("face_instances");
        m.value(g.n_faces);
        m.key("unique_faces");
        m.value(g.n_unique);
        m.key("n_cells");
        m.value(g.n_cells);
        m.key("n_faces");
        m.value(g.n_faces);
        m.key("n_unique_faces");
        m.value(g.n_unique);
        m.key("unique_faces");
        m.value(g.n_unique);
        m.key("owned_once");
        m.value(g.owned_once);
        m.key("owned_twice");
        m.value(g.owned_twice);
        m.key("owned_more");
        m.value(g.owned_more);
        m.key("duplicate_cells");
        m.value(g.duplicate_cells);
        m.key("repeated_vertex_cells");
        m.value(g.repeated_vertex_cells);
        m.key("cells_repeated_vertices");
        m.value(g.repeated_vertex_cells);
        m.key("orientation_bad");
        m.value(g.orientation_bad);
        m.key("undeclared_boundary");
        m.value(bc_coverage.undeclared_faces);
        m.key("bc_declared_faces");
        m.value(bc_coverage.declared_faces);
        m.key("bc_declared_not_found");
        m.value(bc_coverage.declared_not_found);
        m.key("nonmanifold_groups");
        m.arr();
        long long group = 0;
        for (const auto& face : lc.faces) {
          if (face.nowners <= 2) continue;
          m.obj();
          m.key("group"); m.value(++group);
          m.key("owners"); m.value(static_cast<long long>(face.nowners));
          m.key("vertices"); m.arr();
          for (int i = 0; i < 4; ++i) if (face.verts[i] >= 0) m.value(face.verts[i]);
          m.endArr();
          m.endObj();
        }
        m.endArr();
        m.endObj();
      }
      m.endArr();
      m.key("interfaces");
      m.arr();
      for (const auto& mm : models)
        for (const auto& z : mm.zones)
          for (const auto& gc : z.interfaces) {
            m.obj();
            m.key("zone"); m.value(z.name);
            m.key("name"); m.value(gc.name);
            m.key("donor"); m.value(gc.donor_name);
            m.key("type"); m.value(gc.type);
            m.key("npnts"); m.value(static_cast<long long>(gc.points.size()));
            m.key("points"); m.arr(); for (auto v : gc.points) m.value(v); m.endArr();
            m.endObj();
          }
      m.endArr();
      m.endObj();
      emit_ok(a.cmd, a, m);
      return 0;
    }

    if (a.cmd == "geometry") {
      s1::BcConfig cfg;
      const bool have_bc = !a.bc_config.empty();
      if (have_bc) s1::parse_bc_toml(a.bc_config, cfg);
      std::vector<const s1::MeshModel*> ptrs;
      for (auto& mm : models) ptrs.push_back(&mm);
      s1::BcCoverage cov;
      // Multi-file BC mapping keeps one pass; a single file shares the census
      // built below for geometry.
      if (have_bc && models.size() > 1) s1::map_bc(ptrs, cfg, cov, !a.lenient);
      s1::Json m;
      m.obj();
      m.key("meshes");
      m.arr();
      for (auto& mm : models) {
        s1::LightCensus lc;
        s1::build_light_census(mm, lc);
        if (have_bc && models.size() == 1) {
          std::vector<const s1::MeshModel*> one_model{&mm};
          s1::map_bc(one_model, cfg, cov, !a.lenient, &lc);
        }
        s1::GeometryOut g;
        s1::analyze_geometry_with_census(mm, lc, g, !a.lenient, a.per_cell, a.jac, true);
        m.obj();
        measured_mesh_summary(m, mm);
        m.key("cells_checked");
        m.value(g.n_cells);
        m.key("cells");
        m.value(g.n_cells);
        m.key("n_faces");
        m.value(g.n_faces);
        m.key("n_unique_faces");
        m.value(g.n_unique);
        m.key("owned_once");
        m.value(g.owned_once);
        m.key("owned_twice");
        m.value(g.owned_twice);
        m.key("owned_more");
        m.value(g.owned_more);
        m.key("duplicate_cells");
        m.value(g.duplicate_cells);
        m.key("negative_volume");
        m.value(g.negative_volume);
        m.key("zero_volume");
        m.value(g.zero_volume);
        m.key("negative_or_zero_volume_cells");
        m.value(g.negative_volume + g.zero_volume);
        m.key("nonfinite");
        m.value(g.nonfinite);
        m.key("nonfinite_values");
        m.value(g.nonfinite_values);
        m.key("denominator_bad");
        m.value(g.denominator_bad);
        m.key("vol_sum");
        m.value(g.vol_sum);
        m.key("volume_sum");
        m.value(g.vol_sum);
        m.key("volume_sum_abs");
        m.value(g.vol_sum_abs);
        m.key("min_volume");
        m.value(g.min_volume);
        m.key("min_abs_volume");
        m.value(g.min_volume);
        m.key("area_sum");
        m.value(g.area_sum);
        m.key("total_face_area");
        m.value(g.area_sum);
        m.key("eta_c_max");
        m.value(g.eta_c_max);
        m.key("eta_c_argmax_cell");
        m.value(g.eta_c_argmax_cell);
        m.key("eta_f_max");
        m.value(g.eta_f_max);
        m.key("eta_f_argmax_face");
        m.value(g.eta_f_argmax_face);
        m.key("face_pairs");
        m.value(g.face_pairs);
        m.key("jac_samples");
        m.value(g.jac_samples);
        m.key("jacobian_samples");
        m.value(g.jac_samples);
        m.key("jacobian_evaluated_cells");
        m.value(g.jacobian_evaluated_cells);
        m.key("jacobian_coverage");
        m.value(g.n_cells > 0 ? static_cast<double>(g.jacobian_evaluated_cells) / g.n_cells : 0.0);
        m.key("jac_nonpositive");
        m.value(g.jac_nonpositive);
        m.key("jacobian_nonpositive");
        m.value(g.jac_nonpositive);
        m.key("min_abs_j");
        m.value(g.min_abs_j);
        m.key("min_detJ");
        m.value(g.min_detj);
        m.key("orientation_bad");
        m.value(g.orientation_bad);
        m.key("cells_repeated_vertices");
        m.value(g.repeated_vertex_cells);
        m.key("nonmanifold_groups");
        m.arr();
        long long group = 0;
        for (const auto& face : lc.faces) {
          if (face.nowners <= 2) continue;
          m.obj();
          m.key("group"); m.value(++group);
          m.key("owners"); m.value(static_cast<long long>(face.nowners));
          m.key("vertices"); m.arr();
          for (int i = 0; i < 4; ++i) if (face.verts[i] >= 0) m.value(face.verts[i]);
          m.endArr();
          m.endObj();
        }
        m.endArr();
        m.key("min_aspect");
        m.value(g.min_aspect);
        m.key("max_aspect");
        m.value(g.max_aspect);
        m.key("orientation_mixed");
        m.value(g.orientation_mixed);
        m.key("orientation_negative");
        m.value(g.orientation_negative);
        if (a.per_cell) {
          m.key("cell_details");
          m.arr();
          for (auto& c : g.cells) {
            m.obj();
            m.key("volume");
            m.value(c.volume);
            m.key("eta_c");
            m.value(c.eta_c);
            m.key("aspect");
            m.value(c.aspect);
            m.key("l_ref");
            m.value(c.l_ref);
            m.key("min_detj");
            m.value(c.min_detj);
            m.key("positive_volume");
            m.value(c.positive_volume);
            m.key("jac_positive");
            m.value(c.jac_positive);
            m.endObj();
          }
          m.endArr();
        }
        m.endObj();
      }
      m.endArr();
      m.endObj();
      emit_ok(a.cmd, a, m);
      return 0;
    }

    if (a.cmd == "bc") {
      if (a.bc_config.empty()) usage_err("--bc-config");
      s1::BcConfig cfg;
      s1::parse_bc_toml(a.bc_config, cfg);
      std::vector<const s1::MeshModel*> ptrs;
      for (auto& mm : models) ptrs.push_back(&mm);
      s1::BcCoverage cov;
      s1::map_bc(ptrs, cfg, cov, !a.lenient);
      s1::Json m;
      m.obj();
      m.key("config");
      m.value(a.bc_config);
      m.key("boundary_faces");
      m.value(cov.boundary_faces);
      m.key("declared_faces");
      m.value(cov.declared_faces);
      m.key("matched_faces");
      m.value(cov.matched_faces);
      m.key("undeclared_faces");
      m.value(cov.undeclared_faces);
      m.key("declared_not_found");
      m.value(cov.declared_not_found);
      m.key("require");
      m.arr();
      for (auto& r : cfg.require) m.value(r);
      m.endArr();
      m.key("physical_types");
      m.arr();
      for (auto& t : cov.physical_types) m.value(t);
      m.endArr();
      m.key("shared_type_max_tags");
      m.value(cov.shared_type_max_tags);
      m.key("bocos");
      m.arr();
      std::map<std::string, long long> mapped_by_physical;
      long long mapped_count = 0, unmapped_count = 0, ambiguous_count = 0;
      for (const auto& mm : models) {
        for (const auto& z : mm.zones) {
          for (const auto& b : z.bocos) {
            const s1::BcMapping* mapped = nullptr;
            for (const auto& candidate : cov.mappings) {
              if (candidate.file == mm.file && candidate.zone == z.name && candidate.bc_name == b.name) {
                mapped = &candidate;
                break;
              }
            }
            const std::string ambiguous_key = "bc:" + b.name;
            const bool ambiguous = std::find(cov.ambiguous.begin(), cov.ambiguous.end(),
                                             ambiguous_key) != cov.ambiguous.end();
            if (mapped) {
              ++mapped_count;
              mapped_by_physical[mapped->physical] += b.n_faces();
            } else {
              ++unmapped_count;
            }
            if (ambiguous) ++ambiguous_count;
            m.obj();
            m.key("file"); m.value(mm.file);
            m.key("zone"); m.value(z.name);
            m.key("name"); m.value(b.name);
            m.key("bc_name"); m.value(b.name);
            m.key("type"); m.value(b.type);
            m.key("bc_type"); m.value(b.type);
            m.key("pointset_type"); m.value(b.pointset);
            m.key("range");
            if (b.pointset.find("Range") != std::string::npos) {
              m.arr(); m.value(b.first); m.value(b.last); m.endArr();
            } else {
              m.arr(); for (auto point : b.points) m.value(point); m.endArr();
            }
            m.key("face_count"); m.value(b.n_faces());
            m.key("family"); m.value(b.family);
            m.key("grid_location"); m.value(b.grid_location);
            m.key("mapped"); m.value(mapped != nullptr);
            m.key("unmapped"); m.value(mapped == nullptr);
            m.key("ambiguous"); m.value(ambiguous);
            m.key("physical"); if (mapped) m.value(mapped->physical); else m.null();
            m.endObj();
          }
        }
      }
      m.endArr();
      m.key("mapped"); m.obj();
      for (const auto& item : mapped_by_physical) { m.key(item.first); m.value(item.second); }
      m.endObj();
      m.key("mapped_count"); m.value(mapped_count);
      m.key("unmapped_count"); m.value(unmapped_count);
      m.key("ambiguous_count"); m.value(ambiguous_count);
      m.key("unmapped_names"); m.arr(); for (const auto& name : cov.unmapped_names) m.value(name); m.endArr();
      m.key("ambiguous_names"); m.arr(); for (const auto& name : cov.ambiguous) m.value(name); m.endArr();
      m.key("mappings");
      m.arr();
      for (auto& g : cov.mappings) {
        m.obj();
        m.key("file");
        m.value(g.file);
        m.key("zone");
        m.value(g.zone);
        m.key("bc_name");
        m.value(g.bc_name);
        m.key("bc_type");
        m.value(g.bc_type);
        m.key("family");
        m.value(g.family);
        m.key("physical");
        m.value(g.physical);
        m.key("first");
        m.value(g.first);
        m.key("last");
        m.value(g.last);
        m.key("faces");
        m.value(g.faces);
        m.key("rule_index");
        m.value(g.rule_index);
        m.endObj();
      }
      m.endArr();
      m.endObj();
      emit_ok(a.cmd, a, m);
      return 0;
    }

    if (a.cmd == "roundtrip") {
      if (a.meshes.size() != 1) usage_err("roundtrip needs exactly one --mesh");
      std::string roundtrip_path = a.out;
      if (roundtrip_path.empty()) {
        if (a.workdir.empty()) usage_err("roundtrip needs --out or --workdir");
        std::filesystem::create_directories(a.workdir);
        const std::string filename = std::filesystem::path(a.meshes[0]).filename().string() + ".roundtrip.cgns";
        roundtrip_path = (std::filesystem::path(a.workdir) / filename).string();
      }
      s1::MeshModel again;
      s1::write_cgns(models[0], roundtrip_path);
      s1::read_mesh(roundtrip_path, again, false);
      s1::Fidelity f = s1::compare_models(models[0], again);
      s1::Json m;
      m.obj();
      m.key("source");
      m.value(a.meshes[0]);
      m.key("written");
      m.value(roundtrip_path);
      m.key("identical");
      m.value(f.identical());
      m.key("bitwise_coord_equal"); m.value(f.coords_ok);
      m.key("components_compared"); m.value(f.coord_equal + f.coord_diff);
      m.key("mismatching_components");
      m.arr();
      if (f.coord_diff > 0) m.value(f.first_diff);
      m.endArr();
      m.key("connectivity_equal"); m.value(f.conn_ok);
      m.key("element_types_equal"); m.value(f.sections_ok);
      m.key("bc_fields_equal"); m.value(f.bc_ok);
      m.key("tags_equal"); m.value(f.bc_ok);
      m.key("nan_preserved"); m.value(f.nan_pairs == 0 || f.coord_diff == 0);
      m.key("interfaces_equal"); m.value(f.interfaces_ok);
      m.key("coordinate_bits"); m.arr();
      for (std::size_t i = 0; i < models[0].zones.size(); ++i) {
        const auto& z = models[0].zones[i];
        for (std::int64_t node = 0; node < z.n_node; ++node)
          for (int axis = 0; axis < 3; ++axis)
            m.value(s1::double_bits(models[0].coord(i, axis, static_cast<std::size_t>(node))));
      }
      m.endArr();
      m.key("coords_ok");
      m.value(f.coords_ok);
      m.key("conn_ok");
      m.value(f.conn_ok);
      m.key("bc_ok");
      m.value(f.bc_ok);
      m.key("sections_ok");
      m.value(f.sections_ok);
      m.key("zones_ok");
      m.value(f.zones_ok);
      m.key("coord_equal");
      m.value(f.coord_equal);
      m.key("coord_diff");
      m.value(f.coord_diff);
      m.key("nan_pairs");
      m.value(f.nan_pairs);
      m.key("conn_equal");
      m.value(f.conn_equal);
      m.key("conn_diff");
      m.value(f.conn_diff);
      m.key("bc_equal");
      m.value(f.bc_equal);
      m.key("bc_diff");
      m.value(f.bc_diff);
      m.key("zones_a");
      m.value(f.zones_a);
      m.key("zones_b");
      m.value(f.zones_b);
      m.key("nodes_a");
      m.value(f.nodes_a);
      m.key("nodes_b");
      m.value(f.nodes_b);
      m.key("cells_a");
      m.value(f.cells_a);
      m.key("cells_b");
      m.value(f.cells_b);
      m.key("first_diff");
      m.value(f.first_diff);
      m.key("out_sha256");
      m.value(s1::sha256_file(roundtrip_path));
      m.endObj();
      emit_ok(a.cmd, a, m);
      return 0;
    }
  } catch (const s1::S1Error& e) {
    emit_error(a.cmd, a, e);
    return 1;
  } catch (const std::exception& e) {
    s1::S1Error x(s1::ErrCode::IoError, e.what());
    emit_error(a.cmd, a, x);
    return 1;
  }
  usage_err("unreachable");
  return 2;
}
