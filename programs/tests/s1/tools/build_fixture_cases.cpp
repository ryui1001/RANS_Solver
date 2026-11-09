// S1 test tool (PLAN deliverable, not production code):
//   s1_fixture_builder --mesh IN.msh --out OUT.cgns [--bc-name-override NAME]
//        converts a plain-text mesh description into a CGNS/ADF file
//   s1_fixture_builder --negative --out DIR
//        builds the structural negative cases used by fixtures/negative.json
//   s1_fixture_builder --verify FILE|msh:IN.msh OUT.cgns
//        reads a CGNS file back with the pinned CGNS 4.5.0 API and reports what it contains
//
// Byte-level corruption cases (truncation, magic patch, sparse extension) come from tools/make_negative.py.
//
// Mesh text format (one record per line, '#' starts a comment):
//   nodes <n>
//   vertex <i> <x> <y> <z>            (i is 1-based)
//   cells <type> <n>                  type in {HEXA_8, TETRA_4, PENTA_6}
//   cell <i> <n1> ... <nk>            (1-based connectivity)
//   bc <bc_name> <family|-> <first> <last>
#include <cgnslib.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void need(int rc, const char* what) {
  if (rc != CG_OK) throw std::runtime_error(std::string(what) + ": " + (cg_get_error() ? cg_get_error() : "CG_ERROR"));
}

int nodes_per(ElementType_t et) {
  switch (et) {
    case TETRA_4: return 4;
    case PENTA_6: return 6;
    case HEXA_8: return 8;
    default: return 0;
  }
}
const char* et_name(ElementType_t et) {
  switch (et) {
    case TETRA_4: return "TETRA_4";
    case PENTA_6: return "PENTA_6";
    case HEXA_8: return "HEXA_8";
    default: return "other";
  }
}
ElementType_t et_from(const std::string& s) {
  if (s == "TETRA_4") return TETRA_4;
  if (s == "PENTA_6") return PENTA_6;
  if (s == "HEXA_8") return HEXA_8;
  throw std::runtime_error("unsupported element type in mesh file: " + s);
}

struct Mesh {
  std::vector<double> xs, ys, zs;             // 0-based, three components
  std::vector<std::vector<cgsize_t>> cells;    // 1-based connectivity
  ElementType_t et = HEXA_8;
  std::string family = "interior";
  std::vector<std::tuple<std::string, std::string, cgsize_t, cgsize_t>> bcs;  // name, family, first, last
  std::string zone = "Zone";
  std::string note;
};

Mesh read_msh(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open " + path);
  Mesh m;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream ss(line);
    std::string key;
    ss >> key;
    if (key == "nodes") {
      int n = 0;
      ss >> n;
      m.xs.assign((size_t)n, 0.0);
      m.ys.assign((size_t)n, 0.0);
      m.zs.assign((size_t)n, 0.0);
    } else if (key == "vertex") {
      long i; double x, y, z;
      ss >> i >> x >> y >> z;
      if (i < 1 || (size_t)i > m.xs.size()) throw std::runtime_error("vertex index out of range");
      m.xs[(size_t)i - 1] = x;
      m.ys[(size_t)i - 1] = y;
      m.zs[(size_t)i - 1] = z;
    } else if (key == "cells") {
      std::string t; int n = 0;
      ss >> t >> n;
      m.et = et_from(t);
      m.cells.clear();
      m.cells.reserve((size_t)n);
    } else if (key == "cell") {
      long i;
      ss >> i;
      std::vector<cgsize_t> c;
      long v;
      while (ss >> v) c.push_back((cgsize_t)v);
      m.cells.push_back(c);
    } else if (key == "bc") {
      std::string name, fam;
      long first, last;
      ss >> name >> fam >> first >> last;
      m.bcs.emplace_back(name, fam, (cgsize_t)first, (cgsize_t)last);
    } else if (key == "note") {
      std::getline(ss, m.note);  // informational only
    } else if (key == "family") {
      ss >> m.family;
    } else if (key == "zone") {
      ss >> m.zone;
    } else {
      throw std::runtime_error("unknown record in mesh file: " + key);
    }
  }
  if (m.xs.empty() || m.cells.empty()) throw std::runtime_error("mesh file has no nodes or no cells");
  return m;
}

/// flat connectivity in CGNS element order (already 1-based, per-vertex padded to nodes_per)
std::vector<cgsize_t> flatten(const Mesh& m) {
  const int k = nodes_per(m.et);
  std::vector<cgsize_t> out;
  out.reserve(m.cells.size() * (size_t)k);
  for (auto& c : m.cells) {
    if ((int)c.size() != k) throw std::runtime_error("cell vertex count does not match element type");
    for (cgsize_t v : c) out.push_back(v);
  }
  return out;
}

void write_mesh(const std::string& path, const Mesh& m) {
  const cgsize_t nvert = (cgsize_t)m.xs.size();
  std::vector<cgsize_t> conn = flatten(m);
  const int k = nodes_per(m.et);

  int fn = 0, B = 0, Z = 0, S = 0, F = 0;
  need(cg_open(path.c_str(), CG_MODE_WRITE, &fn), "cg_open");
  struct Close { int& fn; ~Close() { cg_close(fn); } } closer{fn};

  need(cg_base_write(fn, "Base3D", 3, 3, &B), "cg_base_write");
  cgsize_t size[9];
  std::memset(size, 0, sizeof size);
  size[0] = nvert;
  // CGNS cg_zone_write Unstructured order is [NVertex, NCell3D, NBoundVertex].
  size[1] = k > 0 ? (cgsize_t)conn.size() / k : 0;
  size[2] = 0;
  need(cg_zone_write(fn, B, m.zone.c_str(), size, Unstructured, &Z), "cg_zone_write");
  int C = 0;
  need(cg_coord_write(fn, B, Z, RealDouble, "CoordinateX", m.xs.data(), &C), "coord X");
  need(cg_coord_write(fn, B, Z, RealDouble, "CoordinateY", m.ys.data(), &C), "coord Y");
  need(cg_coord_write(fn, B, Z, RealDouble, "CoordinateZ", m.zs.data(), &C), "coord Z");

  // base-level Family_t plus the FamilyName_t link from this zone to the family
  std::map<std::string, int> families;
  if (!m.family.empty()) {
    need(cg_family_write(fn, B, m.family.c_str(), &F), "cg_family_write");
    need(cg_family_name_write(fn, B, F, m.zone.c_str(), m.family.c_str()), "cg_family_name_write");
    families.insert({m.family, F});
  }
  need(cg_section_write(fn, B, Z, "elements", m.et, 1, size[1], 0, conn.data(), &S), "cg_section_write");

  for (auto& bc : m.bcs) {
    const std::string& name = std::get<0>(bc);
    const std::string& fam = std::get<1>(bc);
    const cgsize_t range[2] = {std::get<2>(bc), std::get<3>(bc)};
    int bid = 0;
    // ADF stores every BC point set as PointRange; the element range is carried in the two values
    need(cg_boco_write(fn, B, Z, name.c_str(), (BCType_t)CG_UserDefined, PointRange, 2, range, &bid), "cg_boco_write");
    if (!fam.empty() && fam != "-") {
      int bf = 0;
      auto it = families.find(fam);
      if (it == families.end()) {
        need(cg_family_write(fn, B, fam.c_str(), &bf), "cg_family_write for bc family");
        it = families.insert({fam, bf}).first;
      } else {
        bf = it->second;
      }
      need(cg_family_name_write(fn, B, bf, name.c_str(), fam.c_str()), "cg_family_name_write for bc");
    }
  }
}

struct Report {
  int nzones = 0;
  cgsize_t nvert = 0, nelt = 0;
  ElementType_t et = (ElementType_t)CG_Null;
  long long nan = 0, inf = 0, idx_low = 0, idx_high = 0;
  long long dup = 0, three = 0;
  double vol_lo = 0, vol_hi = 0, sum = 0;
  int nbocos = 0, nfamilies = 0;
  std::vector<double> cx, cy, cz;
  std::vector<std::string> bc_names, fam_links;
  std::string first_error;
};

Report read_back(const std::string& path) {
  Report r;
  int fn = 0;
  if (cg_open(path.c_str(), CG_MODE_READ, &fn) != CG_OK) {
    r.first_error = cg_get_error() ? cg_get_error() : "cg_open failed";
    return r;
  }
  const int B = 1;
  char zn[33];
  cgsize_t size[9];
  if (cg_nzones(fn, B, &r.nzones) != CG_OK || r.nzones < 1 || cg_zone_read(fn, B, 1, zn, size) != CG_OK) {
    r.first_error = cg_get_error() ? cg_get_error() : "no zone";
    cg_close(fn);
    return r;
  }
  r.nvert = size[0];
  cg_nfamilies(fn, B, &r.nfamilies);
  for (int F = 1; F <= r.nfamilies; ++F) {
    char fam[33]; int nb = 0, ng = 0, nn = 0;
    if (cg_family_read(fn, B, F, fam, &nb, &ng) != CG_OK) continue;
    cg_nfamily_names(fn, B, F, &nn);
    for (int N = 1; N <= nn; ++N) {
      char nm[33], f2[33];
      if (cg_family_name_read(fn, B, F, N, nm, f2) == CG_OK) r.fam_links.push_back(std::string(nm) + "->" + f2);
    }
  }
  int nsec = 0;
  if (cg_nsections(fn, B, 1, &nsec) != CG_OK || nsec < 1) {
    r.first_error = "no section";
    cg_close(fn);
    return r;
  }
  char nm[33];
  cgsize_t e1 = 0, e2 = 0;
  int bnd = 0, pflag = 0;
  if (cg_section_read(fn, B, 1, 1, nm, &r.et, &e1, &e2, &bnd, &pflag) != CG_OK) {
    r.first_error = cg_get_error() ? cg_get_error() : "cg_section_read failed";
    cg_close(fn);
    return r;
  }
  const int k = nodes_per(r.et);
  std::vector<cgsize_t> conn(k > 0 ? (size_t)((e2 - e1 + 1) * k) : 0);
  r.nelt = e2 - e1 + 1;
  if (k > 0 && cg_elements_read(fn, B, 1, 1, conn.data(), nullptr) != CG_OK) {
    r.first_error = cg_get_error() ? cg_get_error() : "cg_elements_read failed";
    cg_close(fn);
    return r;
  }
  for (cgsize_t v : conn) {
    if (v < 1) ++r.idx_low;
    if (v > r.nvert) ++r.idx_high;
  }
  std::vector<double> cx((size_t)r.nvert), cy((size_t)r.nvert), cz((size_t)r.nvert);
  const cgsize_t lo[1] = {1}, hi[1] = {r.nvert};
  if (cg_coord_read(fn, B, 1, "CoordinateX", RealDouble, lo, hi, cx.data()) != CG_OK ||
      cg_coord_read(fn, B, 1, "CoordinateY", RealDouble, lo, hi, cy.data()) != CG_OK ||
      cg_coord_read(fn, B, 1, "CoordinateZ", RealDouble, lo, hi, cz.data()) != CG_OK) {
    r.first_error = cg_get_error() ? cg_get_error() : "cg_coord_read failed";
    cg_close(fn);
    return r;
  }
  r.cx = cx;
  r.cy = cy;
  r.cz = cz;
  for (size_t i = 0; i < cx.size(); ++i)
    for (double v : {cx[i], cy[i], cz[i]}) {
      if (std::isnan(v)) ++r.nan;
      if (std::isinf(v)) ++r.inf;
    }

  if (cg_nbocos(fn, B, 1, &r.nbocos) != CG_OK) {
    r.bc_names.push_back(std::string("nbocos_err:") + (cg_get_error() ? cg_get_error() : "?"));
    r.nbocos = 0;
  }
  for (int i = 1; i <= r.nbocos; ++i) {
    char bn[33];
    BCType_t bt;
    PointSetType_t pt;
    cgsize_t np = 0;
    int ni = 0, nd = 0;
    cgsize_t nls = 0;
    DataType_t dt;
    cgsize_t pnts[2] = {0, 0};
    (void)dt; (void)nd;
    if (cg_boco_info(fn, B, 1, i, bn, &bt, &pt, &np, &ni, &nls, &dt, &nd) == CG_OK) {
      if (cg_boco_read(fn, B, 1, i, pnts, nullptr) != CG_OK) {
        r.bc_names.push_back(std::string(bn) + "/read_err:" + (cg_get_error() ? cg_get_error() : "?"));
      } else {
        r.bc_names.push_back(std::string(bn) + "/range[" + std::to_string((long long)pnts[0]) + "," +
                              std::to_string((long long)pnts[1]) + "]");
      }
    }
  }

  // volumes and face ownership for the tet / hex cases (single precision is enough for the report)
  auto at = [&](cgsize_t v) -> std::array<double, 3> {
    size_t i = (size_t)(v - 1);
    return i < cx.size() ? std::array<double, 3>{cx[i], cy[i], cz[i]} : std::array<double, 3>{0, 0, 0};
  };
  bool first = true;
  std::map<std::vector<cgsize_t>, int> owners;
  std::map<std::vector<cgsize_t>, int> seen_cells;
  if (r.et == TETRA_4) {
    static const int tri[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};
    for (size_t i = 0; i + 3 < conn.size(); i += 4) {
      auto p = at(conn[i]);
      auto q = at(conn[i + 1]);
      auto s = at(conn[i + 2]);
      auto t = at(conn[i + 3]);
      double u[3] = {q[0] - p[0], q[1] - p[1], q[2] - p[2]};
      double v2[3] = {s[0] - p[0], s[1] - p[1], s[2] - p[2]};
      double w[3] = {t[0] - p[0], t[1] - p[1], t[2] - p[2]};
      double cr[3] = {u[1] * v2[2] - u[2] * v2[1], u[2] * v2[0] - u[0] * v2[2], u[0] * v2[1] - u[1] * v2[0]};
      double vol = (cr[0] * w[0] + cr[1] * w[1] + cr[2] * w[2]) / 6.0;
      if (first) { r.vol_lo = r.vol_hi = vol; first = false; }
      r.vol_lo = std::min(r.vol_lo, vol);
      r.vol_hi = std::max(r.vol_hi, vol);
      r.sum += vol;
      std::vector<cgsize_t> key = {conn[i], conn[i + 1], conn[i + 2], conn[i + 3]};
      std::sort(key.begin(), key.end());
      if (++seen_cells[key] > 1) ++r.dup;
      for (int f = 0; f < 4; ++f) {
        std::vector<cgsize_t> k2 = {conn[i + tri[f][0]], conn[i + tri[f][1]], conn[i + tri[f][2]]};
        std::sort(k2.begin(), k2.end());
        ++owners[k2];
      }
    }
  }
  for (auto& kv : owners)
    if (kv.second >= 3) ++r.three;
  cg_close(fn);
  return r;
}

Mesh unit(double e_nan, bool inf_flag, std::vector<cgsize_t> conn) {
  Mesh m;
  m.xs = {0, 1, 0, 0};
  m.ys = {0, 0, 1, 0};
  m.zs = {0, 0, 0, 1};
  if (e_nan >= 0) m.xs[(size_t)e_nan] = std::nan("");
  if (inf_flag) m.ys[1] = INFINITY;
  m.et = TETRA_4;
  if (conn.empty()) conn = {1, 2, 3, 4};
  m.cells.push_back(conn);
  m.family = "interior";
  return m;
}

}  // namespace

int main(int argc, char** argv) {
  std::string mesh, out, dir;
  bool negative = false, verify = false, write_target = false;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    if (a == "--mesh" && i + 1 < argc) mesh = argv[++i];
    else if (a == "--out" && i + 1 < argc) {
      out = argv[++i];
      if (out.size() > 5 && out.compare(out.size() - 5, 5, ".cgns") == 0) write_target = true;
      else dir = out;
    }
    else if (a == "--negative") negative = true;
    else if (a == "--verify") verify = true;
  }
  auto report = [](const std::string& tag, const Report& r) {
    std::printf("%-30s nzones=%d nvert=%lld nelt=%lld et=%-8s nan=%lld inf=%lld idx<1=%lld idx>n=%lld "
                "dup=%lld faces>=3=%lld vol=[%.17g,%.17g] sum=%.17g nbocos=%d nfamilies=%d err=%s",
                tag.c_str(), r.nzones, (long long)r.nvert, (long long)r.nelt, et_name(r.et), r.nan, r.inf,
                r.idx_low, r.idx_high, r.dup, r.three, r.vol_lo, r.vol_hi, r.sum, r.nbocos, r.nfamilies,
                r.first_error.empty() ? "-" : r.first_error.c_str());
    if (!r.bc_names.empty()) {
      std::printf(" bcs=");
      for (auto& s : r.bc_names) std::printf("%s,", s.c_str());
    }
    if (!r.fam_links.empty()) {
      std::printf(" fam=");
      for (auto& s : r.fam_links) std::printf("%s,", s.c_str());
    }
    std::printf("\n");
    std::fflush(stdout);
  };

  if (verify) {
    for (int i = 1; i < argc; ++i)
      if (std::string(argv[i]).find(".cgns") != std::string::npos) report(argv[i], read_back(argv[i]));
    return 0;
  }

  if (!mesh.empty()) {
    Mesh m = read_msh(mesh);
    write_mesh(out.empty() ? "out.cgns" : out, m);
    (void)write_target;
    Report r = read_back(out);
    // R3: the stored coordinates must be bit-identical to what was handed to the writer
    long long mismatch = 0;
    for (size_t i = 0; i < r.cx.size(); ++i) {
      if (std::memcmp(&r.cx[i], &m.xs[i], sizeof(double)) != 0) ++mismatch;
      if (std::memcmp(&r.cy[i], &m.ys[i], sizeof(double)) != 0) ++mismatch;
      if (std::memcmp(&r.cz[i], &m.zs[i], sizeof(double)) != 0) ++mismatch;
    }
    std::printf("%-30s nvert=%zu coords_bitexact=%s\n", mesh.c_str(), m.xs.size(),
                mismatch == 0 ? "yes" : ("NO(" + std::to_string(mismatch) + " of " + std::to_string(3 * m.xs.size()) + ")").c_str());
    report(mesh + " -> " + out, r);
    return 0;
  }

  if (!negative) {
    std::fprintf(stderr, "usage: s1_fixture_builder --mesh IN.msh --out OUT.cgns | --negative --out DIR | --verify F...\n");
    return 2;
  }

  // ---- structural negative cases (fixtures/negative.json) --------------------------------------
  write_mesh(dir + "/neg_nan_coordinates.cgns", unit(2, false, {}));
  write_mesh(dir + "/neg_inf_coordinates.cgns", unit(-1, true, {}));
  write_mesh(dir + "/neg_index_zero.cgns", unit(-1, false, {0, 2, 3, 4}));
  write_mesh(dir + "/neg_index_out_of_range.cgns", unit(-1, false, {1, 2, 3, 99}));

  {  // unsupported element type
    Mesh m;
    m.xs = {0, 1, 0, 0, 1, 0};
    m.ys = {0, 0, 1, 0, 0, 1};
    m.zs = {0, 0, 0, 1, 1, 1};
    m.et = PENTA_6;
    m.cells.push_back({1, 2, 3, 4, 5, 6});
    write_mesh(dir + "/neg_penta_unsupported.cgns", m);
  }
  {  // duplicated element
    Mesh m;
    m.xs = {0, 1, 0, 0};
    m.ys = {0, 0, 1, 0};
    m.zs = {0, 0, 0, 1};
    m.et = TETRA_4;
    m.cells.push_back({1, 2, 3, 4});
    m.cells.push_back({1, 2, 3, 4});
    write_mesh(dir + "/neg_duplicate_cell.cgns", m);
  }
  {  // one face with three owners
    Mesh m;
    m.xs = {0, 1, 0, 0, 0};
    m.ys = {0, 0, 1, 0, 0};
    m.zs = {0, 0, 0, 1, -1};
    m.et = TETRA_4;
    m.cells.push_back({1, 2, 3, 4});
    m.cells.push_back({1, 2, 3, 5});
    m.cells.push_back({1, 2, 3, 4});
    write_mesh(dir + "/neg_face_three_owners.cgns", m);
  }
  {  // zero volume cell (four coplanar nodes)
    Mesh m;
    m.xs = {0, 1, 0, 0};
    m.ys = {0, 0, 1, 0};
    m.zs = {0, 0, 0, 0};
    m.et = TETRA_4;
    m.cells.push_back({1, 2, 3, 4});
    write_mesh(dir + "/neg_zero_volume_cell.cgns", m);
  }
  {  // sliver set that must stay inside the threshold (exact volume 5e-13, aspect ratio 1e6)
    // Exact rational volume over the stored doubles is 3*e^2/6 = e^2/2 = 5e-13 (e = 1e-6);
    // the naive double face-sum kernel cannot reproduce that value at the frozen 1e-12
    // relative tolerance (its absolute rounding floor is ~1e-17, i.e. ~2e-5 relative here),
    // so this case fails loudly unless the compensated (double-double) kernel is used.
    const double e = 1e-6;
    Mesh m;
    m.xs = {0, 1, 0.5, 0.5};
    m.ys = {0, 0, e, 0.5 * e};
    m.zs = {0, 0, 0, 3.0 * e};
    m.et = TETRA_4;
    m.cells.push_back({1, 2, 3, 4});
    write_mesh(dir + "/neg_sliver_cells.cgns", m);
  }
  {  // BC range beyond the element range
    Mesh m;
    m.xs = {0, 1, 1, 0, 0, 1, 1, 0};
    m.ys = {0, 0, 1, 1, 0, 0, 1, 1};
    m.zs = {0, 0, 0, 0, 1, 1, 1, 1};
    m.et = HEXA_8;
    m.cells.push_back({1, 2, 3, 4, 5, 6, 7, 8});
    m.family = "wall";
    m.bcs.emplace_back("inlet_wall", "wall", 1, 99);
    write_mesh(dir + "/neg_bc_range_out_of_bounds.cgns", m);
  }
  {  // boundary condition declaring one face while the mesh leaves the rest undeclared
    Mesh m;
    // two hexes sharing the x=1 face: 12 nodes, 2 cells, 11 singly-owned boundary faces
    m.xs = {0, 1, 1, 0, 0, 1, 1, 0, 2, 2, 1, 1};
    m.ys = {0, 0, 1, 1, 0, 0, 1, 1, 0, 1, 1, 0};
    m.zs = {0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1};
    m.et = HEXA_8;
    m.cells.push_back({1, 2, 3, 4, 5, 6, 7, 8});
    m.cells.push_back({2, 9, 10, 3, 6, 11, 12, 7});
    m.family = "wall";
    m.bcs.emplace_back("one_face_only", "wall", 3, 3);  // 1 of 11 boundary faces declared
    write_mesh(dir + "/neg_undeclared_boundary.cgns", m);
  }
  {  // a base with no zone at all
    int fn = 0, B = 0;
    need(cg_open((dir + "/neg_no_zone.cgns").c_str(), CG_MODE_WRITE, &fn), "cg_open");
    need(cg_base_write(fn, "Base3D", 3, 3, &B), "cg_base_write");
    cg_close(fn);
  }
  {  // a Structured zone, which S1 refuses to read (R6 / design 4.1 ZoneNotSupported)
    int fn = 0, B = 0, Z = 0;
    need(cg_open((dir + "/neg_structured_zone.cgns").c_str(), CG_MODE_WRITE, &fn), "cg_open");
    need(cg_base_write(fn, "Base3D", 3, 3, &B), "cg_base_write");
    const cgsize_t size[9] = {2, 3, 4, 1, 2, 3, 0, 0, 0};
    need(cg_zone_write(fn, B, "StructuredZone", size, Structured, &Z), "cg_zone_write");
    cg_close(fn);
  }
  std::printf("built structural negative cases in %s\n", dir.c_str());
  return 0;
}
