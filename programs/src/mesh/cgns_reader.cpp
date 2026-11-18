// ============================================================================
// ① 役割 (Role):
//    CGNS/ADF ファイル読込・面センサス構築・倍々精度補償幾何計算・rans::Mesh 変換の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - CgnsMeshReader::build(): CGNS 4.5 API による HEXA_8/TETRA_4 格子および Boco 読込、
//      補償加算(DD)による面法線 ΔS・セル体積 ΔV・重心・投影距離計算
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.1, §7.1
//    - docs/refactoring_implementation_plan.md Task 1
// ============================================================================
#include "rans/mesh/cgns_reader.hpp"

#include <cgnslib.h>
#include <sys/stat.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <unordered_map>
#include <vector>

#include "rans/core/state.hpp"

#ifndef CGN_MAX_NAMELEN
#define CGN_MAX_NAMELEN 32
#endif

namespace rans {
namespace {

struct DD {
  double hi = 0.0, lo = 0.0;
  static DD two_sum(double a, double b) {
    const double s = a + b, bb = s - a;
    return {s, (a - (s - bb)) + (b - bb)};
  }
  static DD two_prod(double a, double b) {
    const double p = a * b;
    return {p, std::fma(a, b, -p)};
  }
  DD& operator+=(double v) {
    DD t = two_sum(hi, v);
    lo += t.lo;
    const double nh = t.hi + lo;
    lo -= (nh - t.hi);
    hi = nh;
    return *this;
  }
  DD& operator+=(const DD& o) {
    DD r = two_sum(hi, o.hi);
    r.lo += lo + o.lo;
    const double nh = r.hi + r.lo;
    r.lo -= (nh - r.hi);
    r.hi = nh;
    return *this = r;
  }
  double d() const { return hi + lo; }
};

struct DD3 { DD x, y, z; };

void loop_area(const double* pts, int n, DD3& S) {
  S = {};
  for (int i = 1; i + 1 < n; ++i) {
    const double* p0 = pts + 3 * i;
    const double* p1 = pts + 3 * (i + 1);
    const double x0 = p0[0] - pts[0], y0 = p0[1] - pts[1], z0 = p0[2] - pts[2];
    const double x1 = p1[0] - pts[0], y1 = p1[1] - pts[1], z1 = p1[2] - pts[2];
    auto add_c = [](DD& dst, double u0, double v1, double u1, double v0) {
      DD p = DD::two_prod(u0, v1), q = DD::two_prod(u1, v0);
      p += -q.hi;
      p.lo += -q.lo;
      dst += p.hi;
      dst.lo += p.lo;
    };
    add_c(S.x, y0, z1, z0, y1);
    add_c(S.y, z0, x1, x0, z1);
    add_c(S.z, x0, y1, y0, x1);
  }
  S.x.hi *= 0.5; S.x.lo *= 0.5;
  S.y.hi *= 0.5; S.y.lo *= 0.5;
  S.z.hi *= 0.5; S.z.lo *= 0.5;
}

double dot_dd(const DD3& S, const double* d) {
  DD acc;
  for (int a = 0; a < 3; ++a) {
    const DD& c = (a == 0) ? S.x : (a == 1 ? S.y : S.z);
    DD p = DD::two_prod(c.hi, d[a]);
    acc += p.hi;
    acc.lo += p.lo;
    acc += c.lo * d[a];
  }
  return acc.d();
}

enum class ElemKind { Hex, Tet, Quad, Tri };
constexpr int kHexLoops[6][4] = {{0, 4, 7, 3}, {0, 1, 5, 4}, {1, 2, 6, 5},
                                 {2, 3, 7, 6}, {0, 3, 2, 1}, {4, 5, 6, 7}};
constexpr int kTetLoops[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};

int nnpe(ElemKind k) {
  switch (k) {
    case ElemKind::Hex: return 8;
    case ElemKind::Tet: return 4;
    case ElemKind::Quad: return 4;
    case ElemKind::Tri: return 3;
  }
  return 0;
}

std::uint64_t hash_verts(const std::int64_t* v, int n) {
  std::uint64_t h = 0x243f6a8885a308d3ull;
  for (int i = 0; i < n; ++i) {
    std::uint64_t x = h ^ (static_cast<std::uint64_t>(v[i]) + 0x9e3779b97f4a7c15ull);
    x += 0x9e3779b97f4a7c15ull;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
    h = x ^ (x >> 31);
  }
  return h;
}

struct CgSection {
  ElemKind kind;
  std::int64_t first = 0, last = 0;
  std::vector<std::int64_t> conn;
  std::int64_t n_elem() const { return last - first + 1; }
};

struct CgBoco {
  std::string name, pointset;
  std::int64_t first = 0, last = 0;
  std::vector<std::int64_t> points;
};

struct CgZone {
  std::string name;
  std::int64_t n_node = 0;
  std::vector<double> coords;
  std::vector<CgSection> sections;
  std::vector<CgBoco> bocos;
};

struct FaceCandidate {
  std::uint64_t key = 0;
  std::array<std::int64_t, 4> sorted_v{-1, -1, -1, -1};
  int n_v = 0;
  long long owner = -1, neighbour = -1;
  double area_vec[3]{}, centroid[3]{}, area = 0.0;
};

void cg_require(int rc, const std::string& what, const std::string& path) {
  if (rc != CG_OK) {
    const char* err = cg_get_error();
    throw SolverError(ErrCode::InvalidMesh, what + (err ? std::string(": ") + err : ""), path);
  }
}

struct CgFileGuard {
  int fn = -1;
  ~CgFileGuard() { if (fn >= 0) cg_close(fn); }
};

CgZone read_cgns_zone(int fn, int z, const std::string& path) {
  CgZone zone;
  char zname[CGN_MAX_NAMELEN + 1] = {0};
  cgsize_t zsize[9] = {0};
  cg_require(cg_zone_read(fn, 1, z, zname, zsize), "cg_zone_read", path);
  zone.name = zname;
  ZoneType_t ztype = ZoneTypeNull;
  cg_require(cg_zone_type(fn, 1, z, &ztype), "cg_zone_type", zone.name);
  if (ztype != Unstructured) {
    throw SolverError(ErrCode::InvalidMesh, "only Unstructured CGNS zones are supported", zone.name);
  }
  zone.n_node = zsize[0];
  if (zone.n_node < 1) throw SolverError(ErrCode::InvalidMesh, "zone has non-positive nodes", zone.name);

  int ncoord = 0;
  cg_require(cg_ncoords(fn, 1, z, &ncoord), "cg_ncoords", zone.name);
  if (ncoord != 3) throw SolverError(ErrCode::CountMismatch, "expected 3 coordinate arrays", zone.name);
  zone.coords.assign(static_cast<std::size_t>(3 * zone.n_node), 0.0);
  const cgsize_t lo3[3] = {1, 1, 1}, hi3[3] = {zone.n_node, 1, 1};
  static const char* axes[3] = {"CoordinateX", "CoordinateY", "CoordinateZ"};
  for (int i = 0; i < 3; ++i) {
    DataType_t dt = DataTypeNull;
    char cname[CGN_MAX_NAMELEN + 1] = {0};
    cg_require(cg_coord_info(fn, 1, z, i + 1, &dt, cname), "cg_coord_info", zone.name);
    int axis = -1;
    for (int a = 0; a < 3; ++a) if (std::strcmp(cname, axes[a]) == 0) axis = a;
    if (axis < 0) throw SolverError(ErrCode::InvalidMesh, "unexpected coordinate name", cname);
    double* dst = zone.coords.data() + static_cast<std::size_t>(axis) * zone.n_node;
    if (dt == RealDouble) {
      cg_require(cg_coord_read(fn, 1, z, cname, RealDouble, lo3, hi3, dst), "cg_coord_read", zone.name);
    } else if (dt == RealSingle) {
      std::vector<float> tmp(static_cast<std::size_t>(zone.n_node));
      cg_require(cg_coord_read(fn, 1, z, cname, RealSingle, lo3, hi3, tmp.data()), "cg_coord_read", zone.name);
      for (std::size_t k = 0; k < tmp.size(); ++k) dst[k] = tmp[k];
    } else {
      throw SolverError(ErrCode::InvalidMesh, "unsupported coordinate datatype", cname);
    }
    for (std::int64_t k = 0; k < zone.n_node; ++k) {
      if (!std::isfinite(dst[k])) throw SolverError(ErrCode::NonFiniteState, "non-finite CGNS coord", zone.name);
    }
  }

  int nsec = 0;
  cg_require(cg_nsections(fn, 1, z, &nsec), "cg_nsections", zone.name);
  for (int s = 1; s <= nsec; ++s) {
    char sname[CGN_MAX_NAMELEN + 1] = {0};
    ElementType_t etype = ElementTypeNull;
    cgsize_t first = 0, last = 0, dsize = 0;
    int nbndry = 0, pflag = 0;
    cg_require(cg_section_read(fn, 1, z, s, sname, &etype, &first, &last, &nbndry, &pflag), "cg_section_read", zone.name);
    const char* ename = cg_ElementTypeName(etype);
    ElemKind kind;
    if (std::strcmp(ename, "HEXA_8") == 0) kind = ElemKind::Hex;
    else if (std::strcmp(ename, "TETRA_4") == 0) kind = ElemKind::Tet;
    else if (std::strcmp(ename, "QUAD_4") == 0) kind = ElemKind::Quad;
    else if (std::strcmp(ename, "TRI_3") == 0) kind = ElemKind::Tri;
    else throw SolverError(ErrCode::InvalidMesh, std::string("unsupported CGNS element: ") + ename, zone.name);
    cg_require(cg_ElementDataSize(fn, 1, z, s, &dsize), "cg_ElementDataSize", zone.name);
    std::vector<cgsize_t> raw(static_cast<std::size_t>(dsize));
    cg_require(cg_elements_read(fn, 1, z, s, raw.data(), nullptr), "cg_elements_read", zone.name);
    zone.sections.push_back(CgSection{kind, first, last, std::vector<std::int64_t>(raw.begin(), raw.end())});
  }

  int nboco = 0;
  cg_require(cg_nbocos(fn, 1, z, &nboco), "cg_nbocos", zone.name);
  for (int b = 1; b <= nboco; ++b) {
    char bcname[CGN_MAX_NAMELEN + 1] = {0};
    BCType_t btype = BCTypeNull;
    PointSetType_t pset = PointSetTypeNull;
    cgsize_t npnts = 0, nfl = 0;
    int nidx[3] = {0}, nds = 0;
    DataType_t ndt = DataTypeNull;
    cg_require(cg_boco_info(fn, 1, z, b, bcname, &btype, &pset, &npnts, nidx, &nfl, &ndt, &nds), "cg_boco_info", zone.name);
    std::vector<cgsize_t> pnts(static_cast<std::size_t>(npnts));
    if (npnts > 0) cg_require(cg_boco_read(fn, 1, z, b, pnts.data(), nullptr), "cg_boco_read", bcname);
    CgBoco bc{bcname, cg_PointSetTypeName(pset), 0, 0, {}};
    if ((bc.pointset == "ElementRange" || bc.pointset == "PointRange") && pnts.size() >= 2) {
      bc.first = pnts[0];
      bc.last = pnts[1];
    } else {
      bc.points.assign(pnts.begin(), pnts.end());
    }
    zone.bocos.push_back(std::move(bc));
  }
  return zone;
}

}  // namespace

CgnsMeshReader::CgnsMeshReader(std::string path, std::unordered_map<std::string, std::string> bc_map)
    : path_(std::move(path)), bc_map_(std::move(bc_map)) {}

Mesh CgnsMeshReader::build() const {
  struct stat st;
  if (::stat(path_.c_str(), &st) != 0) throw SolverError(ErrCode::InvalidMesh, "CGNS file does not exist", path_);
  CgFileGuard cg;
  if (cg_open(path_.c_str(), CG_MODE_READ, &cg.fn) != CG_OK) cg_require(CG_ERROR, "cg_open failed", path_);

  char bname[CGN_MAX_NAMELEN + 1] = {0};
  int cdim = 0, pdim = 0, nzones = 0;
  cg_require(cg_base_read(cg.fn, 1, bname, &cdim, &pdim), "cg_base_read", path_);
  cg_require(cg_nzones(cg.fn, 1, &nzones), "cg_nzones", path_);
  if (nzones < 1) throw SolverError(ErrCode::InvalidMesh, "CGNS base contains no zones", path_);

  std::vector<CgZone> zones(static_cast<std::size_t>(nzones));
  std::vector<std::int64_t> zone_vbase(zones.size(), 0);
  std::int64_t total_v = 0;
  for (int z = 1; z <= nzones; ++z) {
    zones[static_cast<std::size_t>(z - 1)] = read_cgns_zone(cg.fn, z, path_);
    zone_vbase[static_cast<std::size_t>(z - 1)] = total_v;
    total_v += zones[static_cast<std::size_t>(z - 1)].n_node;
  }

  struct CellRef { std::size_t z, s; std::int64_t e; ElemKind kind; };
  std::vector<CellRef> cells;
  for (std::size_t zi = 0; zi < zones.size(); ++zi)
    for (std::size_t si = 0; si < zones[zi].sections.size(); ++si) {
      const CgSection& sec = zones[zi].sections[si];
      if (sec.kind == ElemKind::Hex || sec.kind == ElemKind::Tet)
        for (std::int64_t e = 0; e < sec.n_elem(); ++e) cells.push_back({zi, si, e, sec.kind});
    }
  if (cells.empty()) throw SolverError(ErrCode::InvalidMesh, "CGNS mesh contains no volume cells", path_);

  Mesh mesh;
  const std::size_t nc = cells.size();
  mesh.n_cells = static_cast<long long>(nc);
  mesh.cell_volume.resize(nc);
  mesh.cell_inv_volume.resize(nc);
  mesh.cell_centroid.resize(3 * nc);
  mesh.cell_h.resize(nc);

  std::vector<FaceCandidate> cands;
  std::unordered_map<std::uint64_t, std::vector<std::size_t>> face_buckets;

  for (std::size_t ci = 0; ci < nc; ++ci) {
    const CellRef& cr = cells[ci];
    const CgZone& z = zones[cr.z];
    const CgSection& sec = z.sections[cr.s];
    const int npe = nnpe(cr.kind);
    const std::size_t nnode = static_cast<std::size_t>(z.n_node);
    const std::int64_t* vids = sec.conn.data() + static_cast<std::size_t>(cr.e) * npe;
    double pts[8][3], cc[3] = {0.0, 0.0, 0.0};
    for (int i = 0; i < npe; ++i) {
      const std::int64_t vid = vids[i];
      if (vid < 1 || vid > z.n_node) throw SolverError(ErrCode::InvalidMesh, "CGNS connectivity out of range", z.name);
      const std::size_t id = static_cast<std::size_t>(vid - 1);
      for (int d = 0; d < 3; ++d) {
        pts[i][d] = z.coords[static_cast<std::size_t>(d) * nnode + id];
        cc[d] += pts[i][d] / npe;
      }
    }
    for (int d = 0; d < 3; ++d) mesh.cell_centroid[3 * ci + static_cast<std::size_t>(d)] = cc[d];

    const int nf = (cr.kind == ElemKind::Hex) ? 6 : 4;
    const int fl = (cr.kind == ElemKind::Hex) ? 4 : 3;
    DD vol_acc;
    double max_area = 0.0;
    for (int f = 0; f < nf; ++f) {
      const int* loop = (cr.kind == ElemKind::Hex) ? kHexLoops[f] : kTetLoops[f];
      std::array<std::int64_t, 4> sv{-1, -1, -1, -1};
      for (int i = 0; i < fl; ++i) sv[static_cast<std::size_t>(i)] = zone_vbase[cr.z] + vids[loop[i]];
      std::sort(sv.begin(), sv.begin() + fl);
      const std::uint64_t key = hash_verts(sv.data(), fl);
      int start = 0;
      for (int i = 0; i < fl; ++i) if (zone_vbase[cr.z] + vids[loop[i]] == sv[0]) { start = i; break; }
      double fpts[4][3], fc[3] = {0.0, 0.0, 0.0};
      for (int i = 0; i < fl; ++i) {
        const int lid = loop[(start + i) % fl];
        for (int d = 0; d < 3; ++d) { fpts[i][d] = pts[lid][d]; fc[d] += pts[lid][d] / fl; }
      }
      DD3 Sf;
      loop_area(fpts[0], fl, Sf);
      const double dv[3] = {fpts[0][0] - pts[0][0], fpts[0][1] - pts[0][1], fpts[0][2] - pts[0][2]};
      vol_acc += dot_dd(Sf, dv);
      const double sx = Sf.x.d(), sy = Sf.y.d(), sz = Sf.z.d();
      const double farea = std::hypot(std::hypot(sx, sy), sz);
      max_area = std::max(max_area, farea);

      std::size_t hit = std::numeric_limits<std::size_t>::max();
      for (std::size_t idx : face_buckets[key]) {
        if (cands[idx].n_v == fl && cands[idx].sorted_v == sv) { hit = idx; break; }
      }
      if (hit == std::numeric_limits<std::size_t>::max()) {
        FaceCandidate fcnd{key, sv, fl, static_cast<long long>(ci), -1, {sx, sy, sz}, {fc[0], fc[1], fc[2]}, farea};
        face_buckets[key].push_back(cands.size());
        cands.push_back(fcnd);
      } else {
        if (cands[hit].neighbour >= 0) throw SolverError(ErrCode::InvalidMesh, "non-manifold face in CGNS", path_);
        cands[hit].neighbour = static_cast<long long>(ci);
      }
    }
    const double vol = vol_acc.d() / 3.0;
    if (!std::isfinite(vol) || !(vol > 0.0)) throw SolverError(ErrCode::InvalidMesh, "non-positive CGNS volume", path_);
    mesh.cell_volume[ci] = vol;
    mesh.cell_inv_volume[ci] = 1.0 / vol;
    mesh.cell_h[ci] = (max_area > 0.0) ? (3.0 * vol / max_area) : 0.0;
  }

  auto make_geom = [&](const FaceCandidate& fcnd) -> FaceGeom {
    FaceGeom fg;
    fg.owner = fcnd.owner;
    fg.neighbour = fcnd.neighbour;
    fg.area = fcnd.area;
    for (int d = 0; d < 3; ++d) {
      fg.area_vec[d] = fcnd.area_vec[d];
      fg.normal[d] = fcnd.area_vec[d] / fcnd.area;
      fg.centroid[d] = fcnd.centroid[d];
    }
    const std::size_t co = static_cast<std::size_t>(fg.owner);
    for (int d = 0; d < 3; ++d)
      fg.d_owner += (fg.centroid[d] - mesh.cell_centroid[3 * co + static_cast<std::size_t>(d)]) * fg.normal[d];
    if (fg.neighbour >= 0) {
      const std::size_t cn = static_cast<std::size_t>(fg.neighbour);
      for (int d = 0; d < 3; ++d)
        fg.d_neighbour += (mesh.cell_centroid[3 * cn + static_cast<std::size_t>(d)] - fg.centroid[d]) * fg.normal[d];
    }
    return fg;
  };

  for (const FaceCandidate& fcnd : cands) if (fcnd.neighbour >= 0) mesh.faces.push_back(make_geom(fcnd));
  mesh.n_interior_faces = static_cast<long long>(mesh.faces.size());

  std::unordered_map<std::uint64_t, std::vector<long long>> bnd_lookup;
  std::vector<const FaceCandidate*> bnd_cands;
  for (const FaceCandidate& fcnd : cands) {
    if (fcnd.neighbour < 0) {
      const long long fid = static_cast<long long>(mesh.faces.size());
      mesh.faces.push_back(make_geom(fcnd));
      bnd_lookup[fcnd.key].push_back(fid);
      bnd_cands.push_back(&fcnd);
    }
  }
  mesh.n_boundary_faces = static_cast<long long>(mesh.faces.size()) - mesh.n_interior_faces;

  bool has_bocos = false;
  for (const CgZone& z : zones) if (!z.bocos.empty()) has_bocos = true;
  if (!has_bocos) {
    BoundaryPatch def{"default", {}};
    for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(mesh.faces.size()); ++fi)
      def.face_ids.push_back(fi);
    mesh.patches.push_back(std::move(def));
  } else {
    std::unordered_map<std::string, std::size_t> pmap;
    for (std::size_t zi = 0; zi < zones.size(); ++zi) {
      const CgZone& z = zones[zi];
      for (const CgBoco& bc : z.bocos) {
        auto it_map = bc_map_.find(bc.name);
        const std::string pname = (it_map != bc_map_.end()) ? it_map->second : bc.name;
        if (pmap.find(pname) == pmap.end()) {
          pmap[pname] = mesh.patches.size();
          mesh.patches.push_back(BoundaryPatch{pname, {}});
        }
        BoundaryPatch& patch = mesh.patches[pmap[pname]];
        auto add_elem = [&](std::int64_t elem_id) {
          for (const CgSection& sec : z.sections) {
            if ((sec.kind != ElemKind::Quad && sec.kind != ElemKind::Tri) ||
                elem_id < sec.first || elem_id > sec.last) continue;
            const int fl = nnpe(sec.kind);
            const std::int64_t* ids = sec.conn.data() + static_cast<std::size_t>(elem_id - sec.first) * fl;
            std::array<std::int64_t, 4> sv{-1, -1, -1, -1};
            for (int i = 0; i < fl; ++i) sv[static_cast<std::size_t>(i)] = zone_vbase[zi] + ids[i];
            std::sort(sv.begin(), sv.begin() + fl);
            const std::uint64_t key = hash_verts(sv.data(), fl);
            for (long long fid : bnd_lookup[key]) {
              const FaceCandidate* fc = bnd_cands[static_cast<std::size_t>(fid - mesh.n_interior_faces)];
              if (fc->n_v == fl && fc->sorted_v == sv) { patch.face_ids.push_back(fid); return; }
            }
          }
        };
        if (bc.pointset == "ElementRange") for (std::int64_t id = bc.first; id <= bc.last; ++id) add_elem(id);
        else if (bc.pointset == "ElementList") for (std::int64_t id : bc.points) add_elem(id);
      }
    }
  }

  mesh.validate();
  return mesh;
}

}  // namespace rans
