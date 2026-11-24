// ============================================================================
// ① 役割 (Role):
//   CGNS/ADF ファイル読込と rans::Mesh への変換。幾何(面センサス・補償演算)は
//   UnstructuredMeshBuilder へ抽出済みのため、ここでは CGNS API の解析のみを担当する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//   - CgnsMeshReader::build(): CGNS 4.5 API で HEXA_8/TETRA_4 体積セルと Boco(境界要素)を読み、
//     builder へ受け渡す。節点大域 id = zone_vbase + (CGNS 1 始まり id - 1)。
//   - Boco が 1 つも無いファイルは全境界面を "default" patch に束ねる(従来動作)。
// ③ 対応する設計書セクション (Design Reference):
//   - docs/architecture_design.md §6.1, §7.1
//   - docs/mesh_io_gap_20261121.md ⑦(共有ビルダ抽出)
// ============================================================================
#include "rans/mesh/cgns_reader.hpp"

#include <cgnslib.h>
#include <sys/stat.h>

#include <cmath>
#include <cstring>
#include <string>
#include <unordered_map>
#include <vector>

#include "rans/core/state.hpp"
#include "rans/mesh/unstructured_builder.hpp"

#ifndef CGN_MAX_NAMELEN
#define CGN_MAX_NAMELEN 32
#endif

namespace rans {
namespace {

enum class ElemKind : std::uint8_t { Hex, Tet, Quad, Tri };

int nnpe(ElemKind k) {
  switch (k) {
    case ElemKind::Hex: return 8;
    case ElemKind::Tet:
    case ElemKind::Quad: return 4;
    case ElemKind::Tri: return 3;
  }
  return 0;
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
  std::vector<double> coords;  // SoA: [x.., y.., z..]
  std::vector<CgSection> sections;
  std::vector<CgBoco> bocos;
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

  UnstructuredMeshBuilder builder(path_);
  for (const CgZone& z : zones) {
    for (std::int64_t k = 0; k < z.n_node; ++k) {
      const std::size_t nk = static_cast<std::size_t>(k);
      builder.add_node(z.coords[nk], z.coords[static_cast<std::size_t>(z.n_node) + nk],
                       z.coords[static_cast<std::size_t>(2 * z.n_node) + nk]);
    }
  }

  for (std::size_t zi = 0; zi < zones.size(); ++zi) {
    const CgZone& z = zones[zi];
    const std::int64_t vbase = zone_vbase[zi];
    for (const CgSection& sec : z.sections) {
      if (sec.kind != ElemKind::Hex && sec.kind != ElemKind::Tet) continue;
      const CellKind ck = (sec.kind == ElemKind::Hex) ? CellKind::Hex : CellKind::Tet;
      const int npe = nnpe(sec.kind);
      for (std::int64_t e = 0; e < sec.n_elem(); ++e) {
        long long ids[8];
        // 節点 id は大域(add_node 順 = zone_vbase + CGNS id - 1)で渡す。
        for (int i = 0; i < npe; ++i) {
          const std::int64_t vid = sec.conn[static_cast<std::size_t>(e * npe + i)];
          if (vid < 1 || vid > z.n_node) {
            throw SolverError(ErrCode::InvalidMesh, "CGNS connectivity out of range", z.name);
          }
          ids[i] = vbase + vid - 1;
        }
        builder.add_cell(ck, ids);
      }
    }
  }
  if (builder.n_cells() == 0) {
    throw SolverError(ErrCode::InvalidMesh, "CGNS mesh contains no volume cells", path_);
  }

  bool has_bocos = false;
  for (std::size_t zi = 0; zi < zones.size(); ++zi) {
    const CgZone& z = zones[zi];
    const std::int64_t vbase = zone_vbase[zi];
    for (const CgBoco& bc : z.bocos) {
      has_bocos = true;
      auto it_map = bc_map_.find(bc.name);
      const std::string pname = (it_map != bc_map_.end()) ? it_map->second : bc.name;
      auto add_elem = [&](std::int64_t elem_id) {
        for (const CgSection& sec : z.sections) {
          if ((sec.kind != ElemKind::Quad && sec.kind != ElemKind::Tri) ||
              elem_id < sec.first || elem_id > sec.last) continue;
          const int fl = nnpe(sec.kind);
          long long ids[4];
          for (int i = 0; i < fl; ++i) {
            const std::int64_t vid = sec.conn[static_cast<std::size_t>((elem_id - sec.first) * fl + i)];
            if (vid < 1 || vid > z.n_node) {
              throw SolverError(ErrCode::InvalidMesh, "CGNS connectivity out of range", z.name);
            }
            ids[i] = vbase + vid - 1;
          }
          builder.add_patch_face(pname, ids, fl);
          return;
        }
        throw SolverError(ErrCode::InvalidBc, "boco element matches no boundary element section",
                          path_ + " / boco=" + bc.name);
      };
      if (bc.pointset == "ElementRange") for (std::int64_t id = bc.first; id <= bc.last; ++id) add_elem(id);
      else if (bc.pointset == "ElementList") for (std::int64_t id : bc.points) add_elem(id);
    }
  }
  if (!has_bocos) builder.set_default_patch("default");

  return builder.build();
}

}  // namespace rans
