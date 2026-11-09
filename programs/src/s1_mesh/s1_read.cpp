// s1_read.cpp - CGNS/ADF reader and writer for the S1 mesh module.
// Uses the official CGNS-4.5.0 API (signatures verified against
// build/CGNS-4.5.0/src/cgnslib.h; ADF-only build, CGNS_64BIT=1).
// Frozen error vocabulary: s1_core.hpp ErrCode + negative.json.
#include "s1_mesh.hpp"

#include <cgnslib.h>

#include <cmath>
#include <cstdio>
#include <cstring>
#include <sys/stat.h>
#include <unordered_map>

// CGNS name buffers: 32 chars + NUL (cgnslib.h name-length convention).
#ifndef CGN_MAX_NAMELEN
#define CGN_MAX_NAMELEN 32
#endif

namespace s1 {
namespace {

std::string cgerr() {
  const char* e = cg_get_error();
  return e ? std::string(e) : std::string();
}

[[noreturn]] void cgfail(ErrCode code, const std::string& what, const std::string& ctx) {
  throw S1Error(code, what, ctx, cgerr());
}

void require(const std::string& path, int rc, const std::string& what) {
  if (rc != CG_OK) cgfail(ErrCode::CgnsError, what, path);
}

BCType_t bc_type_from_name(const std::string& name) {
  for (int i = 0; i <= FamilySpecified; ++i) {
    const char* n = cg_BCTypeName(static_cast<BCType_t>(i));
    if (n && name == n) return static_cast<BCType_t>(i);
  }
  return FamilySpecified;
}

PointSetType_t ptset_from_name(const std::string& name) {
  for (int i = 0; i < NofValidPointSetTypes; ++i) {
    const char* n = cg_PointSetTypeName(static_cast<PointSetType_t>(i));
    if (n && name == n) return static_cast<PointSetType_t>(i);
  }
  return PointList;
}

}  // namespace

// ---------------------------------------------------------------------------
// Kind helpers
// ---------------------------------------------------------------------------
const char* kind_name(Kind k) {
  switch (k) {
    case Kind::Hex: return "HEXA_8";
    case Kind::Tet: return "TETRA_4";
    case Kind::Prism: return "PENTA_6";
    case Kind::Pyra: return "PYRA_5";
    case Kind::Quad: return "QUAD_4";
    case Kind::Tri: return "TRI_3";
    case Kind::Null: return "";
  }
  return "";
}
bool kind_is_volume(Kind k) { return k == Kind::Hex || k == Kind::Tet; }
int kind_nodes(Kind k) {
  switch (k) {
    case Kind::Hex: return 8;
    case Kind::Tet: return 4;
    case Kind::Quad: return 4;
    case Kind::Tri: return 3;
    default: return 0;
  }
}
static Kind kind_from_element_name(const char* n) {
  if (!std::strcmp(n, "HEXA_8")) return Kind::Hex;
  if (!std::strcmp(n, "TETRA_4")) return Kind::Tet;
  if (!std::strcmp(n, "QUAD_4")) return Kind::Quad;
  if (!std::strcmp(n, "TRI_3")) return Kind::Tri;
  return Kind::Null;
}

std::int64_t Zone::n_volume_sections() const {
  std::int64_t n = 0;
  for (const Section& s : sections)
    if (kind_is_volume(s.kind)) ++n;
  return n;
}
long long MeshModel::total_cells() const {
  long long n = 0;
  for (const Zone& z : zones)
    for (const Section& s : z.sections)
      if (kind_is_volume(s.kind)) n += s.n_elem();
  return n;
}
long long MeshModel::total_boco_faces() const {
  long long n = 0;
  for (const Zone& z : zones)
    for (const Boco& b : z.bocos) n += b.n_faces();
  return n;
}

// ---------------------------------------------------------------------------
// read_mesh
// ---------------------------------------------------------------------------
void read_mesh(const std::string& path, MeshModel& out, bool check_finite) {
  out = MeshModel{};
  out.file = path;

  struct stat st;
  if (::stat(path.c_str(), &st) != 0)
    throw S1Error(ErrCode::FileNotFound, "input file does not exist", path, std::strerror(errno));

  int fn = -1;
  if (cg_open(path.c_str(), CG_MODE_READ, &fn) != CG_OK) {
    const std::string msg = cgerr();
    if (msg.find("ADF 16") != std::string::npos)
      throw S1Error(ErrCode::NotAnAdfFile, "not an ADF/CGNS file", path, msg);
    if (msg.find("ADF 15") != std::string::npos || msg.find("ADF 17") != std::string::npos)
      throw S1Error(ErrCode::TruncatedFile, "truncated or corrupt ADF file", path, msg);
    throw S1Error(ErrCode::CgnsError, "cg_open failed", path, msg);
  }

  try {
    float fv = 0.0f;
    require(path, cg_version(fn, &fv), "cg_version");
    char vb[32];
    std::snprintf(vb, sizeof vb, "%.3f", static_cast<double>(fv));
    out.cgns_version = vb;

    char bname[CGN_MAX_NAMELEN + 1] = {0};
    int cdim = 0, pdim = 0;
    require(path, cg_base_read(fn, 1, bname, &cdim, &pdim), "cg_base_read");
    out.base_name = bname;
    out.cell_dim = cdim;
    out.physical_dim = pdim;

    int nzones = 0;
    require(path, cg_nzones(fn, 1, &nzones), "cg_nzones");
    if (nzones < 1)
      throw S1Error(ErrCode::CountMismatch, "nzones=0: base contains no zones", path);

    // family association map: node name -> family name (zone and boco links)
    std::unordered_map<std::string, std::string> fammap;
    int nfam = 0;
    if (cg_nfamilies(fn, 1, &nfam) == CG_OK) {
      for (int f = 1; f <= nfam; ++f) {
        char fname[CGN_MAX_NAMELEN + 1] = {0};
        int nb = 0, ng = 0;
        if (cg_family_read(fn, 1, f, fname, &nb, &ng) != CG_OK) continue;
        int nn = 0;
        if (cg_nfamily_names(fn, 1, f, &nn) != CG_OK) continue;
        for (int n = 1; n <= nn; ++n) {
          char nm[CGN_MAX_NAMELEN + 1] = {0}, fam[CGN_MAX_NAMELEN + 1] = {0};
          if (cg_family_name_read(fn, 1, f, n, nm, fam) == CG_OK) fammap[nm] = fam;
        }
      }
    }

    for (int z = 1; z <= nzones; ++z) {
      Zone zone;
      char zname[CGN_MAX_NAMELEN + 1] = {0};
      cgsize_t zsize[9] = {0};
      require(path, cg_zone_read(fn, 1, z, zname, zsize), "cg_zone_read");
      zone.name = zname;

      ZoneType_t ztype = ZoneTypeNull;
      require(path, cg_zone_type(fn, 1, z, &ztype), "cg_zone_type");
      zone.zone_type = cg_ZoneTypeName(ztype);
      if (ztype != Unstructured)
        throw S1Error(ErrCode::UnsupportedZoneType,
                      std::string("zone '") + zname + "' has zone type '" + zone.zone_type +
                          "'; only Unstructured is supported",
                      zone.name);

      // CGNS 4.5 cg_zone_read documents the three Unstructured entries as
      // [NVertex, NCell3D, NBoundVertex]. NBoundVertex is optional vertex-ordering
      // metadata; it is neither a boundary-element count nor a face count.
      zone.n_node = zsize[0];
      zone.n_cell_declared = zsize[1];
      zone.n_cell = zone.n_cell_declared;
      zone.n_boundary_vertices = zsize[2];
      if (zone.n_node < 1 || zone.n_cell_declared < 0 || zone.n_boundary_vertices < 0)
        throw S1Error(ErrCode::CountMismatch, "non-positive declared vertex or element count",
                      zone.name);

      int ncoord = 0;
      require(path, cg_ncoords(fn, 1, z, &ncoord), "cg_ncoords");
      if (ncoord != 3)
        throw S1Error(ErrCode::CountMismatch,
                      "expected 3 coordinate arrays, found " + std::to_string(ncoord), zone.name);
      zone.coords.assign(static_cast<std::size_t>(3) * zone.n_node, 0.0);
      zone.coord_names.resize(3);
      zone.coord_datatypes.resize(3);
      static const char* axes[3] = {"CoordinateX", "CoordinateY", "CoordinateZ"};
      // CGNS-4.5.0 requires explicit full-array ranges (NULL range is an error;
      // verified against cgnslib.c cg_coord_read). Unstructured zones are 1-D.
      const cgsize_t lo3[3] = {1, 1, 1};
      const cgsize_t hi3[3] = {zone.n_node, 1, 1};
      for (int i = 0; i < 3; ++i) {
        DataType_t dt = DataTypeNull;
        char cname[CGN_MAX_NAMELEN + 1] = {0};
        require(path, cg_coord_info(fn, 1, z, i + 1, &dt, cname), "cg_coord_info");
        int a = -1;
        for (int axis = 0; axis < 3; ++axis)
          if (std::strcmp(cname, axes[axis]) == 0) a = axis;
        if (a < 0 || !zone.coord_names[a].empty())
          throw S1Error(ErrCode::UnsupportedElement,
                        std::string("coordinate array '") + cname +
                            "' is not a unique CoordinateX/Y/Z component",
                        zone.name);
        zone.coord_names[a] = cname;
        zone.coord_datatypes[a] = cg_DataTypeName(dt);
        if (dt == RealDouble) {
          require(path,
                  cg_coord_read(fn, 1, z, cname, RealDouble, lo3, hi3,
                                zone.coords.data() + static_cast<std::size_t>(a) * zone.n_node),
                  "cg_coord_read");
        } else if (dt == RealSingle) {
          std::vector<float> tmp(static_cast<std::size_t>(zone.n_node));
          require(path,
                  cg_coord_read(fn, 1, z, cname, RealSingle, lo3, hi3, tmp.data()),
                  "cg_coord_read");
          double* dst = zone.coords.data() + static_cast<std::size_t>(a) * zone.n_node;
          for (std::size_t i = 0; i < tmp.size(); ++i) dst[i] = tmp[i];
        } else {
          throw S1Error(ErrCode::UnsupportedElement,
                        std::string("coordinate array '") + axes[a] + "' has unsupported type '" +
                            cg_DataTypeName(dt) + "'",
                        zone.name);
        }
        if (check_finite) {
          const double* p = zone.coords.data() + static_cast<std::size_t>(a) * zone.n_node;
          for (std::int64_t i = 0; i < zone.n_node; ++i)
            if (!std::isfinite(p[i]))
              throw S1Error(ErrCode::NonFiniteCoordinate,
                            "coordinate " + std::to_string(i + 1) + " of axis " + axes[a] +
                                " is not finite",
                            zone.name);
        }
      }

      int nsec = 0;
      require(path, cg_nsections(fn, 1, z, &nsec), "cg_nsections");
      std::int64_t vol_sum = 0, bnd_sum = 0, first_expect = 1;
      for (int s = 1; s <= nsec; ++s) {
        char sname[CGN_MAX_NAMELEN + 1] = {0};
        ElementType_t et = ElementTypeNull;
        cgsize_t start = 0, end = 0;
        int nbndry = 0, pflag = 0;
        require(path, cg_section_read(fn, 1, z, s, sname, &et, &start, &end, &nbndry, &pflag),
                "cg_section_read");
        Section sec;
        sec.name = sname;
        sec.kind = kind_from_element_name(cg_ElementTypeName(et));
        sec.nbndry = nbndry;
        if (sec.kind == Kind::Null)
          throw S1Error(ErrCode::UnsupportedElement,
                        std::string("section '") + sname + "' element type '" +
                            cg_ElementTypeName(et) + "' is not HEXA_8/TETRA_4/QUAD_4/TRI_3",
                        zone.name);
        sec.first = start;
        sec.last = end;
        if (start < first_expect || end < start)
          throw S1Error(ErrCode::CountMismatch,
                        std::string("section '") + sname + "' element range [" +
                            std::to_string(start) + "," + std::to_string(end) + "] is invalid",
                        zone.name);
        first_expect = end + 1;
        int npe = 0;
        require(path, cg_npe(et, &npe), "cg_npe");
        const std::int64_t nel = end - start + 1;
        sec.conn.resize(static_cast<std::size_t>(nel * npe));
        if (nel > 0 && npe > 0) {
          require(path, cg_elements_read(fn, 1, z, s, sec.conn.data(), nullptr),
                  "cg_elements_read");
          for (std::int64_t v : sec.conn)
            if (v < 1 || v > zone.n_node)
              throw S1Error(ErrCode::IndexOutOfRange,
                            std::string("connectivity index value ") + std::to_string(v) +
                                " in section '" + sname + "' is outside [1," +
                                std::to_string(zone.n_node) + "]",
                            zone.name);
        }
        if (kind_is_volume(sec.kind)) vol_sum += nel;
        else bnd_sum += nel;
        zone.sections.push_back(std::move(sec));
      }
      if (vol_sum != zone.n_cell_declared)
        throw S1Error(ErrCode::CountMismatch,
                      "ZoneSize NCell3D " + std::to_string(zone.n_cell_declared) +
                          " does not match volume-section count " + std::to_string(vol_sum),
                      zone.name);
      zone.n_cell = vol_sum;
      zone.n_elements = vol_sum + bnd_sum;
      zone.element_id_max = first_expect - 1;

      int nb = 0;
      require(path, cg_nbocos(fn, 1, z, &nb), "cg_nbocos");
      for (int b = 1; b <= nb; ++b) {
        char bcname[CGN_MAX_NAMELEN + 1] = {0};
        BCType_t bt = BCTypeNull;
        PointSetType_t pst = PointSetTypeNull;
        cgsize_t npnts = 0;
        int nidx = 0;
        cgsize_t nls = 0;
        DataType_t ndt = DataTypeNull;
        int nds = 0;
        require(path,
                cg_boco_info(fn, 1, z, b, bcname, &bt, &pst, &npnts, &nidx, &nls, &ndt, &nds),
                "cg_boco_info");
        Boco bo;
        bo.name = bcname;
        bo.type = cg_BCTypeName(bt);
        bo.pointset = cg_PointSetTypeName(pst);
        // FamilyName_t under BC_t is the zone-scoped association. The Family_t
        // name list is kept as a compatibility fallback for older public files.
        if (cg_goto(fn, 1, "Zone_t", z, "ZoneBC_t", 1, "BC_t", b, "end") == CG_OK) {
          char family_name[CGN_MAX_NAMELEN + 1] = {0};
          if (cg_famname_read(family_name) == CG_OK) bo.family = family_name;
        }
        if (bo.family.empty()) {
          auto fit = fammap.find(bo.name);
          if (fit != fammap.end()) bo.family = fit->second;
        }
        GridLocation_t loc = GridLocationNull;
        if (cg_boco_gridlocation_read(fn, 1, z, b, &loc) == CG_OK && loc != GridLocationNull)
          bo.grid_location = cg_GridLocationName(loc);
        if (npnts > 0) {
          std::vector<cgsize_t> pnts(static_cast<std::size_t>(npnts));
          require(path, cg_boco_read(fn, 1, z, b, pnts.data(), nullptr), "cg_boco_read");
          if (bo.pointset.find("Range") != std::string::npos && npnts >= 2) {
            bo.first = pnts[0];
            bo.last = pnts[1];
          } else {
            bo.points.assign(pnts.begin(), pnts.end());
            if (!bo.points.empty()) {
              for (std::int64_t v : bo.points)
                if (v < 1)
                  throw S1Error(ErrCode::IndexOutOfRange,
                                "boco '" + bo.name + "' point list contains " + std::to_string(v),
                                zone.name);
            }
          }
        }
        zone.bocos.push_back(std::move(bo));
      }

      int nconn = 0;
      require(path, cg_nconns(fn, 1, z, &nconn), "cg_nconns");
      for (int c = 1; c <= nconn; ++c) {
        char conn_name[CGN_MAX_NAMELEN + 1] = {0};
        char donor_name[CGN_MAX_NAMELEN + 1] = {0};
        GridLocation_t loc = GridLocationNull;
        GridConnectivityType_t type = GridConnectivityTypeNull;
        PointSetType_t ptype = PointSetTypeNull, donor_ptype = PointSetTypeNull;
        ZoneType_t donor_zone_type = ZoneTypeNull;
        DataType_t donor_dtype = DataTypeNull;
        cgsize_t npnts = 0, ndonor = 0;
        require(path,
                cg_conn_info(fn, 1, z, c, conn_name, &loc, &type, &ptype, &npnts,
                             donor_name, &donor_zone_type, &donor_ptype, &donor_dtype, &ndonor),
                "cg_conn_info");
        if (npnts < 0 || ndonor < 0)
          throw S1Error(ErrCode::CountMismatch, "negative GridConnectivity point count",
                        zone.name + "/" + conn_name);
        std::vector<cgsize_t> pts(static_cast<std::size_t>(npnts));
        std::vector<cgsize_t> donor(static_cast<std::size_t>(ndonor));
        require(path,
                cg_conn_read(fn, 1, z, c, pts.empty() ? nullptr : pts.data(), donor_dtype,
                             donor.empty() ? nullptr : donor.data()),
                "cg_conn_read");
        GridConnection gc;
        gc.name = conn_name;
        gc.donor_name = donor_name;
        gc.type = cg_GridConnectivityTypeName(type);
        gc.location = cg_GridLocationName(loc);
        gc.pointset_type = cg_PointSetTypeName(ptype);
        gc.donor_zone_type = cg_ZoneTypeName(donor_zone_type);
        gc.donor_pointset_type = cg_PointSetTypeName(donor_ptype);
        gc.donor_datatype = cg_DataTypeName(donor_dtype);
        gc.points.assign(pts.begin(), pts.end());
        gc.donor_points.assign(donor.begin(), donor.end());
        zone.interfaces.push_back(std::move(gc));
      }
      out.zones.push_back(std::move(zone));
    }
  } catch (...) {
    cg_close(fn);
    throw;
  }
  cg_close(fn);
}

// ---------------------------------------------------------------------------
// write_cgns (roundtrip and fixture writer; layout mirrors read-back model)
// ---------------------------------------------------------------------------
void write_cgns(const MeshModel& m, const std::string& path) {
  int fn = -1;
  if (cg_open(path.c_str(), CG_MODE_WRITE, &fn) != CG_OK)
    cgfail(ErrCode::IoError, "cannot open for write: " + path, path);
  try {
    int B = 0;
    require(path,
            cg_base_write(fn, m.base_name.empty() ? "Base3D" : m.base_name.c_str(),
                          m.cell_dim, m.physical_dim, &B),
            "cg_base_write");
    std::unordered_map<std::string, int> family_ids;
    for (const Zone& z : m.zones) {
      // CGNS SIDS Unstructured ZoneSize: [NVertex, NCell3D, NBoundVertex].
      // Boundary surface sections continue element numbering but are not NCell3D.
      cgsize_t n_vol = 0;
      for (const Section& s : z.sections) {
        if (kind_is_volume(s.kind)) n_vol += s.n_elem();
      }
      if (z.n_cell >= 0 && z.n_cell != n_vol)
        throw S1Error(ErrCode::CountMismatch,
                      "zone volume-section count " + std::to_string(n_vol) +
                          " differs from internal NCell3D " + std::to_string(z.n_cell),
                      z.name);
      cgsize_t zsize[9] = {z.n_node, n_vol, z.n_boundary_vertices, 0, 0, 0, 0, 0, 0};
      int Z = 0;
      require(path, cg_zone_write(fn, B, z.name.c_str(), zsize, Unstructured, &Z), "cg_zone_write");
      int C = 0;
      static const char* axes[3] = {"CoordinateX", "CoordinateY", "CoordinateZ"};
      for (int a = 0; a < 3; ++a) {
        const std::string name = z.coord_names.size() == 3 && !z.coord_names[a].empty()
                                     ? z.coord_names[a]
                                     : axes[a];
        const std::string dtype = z.coord_datatypes.size() == 3 && !z.coord_datatypes[a].empty()
                                      ? z.coord_datatypes[a]
                                      : "RealDouble";
        if (dtype == "RealDouble") {
          require(path,
                  cg_coord_write(fn, B, Z, RealDouble, name.c_str(),
                                 z.coords.data() + static_cast<std::size_t>(a) * z.n_node, &C),
                  "cg_coord_write");
        } else if (dtype == "RealSingle") {
          std::vector<float> values(static_cast<std::size_t>(z.n_node));
          const double* src = z.coords.data() + static_cast<std::size_t>(a) * z.n_node;
          for (std::size_t i = 0; i < values.size(); ++i) values[i] = static_cast<float>(src[i]);
          require(path, cg_coord_write(fn, B, Z, RealSingle, name.c_str(), values.data(), &C),
                  "cg_coord_write");
        } else {
          throw S1Error(ErrCode::UnsupportedElement,
                        "unsupported coordinate datatype '" + dtype + "'", z.name);
        }
      }

      // Create referenced Family_t nodes before writing each BC's FamilyName_t association.
      for (const Boco& b : z.bocos) {
        if (b.family.empty()) continue;
        if (family_ids.find(b.family) == family_ids.end()) {
          int F = 0;
          if (cg_family_write(fn, B, b.family.c_str(), &F) != CG_OK) {
            // CGNS returns an error for an already-existing Family_t; resolve by its actual name.
            int nfamily = 0;
            require(path, cg_nfamilies(fn, B, &nfamily), "cg_nfamilies");
            for (int i = 1; i <= nfamily; ++i) {
              char family_name[CGN_MAX_NAMELEN + 1] = {0};
              int nb = 0, ng = 0;
              require(path, cg_family_read(fn, B, i, family_name, &nb, &ng), "cg_family_read");
              if (b.family == family_name) { F = i; break; }
            }
            if (F == 0) cgfail(ErrCode::CgnsError, "cannot create Family_t '" + b.family + "'", path);
          }
          family_ids.emplace(b.family, F);
        }
      }

      for (const Section& s : z.sections) {
        ElementType_t et = ElementTypeNull;
        switch (s.kind) {  // kinds S1 writes (cgnslib.h ElementType_t values)
          case Kind::Hex: et = HEXA_8; break;
          case Kind::Tet: et = TETRA_4; break;
          case Kind::Quad: et = QUAD_4; break;
          case Kind::Tri: et = TRI_3; break;
          case Kind::Prism: et = PENTA_6; break;
          case Kind::Pyra: et = PYRA_5; break;
          default: break;
        }
        if (et == ElementTypeNull)
          throw S1Error(ErrCode::IoError,
                        std::string("cannot write element type ") + kind_name(s.kind), z.name);
        int S = 0;
        require(path,
                cg_section_write(fn, B, Z, s.name.c_str(), et, s.first, s.last, s.nbndry,
                                 s.conn.empty() ? nullptr : s.conn.data(), &S),
                "cg_section_write");
      }

      for (const Boco& b : z.bocos) {
        BCType_t bt = bc_type_from_name(b.type);
        PointSetType_t pst = ptset_from_name(b.pointset);
        int BC = 0;
        if (b.pointset.find("Range") != std::string::npos && b.pointset.find("List") == std::string::npos) {
          cgsize_t rng[2] = {b.first, b.last};
          require(path,
                  cg_boco_write(fn, B, Z, b.name.c_str(), bt, pst, 2, rng, &BC), "cg_boco_write");
        } else if (!b.points.empty()) {
          require(path,
                  cg_boco_write(fn, B, Z, b.name.c_str(), bt, pst,
                                static_cast<cgsize_t>(b.points.size()), b.points.data(), &BC),
                  "cg_boco_write");
        } else {
          continue;
        }
        if (!b.family.empty()) {
          require(path, cg_goto(fn, B, "Zone_t", Z, "ZoneBC_t", 1, "BC_t", BC, "end"),
                  "cg_goto(BC_t)");
          require(path, cg_famname_write(b.family.c_str()), "cg_famname_write");
        }
        if (!b.grid_location.empty()) {
          GridLocation_t location = GridLocationNull;
          for (int i = 0; i < NofValidGridLocation; ++i) {
            const char* name = cg_GridLocationName(static_cast<GridLocation_t>(i));
            if (name && b.grid_location == name) {
              location = static_cast<GridLocation_t>(i);
              break;
            }
          }
          if (location == GridLocationNull)
            throw S1Error(ErrCode::IoError, "unknown GridLocation_t '" + b.grid_location + "'", z.name);
          require(path, cg_boco_gridlocation_write(fn, B, Z, BC, location),
                  "cg_boco_gridlocation_write");
        }
      }

      for (const GridConnection& gc : z.interfaces) {
        auto pointset_type = [](const std::string& name) {
          for (int i = 0; i < NofValidPointSetTypes; ++i) {
            const char* n = cg_PointSetTypeName(static_cast<PointSetType_t>(i));
            if (n && name == n) return static_cast<PointSetType_t>(i);
          }
          return PointSetTypeNull;
        };
        auto zone_type = [](const std::string& name) {
          for (int i = 0; i < NofValidZoneTypes; ++i) {
            const char* n = cg_ZoneTypeName(static_cast<ZoneType_t>(i));
            if (n && name == n) return static_cast<ZoneType_t>(i);
          }
          return ZoneTypeNull;
        };
        auto conn_type = [](const std::string& name) {
          for (int i = 0; i < NofValidGridConnectivityTypes; ++i) {
            const char* n = cg_GridConnectivityTypeName(static_cast<GridConnectivityType_t>(i));
            if (n && name == n) return static_cast<GridConnectivityType_t>(i);
          }
          return GridConnectivityTypeNull;
        };
        auto data_type = [](const std::string& name) {
          for (int i = 0; i < NofValidDataTypes; ++i) {
            const char* n = cg_DataTypeName(static_cast<DataType_t>(i));
            if (n && name == n) return static_cast<DataType_t>(i);
          }
          return DataTypeNull;
        };
        GridLocation_t location = GridLocationNull;
        for (int i = 0; i < NofValidGridLocation; ++i) {
          const char* n = cg_GridLocationName(static_cast<GridLocation_t>(i));
          if (n && gc.location == n) location = static_cast<GridLocation_t>(i);
        }
        const PointSetType_t ptype = pointset_type(gc.pointset_type);
        const PointSetType_t donor_ptype = pointset_type(gc.donor_pointset_type);
        const ZoneType_t donor_zone = zone_type(gc.donor_zone_type);
        const GridConnectivityType_t ctype = conn_type(gc.type);
        const DataType_t donor_dtype = data_type(gc.donor_datatype);
        if (location == GridLocationNull || ptype == PointSetTypeNull ||
            donor_zone == ZoneTypeNull || ctype == GridConnectivityTypeNull)
          throw S1Error(ErrCode::IoError, "unsupported GridConnectivity metadata", z.name + "/" + gc.name);
        std::vector<cgsize_t> points(gc.points.begin(), gc.points.end());
        std::vector<cgsize_t> donor(gc.donor_points.begin(), gc.donor_points.end());
        int C = 0;
        if (donor_ptype == PointSetTypeNull && donor_dtype == DataTypeNull && donor.empty()) {
          require(path,
                  cg_conn_write_short(fn, B, Z, gc.name.c_str(), location, ctype, ptype,
                                      static_cast<cgsize_t>(points.size()),
                                      points.empty() ? nullptr : points.data(), gc.donor_name.c_str(), &C),
                  "cg_conn_write_short");
        } else {
          if (donor_ptype == PointSetTypeNull || donor_dtype == DataTypeNull)
            throw S1Error(ErrCode::IoError, "incomplete GridConnectivity donor metadata", z.name + "/" + gc.name);
          require(path,
                  cg_conn_write(fn, B, Z, gc.name.c_str(), location, ctype, ptype,
                                static_cast<cgsize_t>(points.size()),
                                points.empty() ? nullptr : points.data(), gc.donor_name.c_str(),
                                donor_zone, donor_ptype, donor_dtype,
                                static_cast<cgsize_t>(donor.size()),
                                donor.empty() ? nullptr : donor.data(), &C),
                  "cg_conn_write");
        }
      }
    }
  } catch (...) {
    cg_close(fn);
    throw;
  }
  require(path, cg_close(fn), "cg_close");
}

// ---------------------------------------------------------------------------
// compare_models (bitwise; R1)
// ---------------------------------------------------------------------------
std::string double_bits(double v) {
  std::uint64_t u = 0;
  std::memcpy(&u, &v, sizeof u);
  char b[20];
  std::snprintf(b, sizeof b, "0x%016llx", static_cast<unsigned long long>(u));
  return b;
}

Fidelity compare_models(const MeshModel& a, const MeshModel& b) {
  Fidelity f;
  f.zones_a = static_cast<long long>(a.zones.size());
  f.zones_b = static_cast<long long>(b.zones.size());
  f.zones_ok = f.zones_a == f.zones_b && a.base_name == b.base_name &&
               a.cell_dim == b.cell_dim && a.physical_dim == b.physical_dim;
  bool section_metadata_ok = true;
  f.interfaces_ok = true;
  if (!f.zones_ok) f.first_diff = "base or zone count differs";
  const std::size_t nz = std::min(a.zones.size(), b.zones.size());
  for (std::size_t z = 0; z < nz; ++z) {
    const Zone& za = a.zones[z];
    const Zone& zb = b.zones[z];
    f.nodes_a += za.n_node, f.nodes_b += zb.n_node;
    for (const Section& s : za.sections) if (kind_is_volume(s.kind)) f.cells_a += s.n_elem();
    for (const Section& s : zb.sections) if (kind_is_volume(s.kind)) f.cells_b += s.n_elem();
    const bool zone_meta_same = za.name == zb.name && za.zone_type == zb.zone_type &&
                                za.n_node == zb.n_node && za.n_cell == zb.n_cell &&
                                za.n_cell_declared == zb.n_cell_declared &&
                                za.n_boundary_vertices == zb.n_boundary_vertices &&
                                za.coord_names == zb.coord_names &&
                                za.coord_datatypes == zb.coord_datatypes;
    f.zones_ok = f.zones_ok && zone_meta_same;
    if (!zone_meta_same && f.first_diff.empty())
      f.first_diff = "zone " + std::to_string(z) + " metadata differs";
    if (za.n_node == zb.n_node && za.n_cell == zb.n_cell &&
        za.coords.size() == zb.coords.size()) {
      for (std::size_t i = 0; i < za.coords.size(); ++i) {
        const double x = za.coords[i], y = zb.coords[i];
        if (std::memcmp(&x, &y, sizeof(double)) == 0) {
          ++f.coord_equal;
        } else {
          ++f.coord_diff;
          if (f.first_diff.empty())
            f.first_diff = "zone " + std::to_string(z) + " coord[" + std::to_string(i) + "]: " +
                           double_bits(x) + " != " + double_bits(y);
        }
        if (!std::isfinite(x) || !std::isfinite(y)) ++f.nan_pairs;
      }
    } else if (f.first_diff.empty()) {
      f.first_diff = "zone " + std::to_string(z) + " size mismatch";
    }
    if (za.sections.size() != zb.sections.size()) {
      section_metadata_ok = false;
      if (f.first_diff.empty()) f.first_diff = "zone " + std::to_string(z) + " section count differs";
    } else {
      for (std::size_t s = 0; s < za.sections.size(); ++s) {
        const Section& sa = za.sections[s];
        const Section& sb = zb.sections[s];
        if (sa.name != sb.name || sa.kind != sb.kind || sa.first != sb.first || sa.last != sb.last ||
            sa.nbndry != sb.nbndry || sa.conn.size() != sb.conn.size()) {
          section_metadata_ok = false;
          if (f.first_diff.empty())
            f.first_diff = "zone " + std::to_string(z) + " section " + std::to_string(s) +
                           " metadata differs";
          continue;
        }
        for (std::size_t i = 0; i < sa.conn.size(); ++i) {
          if (sa.conn[i] == sb.conn[i]) ++f.conn_equal;
          else {
            ++f.conn_diff;
            if (f.first_diff.empty())
              f.first_diff = "zone " + std::to_string(z) + " section " + std::to_string(s) +
                             " conn[" + std::to_string(i) + "] differs";
          }
        }
      }
    }
    if (za.bocos.size() != zb.bocos.size()) {
      if (f.first_diff.empty())
        f.first_diff = "zone " + std::to_string(z) + " boco count differs";
    } else {
      for (std::size_t s = 0; s < za.bocos.size(); ++s) {
        const Boco& ba = za.bocos[s];
        const Boco& bb = zb.bocos[s];
        bool same = ba.name == bb.name && ba.type == bb.type && ba.family == bb.family &&
                    ba.pointset == bb.pointset && ba.first == bb.first && ba.last == bb.last &&
                    ba.points == bb.points && ba.grid_location == bb.grid_location;
        if (same) ++f.bc_equal;
        else {
          ++f.bc_diff;
          if (f.first_diff.empty())
            f.first_diff = "zone " + std::to_string(z) + " boco " + std::to_string(s) +
                           " differs: '" + ba.name + "/" + ba.type + "' vs '" + bb.name + "/" +
                           bb.type + "'";
        }
      }
    }
    if (za.interfaces.size() != zb.interfaces.size()) {
      f.interfaces_ok = false;
      f.interfaces_diff += static_cast<long long>(std::max(za.interfaces.size(), zb.interfaces.size()));
      if (f.first_diff.empty())
        f.first_diff = "zone " + std::to_string(z) + " interface count differs";
    } else {
      for (std::size_t i = 0; i < za.interfaces.size(); ++i) {
        const GridConnection& ia = za.interfaces[i];
        const GridConnection& ib = zb.interfaces[i];
        const bool same = ia.name == ib.name && ia.donor_name == ib.donor_name &&
                          ia.type == ib.type && ia.location == ib.location &&
                          ia.pointset_type == ib.pointset_type && ia.points == ib.points &&
                          ia.donor_zone_type == ib.donor_zone_type &&
                          ia.donor_pointset_type == ib.donor_pointset_type &&
                          ia.donor_datatype == ib.donor_datatype &&
                          ia.donor_points == ib.donor_points;
        if (same) ++f.interfaces_equal;
        else {
          ++f.interfaces_diff;
          f.interfaces_ok = false;
          if (f.first_diff.empty())
            f.first_diff = "zone " + std::to_string(z) + " interface " + std::to_string(i) +
                           " differs";
        }
      }
    }
  }
  f.coords_ok = f.coord_diff == 0 && f.nodes_a == f.nodes_b && f.zones_ok;
  f.conn_ok = f.conn_diff == 0 && f.zones_ok;
  f.sections_ok = section_metadata_ok && f.conn_ok;
  f.bc_ok = f.bc_diff == 0 && f.zones_ok;
  if (f.interfaces_diff == 0 && f.interfaces_equal == 0) f.interfaces_ok = true;
  return f;
}

// ---------------------------------------------------------------------------
// helpers
// ---------------------------------------------------------------------------
bool read_file_head(const std::string& path, long long n, std::string& out) {
  FILE* fp = std::fopen(path.c_str(), "rb");
  if (!fp) return false;
  out.assign(static_cast<std::size_t>(n), '\0');
  std::size_t got = std::fread(out.data(), 1, out.size(), fp);
  out.resize(got);
  std::fclose(fp);
  return true;
}

bool read_file_tail(const std::string& path, long long n, std::string& out) {
  FILE* fp = std::fopen(path.c_str(), "rb");
  if (!fp) return false;
  std::fseek(fp, 0, SEEK_END);
  long long sz = std::ftell(fp);
  long long off = sz > n ? sz - n : 0;
  std::fseek(fp, static_cast<long>(off), SEEK_SET);
  out.assign(static_cast<std::size_t>(sz - off), '\0');
  std::size_t got = std::fread(out.data(), 1, out.size(), fp);
  out.resize(got);
  std::fclose(fp);
  return true;
}

// Compact SHA-256 (public domain style, for source-hash evidence only).
namespace {
struct Sha256 {
  std::uint32_t h[8];
  std::uint64_t len = 0;
  std::uint8_t buf[64];
  std::size_t nbuf = 0;
  static std::uint32_t rotr(std::uint32_t x, int n) { return (x >> n) | (x << (32 - n)); }
  void init() {
    h[0] = 0x6a09e667u; h[1] = 0xbb67ae85u; h[2] = 0x3c6ef372u; h[3] = 0xa54ff53au;
    h[4] = 0x510e527fu; h[5] = 0x9b05688cu; h[6] = 0x1f83d9abu; h[7] = 0x5be0cd19u;
  }
  void block(const std::uint8_t* p) {
    static const std::uint32_t K[64] = {
        0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu, 0x59f111f1u, 0x923f82a4u,
        0xab1c5ed5u, 0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u, 0x72be5d74u, 0x80deb1feu,
        0x9bdc06a7u, 0xc19bf174u, 0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu, 0x2de92c6fu,
        0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau, 0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u,
        0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u, 0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu,
        0x53380d13u, 0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u, 0xa2bfe8a1u, 0xa81a664bu,
        0xc24b8b70u, 0xc76c51a3u, 0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u, 0x19a4c116u,
        0x1e376c08u, 0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
        0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u, 0x90befffau, 0xa4506cebu, 0xbef9a3f7u,
        0xc67178f2u};
    std::uint32_t w[64];
    for (int i = 0; i < 16; ++i)
      w[i] = (p[4 * i] << 24) | (p[4 * i + 1] << 16) | (p[4 * i + 2] << 8) | p[4 * i + 3];
    for (int i = 16; i < 64; ++i) {
      std::uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
      std::uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
      w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }
    std::uint32_t a = h[0], b = h[1], c = h[2], d = h[3], e = h[4], f = h[5], g = h[6], hh = h[7];
    for (int i = 0; i < 64; ++i) {
      std::uint32_t S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
      std::uint32_t ch = (e & f) ^ (~e & g);
      std::uint32_t t1 = hh + S1 + ch + K[i] + w[i];
      std::uint32_t S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
      std::uint32_t mj = (a & b) ^ (a & c) ^ (b & c);
      std::uint32_t t2 = S0 + mj;
      hh = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
    }
    h[0] += a; h[1] += b; h[2] += c; h[3] += d; h[4] += e; h[5] += f; h[6] += g; h[7] += hh;
  }
  void update(const std::uint8_t* p, std::size_t n) {
    len += n;
    while (n) {
      std::size_t k = std::min(n, 64 - nbuf);
      std::memcpy(buf + nbuf, p, k);
      nbuf += k; p += k; n -= k;
      if (nbuf == 64) { block(buf); nbuf = 0; }
    }
  }
  std::string hex() {
    std::uint64_t bits = len * 8;
    std::uint8_t pad = 0x80;
    update(&pad, 1);
    std::uint8_t zero = 0;
    while (nbuf != 56) update(&zero, 1);
    std::uint8_t lb[8];
    for (int i = 0; i < 8; ++i) lb[i] = static_cast<std::uint8_t>(bits >> (56 - 8 * i));
    update(lb, 8);
    char out[65];
    for (int i = 0; i < 8; ++i) std::snprintf(out + 8 * i, 9, "%08x", h[i]);
    return std::string(out, 64);
  }
};
}  // namespace

std::string sha256_file(const std::string& path) {
  FILE* fp = std::fopen(path.c_str(), "rb");
  if (!fp) throw S1Error(ErrCode::FileNotFound, "cannot read file for hashing", path);
  Sha256 s;
  s.init();
  std::uint8_t buf[65536];
  std::size_t got;
  while ((got = std::fread(buf, 1, sizeof buf, fp)) > 0) s.update(buf, got);
  std::fclose(fp);
  return s.hex();
}

}  // namespace s1
