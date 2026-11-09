// s1_fixture.cpp - build_fixture_from_spec: writes structural CGNS fixtures
// for the S1 acceptance suite. Two spec families are supported.
//
// (a) analytical.json passthrough forms (inputs objects, coordinates given as
//     decimal strings so written doubles are bit-exact):
//       {"vertices":[[x,y,z]x8]}                     single hex, zone "Fixture"
//       {"coordinates_xyz":..., "connectivity_1based":...}   extreme_doubles
//       {"zones":[{"name","vertices"}...], "interface":{...}} two_zone_gc
//       "bc":{name,type,pointset,range} + "family":{name,node}  bc_family
// (b) driver form (programs/tests/s1 acceptance driver):
//       {"base":"Base3D","zones":[{"name","coords":[[x,y,z]...],
//          "sections":[{"type":"HEXA_8","elements":[[ids...]...]}],
//          "bnd_sections":[{"type":"QUAD_4","elements":[[ids...]...]}],
//          "families":["F"],
//          "bocos":[{"name","type","pointset":"ElementRange","range":[a,b],
//                    "family":"F"}]}]}
//     Boundary surface sections follow volume-cell ids. ZoneSize[2] is the
//     optional NBoundVertex value, not a boundary-element count.
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "cgnslib.h"
#include "s1_json.hpp"
#include "s1_mesh.hpp"

namespace s1 {
namespace {

using s1json::Value;

Value mk(Value::Type t) {
  Value v;
  v.type = t;
  return v;
}
Value mk_str(const std::string& s) {
  Value v = mk(Value::Type::Str);
  v.str = s;
  return v;
}
Value mk_num(double d) {
  Value v = mk(Value::Type::Num);
  v.num = d;
  return v;
}

double to_d(const Value& v) {
  if (v.type == Value::Type::Str) return std::strtod(v.str.c_str(), nullptr);
  return v.as_num();
}

void ck(int rc, const char* what) {
  if (rc != CG_OK) throw S1Error(ErrCode::IoError, std::string(what) + ": " + cg_get_error());
}

BCType_t bc_type_from_name(const std::string& s) {
  for (int i = 0; i <= FamilySpecified; ++i) {
    const char* n = cg_BCTypeName(static_cast<BCType_t>(i));
    if (n && s == n) return static_cast<BCType_t>(i);
  }
  throw S1Error(ErrCode::IoError, "fixture spec: unknown BC type '" + s + "'");
}

ElementType_t element_from_name(const std::string& s) {
  for (int i = 0; i < NofValidElementTypes; ++i) {
    const char* n = cg_ElementTypeName(static_cast<ElementType_t>(i));
    if (n && s == n) return static_cast<ElementType_t>(i);
  }
  throw S1Error(ErrCode::IoError, "fixture spec: unknown element type '" + s + "'");
}

int npe_of(ElementType_t et) {
  int n = 0;
  ck(cg_npe(et, &n), "cg_npe");
  return n;
}

// Writes one unstructured zone: volume sections first, boundary sections last
// (CGNS SIDS: boundary elements are the last ZoneSize[3] ids in the zone).
void write_zone_full(int fn, int B, const Value& z) {
  const std::string name = z.at("name").as_str();
  std::vector<double> x, y, zz;
  for (const auto& row : z.at("coords").as_arr()) {
    const auto& t = row.as_arr();
    if (t.size() != 3) throw S1Error(ErrCode::IoError, "fixture spec: coord != 3 components");
    x.push_back(to_d(t[0]));
    y.push_back(to_d(t[1]));
    zz.push_back(to_d(t[2]));
  }
  const cgsize_t n_node = static_cast<cgsize_t>(x.size());
  std::vector<cgsize_t> vol_conn, bnd_conn;
  struct SecDesc {
    ElementType_t et;
    std::vector<cgsize_t> conn;
  };
  std::vector<SecDesc> vol, bnd;
  auto fill = [&](const Value& arr, std::vector<SecDesc>& dst) {
    for (const auto& s : arr.as_arr()) {
      SecDesc d;
      d.et = element_from_name(s.at("type").as_str());
      for (const auto& el : s.at("elements").as_arr())
        for (const auto& id : el.as_arr()) d.conn.push_back(static_cast<cgsize_t>(id.as_num()));
      dst.push_back(std::move(d));
    }
  };
  if (z.has("sections")) fill(z.at("sections"), vol);
  if (z.has("bnd_sections")) fill(z.at("bnd_sections"), bnd);
  for (auto& s : vol)
    if (s.conn.size() % static_cast<std::size_t>(npe_of(s.et)))
      throw S1Error(ErrCode::IoError, "fixture spec: element connectivity arity mismatch");
  for (auto& s : bnd)
    if (s.conn.size() % static_cast<std::size_t>(npe_of(s.et)))
      throw S1Error(ErrCode::IoError, "fixture spec: boundary connectivity arity mismatch");
  cgsize_t n_vol = 0, n_bnd = 0;
  for (auto& s : vol) n_vol += static_cast<cgsize_t>(s.conn.size() / npe_of(s.et));
  for (auto& s : bnd) n_bnd += static_cast<cgsize_t>(s.conn.size() / npe_of(s.et));
  vol_conn.clear();
  bnd_conn.clear();
  for (auto& s : vol) vol_conn.insert(vol_conn.end(), s.conn.begin(), s.conn.end());
  for (auto& s : bnd) bnd_conn.insert(bnd_conn.end(), s.conn.begin(), s.conn.end());

  // CGNS 4.5 cg_zone_write order: [NVertex, NCell3D, NBoundVertex].
  // This fixture does not sort interior/boundary vertices, so NBoundVertex=0.
  cgsize_t zsize[9] = {n_node, n_vol, 0, 0, 0, 0, 0, 0, 0};
  int Z = 0;
  ck(cg_zone_write(fn, B, name.c_str(), zsize, Unstructured, &Z), "cg_zone_write");
  const double* axes[3] = {x.data(), y.data(), zz.data()};
  const char* ctag[3] = {"CoordinateX", "CoordinateY", "CoordinateZ"};
  for (int a = 0; a < 3; ++a) {
    int C = 0;
    ck(cg_coord_write(fn, B, Z, RealDouble, ctag[a], axes[a], &C), "cg_coord_write");
  }

  cgsize_t first = 1;
  auto write_secs = [&](std::vector<SecDesc>& secs, bool boundary) {
    for (auto& s : secs) {
      const cgsize_t nel = static_cast<cgsize_t>(s.conn.size() / npe_of(s.et));
      if (nel == 0) continue;
      std::string nm = std::string(cg_ElementTypeName(s.et)) + "_" + std::to_string(first);
      int E = 0;
      ck(cg_section_write(fn, B, Z, nm.c_str(), s.et, first, first + nel - 1,
                          boundary ? static_cast<int>(nel) : 0, s.conn.data(), &E),
         "cg_section_write");
      first += nel;
    }
  };
  write_secs(vol, false);
  write_secs(bnd, true);

  if (z.has("families"))
    for (const auto& f : z.at("families").as_arr()) {
      int F = 0;
      ck(cg_family_write(fn, B, f.as_str(), &F), "cg_family_write");
    }
  if (z.has("bocos"))
    for (const auto& b : z.at("bocos").as_arr()) {
      const std::string bname = b.at("name").as_str();
      const BCType_t bt = bc_type_from_name(b.at("type").as_str());
      const std::string pst = b.has("pointset") ? b.at("pointset").as_str() : "ElementRange";
      int BC = 0;
      if (pst == "ElementRange" || pst == "PointRange") {
        const auto& r = b.at("range").as_arr();
        if (r.size() != 2) throw S1Error(ErrCode::IoError, "boco range must be [first,last]");
        cgsize_t rng[2] = {static_cast<cgsize_t>(r[0].as_num()),
                           static_cast<cgsize_t>(r[1].as_num())};
        ck(cg_boco_write(fn, B, Z, bname.c_str(), bt,
                         pst == "PointRange" ? PointRange : ElementRange, 2, rng, &BC),
           "cg_boco_write");
      } else if (pst == "ElementList" || pst == "PointList") {
        std::vector<cgsize_t> ids;
        for (const auto& id : b.at("elements").as_arr())
          ids.push_back(static_cast<cgsize_t>(id.as_num()));
        ck(cg_boco_write(fn, B, Z, bname.c_str(), bt,
                         pst == "PointList" ? PointList : ElementList,
                         static_cast<int>(ids.size()), ids.data(), &BC),
           "cg_boco_write");
      } else {
        throw S1Error(ErrCode::IoError, "fixture spec: unsupported boco pointset '" + pst + "'");
      }
      if (b.has("family")) {
        const std::string fam = b.at("family").as_str();
        int F = 0;
        if (cg_family_write(fn, B, fam.c_str(), &F) != CG_OK) {
          cg_get_error();
          int nf = 0, nb = 0, ng = 0;
          F = 0;
          if (cg_nfamilies(fn, B, &nf) == CG_OK)
            for (int i = 1; i <= nf; ++i) {
              char gnm[64];
              if (cg_family_read(fn, B, i, gnm, &nb, &ng) == CG_OK && fam == gnm) { F = i; break; }
            }
        }
        if (!F) throw S1Error(ErrCode::IoError, "cannot create Family_t '" + fam + "'");
        ck(cg_goto(fn, B, "Zone_t", Z, "ZoneBC_t", 1, "BC_t", BC, "end"), "cg_goto(BC_t)");
        ck(cg_famname_write(fam.c_str()), "cg_famname_write");
      }
      if (b.has("grid_location")) {
        const std::string loc_name = b.at("grid_location").as_str();
        GridLocation_t loc = GridLocationNull;
        for (int i = 0; i < NofValidGridLocation; ++i) {
          const char* n = cg_GridLocationName(static_cast<GridLocation_t>(i));
          if (n && loc_name == n) loc = static_cast<GridLocation_t>(i);
        }
        if (loc == GridLocationNull)
          throw S1Error(ErrCode::IoError, "fixture spec: unknown GridLocation_t '" + loc_name + "'");
        ck(cg_boco_gridlocation_write(fn, B, Z, BC, loc), "cg_boco_gridlocation_write");
      }
    }
}

// ---- analytical.json passthrough helpers -----------------------------------
std::vector<double> flat_xyz(const Value& verts) {
  std::vector<double> out;
  for (const auto& row : verts.as_arr()) {
    const auto& t = row.as_arr();
    if (t.size() != 3) throw S1Error(ErrCode::IoError, "fixture spec: vertex != 3 components");
    out.push_back(to_d(t[0]));
    out.push_back(to_d(t[1]));
    out.push_back(to_d(t[2]));
  }
  return out;
}

// bc_family form: one hex + a QUAD_4 boundary section + ElementRange boco.
void write_bc_family(int fn, int B, const Value& spec) {
  Value z = mk(Value::Type::Obj);
  z.obj["name"] = mk_str("Zone1");
  z.obj["coords"] = spec.at("vertices");
  Value secs = mk(Value::Type::Arr);
  {
    Value s = mk(Value::Type::Obj);
    s.obj["type"] = mk_str("HEXA_8");
    Value els = mk(Value::Type::Arr);
    Value row = mk(Value::Type::Arr);
    for (int i = 1; i <= 8; ++i) {
      Value v = mk_num(i);
      row.arr.push_back(v);
    }
    els.arr.push_back(row);
    s.obj["elements"] = els;
    secs.arr.push_back(s);
  }
  z.obj["sections"] = secs;
  Value bs = mk(Value::Type::Arr);
  {  // 6 quad faces of the hex, CGNS face loops (docs/s1_notes.md sec.4)
    static const int loops[6][4] = {{1, 5, 8, 4}, {1, 2, 6, 5}, {2, 3, 7, 6},
                                    {3, 4, 8, 7}, {1, 4, 3, 2}, {5, 6, 7, 8}};
    Value s = mk(Value::Type::Obj);
    s.obj["type"] = mk_str("QUAD_4");
    Value els = mk(Value::Type::Arr);
    for (int f = 0; f < 6; ++f) {
      Value row = mk(Value::Type::Arr);
      for (int k = 0; k < 4; ++k) {
        Value v = mk_num(loops[f][k]);
        row.arr.push_back(v);
      }
      els.arr.push_back(row);
    }
    s.obj["elements"] = els;
    bs.arr.push_back(s);
  }
  z.obj["bnd_sections"] = bs;
  Value bocos = mk(Value::Type::Arr);
  {
    const Value& bc = spec.at("bc");
    Value b = mk(Value::Type::Obj);
    b.obj["name"] = bc.at("name");
    b.obj["type"] = bc.at("type");
    b.obj["pointset"] = bc.at("pointset");
    b.obj["range"] = bc.at("range");
    if (spec.has("family")) b.obj["family"] = spec.at("family").at("name");
    bocos.arr.push_back(b);
  }
  z.obj["bocos"] = bocos;
  write_zone_full(fn, B, z);
}

}  // namespace

std::string build_fixture_from_spec(const std::string& spec_json, const std::string& out_path) {
  Value spec;
  try {
    spec = s1json::parse(spec_json);
  } catch (const std::exception& e) {
    throw S1Error(ErrCode::IoError, std::string("fixture spec parse error: ") + e.what());
  }
  int fn = -1;
  if (cg_open(out_path.c_str(), CG_MODE_WRITE, &fn) != CG_OK)
    throw S1Error(ErrCode::IoError, std::string("cg_open WRITE: ") + cg_get_error());
  int nzones = 0;
  try {
    const std::string base = spec.has("base") ? spec.at("base").as_str() : "Base3D";
    int B = 0;
    ck(cg_base_write(fn, base.c_str(), 3, 3, &B), "cg_base_write");
    if (spec.has("zones")) {  // driver form (zones[].coords) or two_zone_gc (vertices)
      for (const auto& z : spec.at("zones").as_arr()) {
        if (z.has("coords")) {
          write_zone_full(fn, B, z);
          ++nzones;
          continue;
        }
        const std::vector<double> xyz = flat_xyz(z.at("vertices"));
        Value zz = mk(Value::Type::Obj);
        zz.obj["name"] = z.at("name");
        Value coords = mk(Value::Type::Arr);
        for (std::size_t i = 0; i + 2 < xyz.size(); i += 3) {
          Value row = mk(Value::Type::Arr);
          for (int a = 0; a < 3; ++a) {
            Value v = mk_num(xyz[i + a]);
            row.arr.push_back(v);
          }
          coords.arr.push_back(row);
        }
        zz.obj["coords"] = coords;
        Value secs = mk(Value::Type::Arr);
        Value s = mk(Value::Type::Obj);
        s.obj["type"] = mk_str("HEXA_8");
        Value els = mk(Value::Type::Arr);
        Value row = mk(Value::Type::Arr);
        for (int i = 1; i <= 8; ++i) {
          Value v = mk_num(i);
          row.arr.push_back(v);
        }
        els.arr.push_back(row);
        s.obj["elements"] = els;
        secs.arr.push_back(s);
        zz.obj["sections"] = secs;
        write_zone_full(fn, B, zz);
        ++nzones;
      }
      if (spec.has("interface")) {
        const Value& i = spec.at("interface");
        const std::string name = i.at("name").as_str();
        const std::string donor = i.at("donor").as_str();
        const std::string location_name = i.at("location").as_str();
        const std::string type_name = i.at("type").as_str();
        const std::string ptset_name = i.at("ptset").as_str();
        GridLocation_t location = GridLocationNull;
        GridConnectivityType_t type = GridConnectivityTypeNull;
        PointSetType_t ptset = PointSetTypeNull;
        for (int k = 0; k < NofValidGridLocation; ++k) {
          const char* n = cg_GridLocationName(static_cast<GridLocation_t>(k));
          if (n && location_name == n) location = static_cast<GridLocation_t>(k);
        }
        for (int k = 0; k < NofValidGridConnectivityTypes; ++k) {
          const char* n = cg_GridConnectivityTypeName(static_cast<GridConnectivityType_t>(k));
          if (n && type_name == n) type = static_cast<GridConnectivityType_t>(k);
        }
        for (int k = 0; k < NofValidPointSetTypes; ++k) {
          const char* n = cg_PointSetTypeName(static_cast<PointSetType_t>(k));
          if (n && ptset_name == n) ptset = static_cast<PointSetType_t>(k);
        }
        if (location == GridLocationNull || type == GridConnectivityTypeNull ||
            ptset == PointSetTypeNull)
          throw S1Error(ErrCode::IoError, "fixture spec: unsupported GridConnectivity metadata");
        const Value& point_values = i.has("elements") ? i.at("elements") : i.at("points");
        std::vector<cgsize_t> points;
        for (const auto& v : point_values.as_arr())
          points.push_back(static_cast<cgsize_t>(v.as_num()));
        if (points.empty()) throw S1Error(ErrCode::IoError, "fixture GridConnectivity has no points");
        int C = 0;
        ck(cg_conn_write_short(fn, B, 1, name.c_str(), location, type, ptset,
                               static_cast<cgsize_t>(points.size()), points.data(), donor.c_str(), &C),
           "cg_conn_write_short");
      }
    } else if (spec.has("coordinates_xyz")) {  // extreme_doubles: raw bit patterns
      const std::vector<double> xyz = flat_xyz(spec.at("coordinates_xyz"));
      Value zz = mk(Value::Type::Obj);
      zz.obj["name"] = mk_str("Extreme");
      Value coords = mk(Value::Type::Arr);
      for (std::size_t i = 0; i + 2 < xyz.size(); i += 3) {
        Value row = mk(Value::Type::Arr);
        for (int a = 0; a < 3; ++a) {
          Value v = mk_num(xyz[i + a]);
          row.arr.push_back(v);
        }
        coords.arr.push_back(row);
      }
      zz.obj["coords"] = coords;
      Value secs = mk(Value::Type::Arr);
      Value s = mk(Value::Type::Obj);
      s.obj["type"] = mk_str("HEXA_8");
      Value els = mk(Value::Type::Arr);
      Value row = mk(Value::Type::Arr);
      for (const auto& v : spec.at("connectivity_1based").as_arr()) row.arr.push_back(v);
      els.arr.push_back(row);
      s.obj["elements"] = els;
      secs.arr.push_back(s);
      zz.obj["sections"] = secs;
      write_zone_full(fn, B, zz);
      nzones = 1;
    } else if (spec.has("bc")) {  // bc_family
      write_bc_family(fn, B, spec);
      nzones = 1;
    } else {
      throw S1Error(ErrCode::IoError, "fixture spec requires 'zones', 'vertices', "
                                    "'coordinates_xyz' or 'bc'");
    }
    ck(cg_close(fn), "cg_close");
    fn = -1;
  } catch (...) {
    if (fn >= 0) cg_close(fn);
    throw;
  }
  return "{\"written\":\"" + out_path + "\",\"zones\":" + std::to_string(nzones) + "}";
}

}  // namespace s1
