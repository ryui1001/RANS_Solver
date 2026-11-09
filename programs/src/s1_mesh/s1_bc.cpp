// s1_bc.cpp - BC config parsing (TOML subset) and physical-type mapping (R4/R9).
// Frozen check order (negative.json): BcRangeOutOfBounds, BcMatchesNoFace,
// BcAmbiguousMapping, BcUnmapped, BcUnusedConfigEntry.
#include <algorithm>
#include <fstream>
#include <set>
#include <sstream>
#include <unordered_map>

#include "s1_geom_internal.hpp"
#include "s1_mesh.hpp"

namespace s1 {

bool BcRule::matches(const Boco& b) const {
  if (!bc_name.empty()) return b.name == bc_name;
  if (!family.empty()) return b.family == family;
  if (!bc_type.empty()) return b.type == bc_type;
  return false;
}

// ---------------------------------------------------------------------------
// TOML subset: '#' comments, `require = ["a", "b"]`, `[[bc]]` tables with
// string keys bc_name|family|bc_type|physical. Anything else: S1Error(IoError)
// with "malformed" (frozen config-error contract).
// ---------------------------------------------------------------------------
namespace {
void trim(std::string& s) {
  const auto b = s.find_first_not_of(" \t\r\n");
  if (b == std::string::npos) { s.clear(); return; }
  const auto e = s.find_last_not_of(" \t\r\n");
  s = s.substr(b, e - b + 1);
}
// Extracts quoted strings from `s`; returns false if an unquoted token appears.
bool quoted_list(const std::string& s, std::vector<std::string>& out, std::string& bad) {
  std::size_t i = 0;
  while (i < s.size()) {
    while (i < s.size() && (s[i] == ' ' || s[i] == ',' || s[i] == '[' || s[i] == ']')) ++i;
    if (i >= s.size()) return true;
    if (s[i] != '"') {
      std::size_t j = i;
      while (j < s.size() && s[j] != ',' && s[j] != ']') ++j;
      bad = s.substr(i, j - i);
      trim(bad);
      return false;
    }
    ++i;
    std::string v;
    while (i < s.size() && s[i] != '"') {
      if (s[i] == '\\' && i + 1 < s.size()) ++i;
      v += s[i++];
    }
    if (i >= s.size()) { bad = v; return false; }
    ++i;
    out.push_back(v);
  }
  return true;
}
[[noreturn]] void malformed(const std::string& path, int line, const std::string& what) {
  throw S1Error(ErrCode::IoError, "malformed bc config: " + what,
                path + ":" + std::to_string(line));
}
}  // namespace

void parse_bc_toml(const std::string& path, BcConfig& out) {
  out = BcConfig{};
  out.path = path;
  std::ifstream in(path, std::ios::binary);
  if (!in) throw S1Error(ErrCode::FileNotFound, "cannot open bc config", path);
  std::string line;
  int ln = 0;
  bool in_bc = false;
  bool have_physical = false;
  bool have_key = false;
  auto close_rule = [&]() {
    if (in_bc && !(have_key && have_physical))
      malformed(path, ln, "bc entry needs a key (bc_name|family|bc_type) and physical");
    in_bc = have_key = have_physical = false;
  };
  while (std::getline(in, line)) {
    ++ln;
    const auto h = line.find('#');
    if (h != std::string::npos) line = line.substr(0, h);
    trim(line);
    if (line.empty()) continue;
    if (line == "[[bc]]") {
      close_rule();
      in_bc = true;
      out.rules.push_back(BcRule{});
      out.rules.back().index = static_cast<long long>(out.rules.size());
      continue;
    }
    if (line.front() == '[') malformed(path, ln, "unsupported table header '" + line + "'");
    const auto eq = line.find('=');
    if (eq == std::string::npos) malformed(path, ln, "expected key = value, got '" + line + "'");
    std::string key = line.substr(0, eq), val = line.substr(eq + 1);
    trim(key);
    trim(val);
    if (key == "require") {
      if (in_bc) malformed(path, ln, "require inside [[bc]]");
      if (val.empty() || val.front() != '[') malformed(path, ln, "require must be an array");
      std::string bad;
      if (!quoted_list(val, out.require, bad)) malformed(path, ln, "require: unquoted '" + bad + "'");
      continue;
    }
    if (!in_bc) malformed(path, ln, "key '" + key + "' outside any [[bc]] table");
    BcRule& r = out.rules.back();
    if (val.empty() || val.front() != '"' || val.back() != '"' || val.size() < 2)
      malformed(path, ln, "value of '" + key + "' must be a quoted string");
    std::string v = val.substr(1, val.size() - 2);
    if (key == "bc_name") { r.bc_name = v; have_key = true; }
    else if (key == "family") { r.family = v; have_key = true; }
    else if (key == "bc_type") { r.bc_type = v; have_key = true; }
    else if (key == "physical") { r.physical = v; have_physical = true; }
    else malformed(path, ln, "unknown key '" + key + "'");
  }
  close_rule();
  if (out.rules.empty() && out.require.empty()) malformed(path, ln, "empty config");
}

// ---------------------------------------------------------------------------
// Range validation (BcRangeOutOfBounds). Boundary element continuation indices
// follow volume element ids. An implicit boundary range is counted from the
// singly-owned faces only when the file has no explicit boundary sections.
// ---------------------------------------------------------------------------
namespace {
// `census` may be supplied by a caller that already built it; nullptr means
// "build one only if a continuation-range check needs it".
void check_bc_ranges_impl(const MeshModel& m, const LightCensus* census) {
  std::vector<long long> boundary_faces(m.zones.size(), 0);
  bool need_census = false;
  for (std::size_t zi = 0; zi < m.zones.size(); ++zi) {
    const Zone& z = m.zones[zi];
    if (z.element_id_max > z.n_cell) continue;  // explicit boundary element sections
    for (const Boco& b : z.bocos) {
      const bool element_set = b.pointset == "ElementRange" || b.pointset == "ElementList";
      const bool range_set = b.pointset.find("Range") != std::string::npos;
      const bool vertex_set = b.grid_location.empty() || b.grid_location == "Vertex";
      if (element_set || range_set || !vertex_set) need_census = true;
    }
  }
  LightCensus local;
  const LightCensus* lc = census;
  if (lc == nullptr && need_census) {
    build_light_census(m, local);
    lc = &local;
  }
  if (lc != nullptr) {
    for (const FaceRec& face : lc->faces) {
      if (face.nowners != 1) continue;
      const std::int32_t ci = face.cell[0];
      if (ci >= 0 && static_cast<std::size_t>(ci) < lc->cells.size()) {
        const std::int32_t zi = lc->cells[static_cast<std::size_t>(ci)].zone;
        if (zi >= 0 && static_cast<std::size_t>(zi) < boundary_faces.size())
          ++boundary_faces[static_cast<std::size_t>(zi)];
      }
    }
  }
  for (std::size_t zi = 0; zi < m.zones.size(); ++zi) {
    const Zone& z = m.zones[zi];
    const long long continuation_max = std::max<long long>(
        static_cast<long long>(z.element_id_max), static_cast<long long>(z.n_cell) + boundary_faces[zi]);
    for (const Boco& b : z.bocos) {
      const std::string ctx = m.file + "/" + z.name + "/bc " + b.name;
      const bool element_set = b.pointset == "ElementRange" || b.pointset == "ElementList";
      const bool range_set = b.pointset.find("Range") != std::string::npos;
      const bool vertex_set = b.grid_location.empty() || b.grid_location == "Vertex";
      const long long upper = vertex_set && !element_set && !range_set ? z.n_node : continuation_max;
      if (range_set) {
        if (b.first < 1 || b.last < b.first || b.last > upper) {
          std::ostringstream os;
          os << "bc element range [" << b.first << "," << b.last
             << "] out of bounds: valid upper bound is " << upper << " (last=" << b.last
             << ")";
          throw S1Error(ErrCode::BcRangeOutOfBounds, os.str(), ctx);
        }
      } else if (b.pointset == "ElementList" || b.pointset == "PointList") {
        for (std::int64_t id : b.points)
          if (id < 1 || id > upper) {
            std::ostringstream os;
            os << "bc point/index " << id << " out of bounds: valid upper bound is " << upper;
            throw S1Error(ErrCode::BcRangeOutOfBounds, os.str(), ctx);
          }
      }
    }
  }
}
}  // namespace

void check_bc_ranges(const MeshModel& m) { check_bc_ranges_impl(m, nullptr); }
void check_bc_ranges_with_census(const MeshModel& m, const LightCensus* lc) {
  check_bc_ranges_impl(m, lc);
}

// ---------------------------------------------------------------------------
// map_bc
// ---------------------------------------------------------------------------
void map_bc(const std::vector<const MeshModel*>& files, const BcConfig& cfg, BcCoverage& out,
            bool enforce, const LightCensus* single_census) {
  out = BcCoverage{};
  // Distinct matched census faces, keyed by (file index, face index) so a
  // 64-bit key collision can never merge two different faces.
  std::set<std::pair<std::size_t, std::int64_t>> covered;

  // Pass 1: geometry-side matching of declared face sets.
  for (std::size_t fidx = 0; fidx < files.size(); ++fidx) {
    const MeshModel* m = files[fidx];
    LightCensus local;
    const LightCensus* lc = (single_census != nullptr && files.size() == 1) ? single_census : nullptr;
    if (lc == nullptr) {
      build_light_census(*m, local);
      lc = &local;
    }
    check_bc_ranges_with_census(*m, lc);
    const std::size_t mask = lc->hash_head.size() - 1;

    std::vector<DeclaredFace> dfs;
    collect_declared_faces(*m, dfs);
    // per-zone base offset into dfs (declared sections are zone-local ranges)
    std::size_t base = 0;
    for (const Zone& z : m->zones) {
      // declared boundary sections and their dfs slots (dfs is filled in the same
      // zone-major, boundary-section order in collect_declared_faces)
      struct Span { std::int64_t first, last; std::size_t off; };
      std::vector<Span> spans;
      std::size_t zone_b = 0;
      for (const Section& s : z.sections)
        if (s.kind == Kind::Quad || s.kind == Kind::Tri) {
          spans.push_back({s.first, s.last, zone_b});
          zone_b += static_cast<std::size_t>(s.n_elem());
        }
      const auto mark = [&](std::int64_t pos) {  // pos: 1-based element id within zone
        const Span* hit = nullptr;
        for (const Span& sp : spans)
          if (pos >= sp.first && pos <= sp.last) { hit = &sp; break; }
        if (!hit) {  // bc references an element id that is not a declared face section
          ++out.declared_not_found;
          return;
        }
        DeclaredFace& df = dfs[base + hit->off + static_cast<std::size_t>(pos - hit->first)];
        // Look up through the census hash chain and compare the canonical
        // vertex ids exactly (a 64-bit key alone is only an accelerator).
        std::int64_t face_idx = -1;
        for (std::int32_t idx = lc->hash_head[df.key & mask]; idx >= 0; idx = lc->hash_next[idx]) {
          const FaceRec& fr = lc->faces[static_cast<std::size_t>(idx)];
          if (fr.key != df.key) continue;
          bool eq = true;
          for (std::size_t i = 0; i < df.verts.size(); ++i) {
            if (fr.verts[i] != df.verts[i]) { eq = false; break; }
          }
          if (eq && (df.verts.size() == 4 || fr.verts[df.verts.size()] < 0)) {
            face_idx = idx;
            break;
          }
        }
        if (face_idx < 0) {
          ++out.declared_not_found;
        } else if (lc->faces[static_cast<std::size_t>(face_idx)].nowners == 1) {
          covered.insert({fidx, face_idx});  // a boundary face of the volume census
          ++out.matched_faces;
        }
      };
      for (const Boco& b : z.bocos) {
        if (b.pointset == "ElementRange")
          for (std::int64_t p = b.first; p <= b.last; ++p) mark(p);
        else if (b.pointset == "ElementList")
          for (std::int64_t p : b.points) mark(p);
        if (!b.pointset.empty() && b.pointset != "ElementRange" && b.pointset != "ElementList")
          ++out.declared_not_found;  // vertex-point BC sets cannot be matched to faces
      }
      base += zone_b;
    }
    out.declared_faces += m->total_boco_faces();
    out.boundary_faces += lc->owned_once;
  }
  out.undeclared_faces = out.boundary_faces - static_cast<long long>(covered.size());
  if (out.undeclared_faces < 0) out.undeclared_faces = 0;

  if (enforce && out.declared_not_found > 0)
    throw S1Error(ErrCode::BcMatchesNoFace,
                  "declared bc face sets not found in the mesh face census (" +
                      std::to_string(out.declared_not_found) + " sets); boundary faces undeclared",
                  cfg.path);
  if (enforce && out.undeclared_faces > 0)
    throw S1Error(ErrCode::BcMatchesNoFace,
                  std::to_string(out.undeclared_faces) +
                      " singly-owned boundary faces are undeclared by any bc",
                  cfg.path);

  // Pass 2: rule mapping per BC.
  std::vector<long long> rule_hits(cfg.rules.size(), 0);
  std::map<std::string, long long> type_count;
  for (const MeshModel* m : files) {
    for (const Zone& z : m->zones) {
      for (const Boco& b : z.bocos) {
        std::vector<std::size_t> hits;
        for (std::size_t r = 0; r < cfg.rules.size(); ++r)
          if (cfg.rules[r].matches(b)) hits.push_back(r);
        std::set<std::string> phys;
        for (std::size_t r : hits) {
          phys.insert(cfg.rules[r].physical);
          ++rule_hits[r];
        }
        if (phys.size() > 1 && enforce) {
          std::string l;
          for (const auto& p : phys) l += (l.empty() ? "" : ",") + p;
          throw S1Error(ErrCode::BcAmbiguousMapping,
                        "bc '" + b.name + "' type " + b.type + " maps to " +
                            std::to_string(phys.size()) + " physical types: " + l,
                        m->file + "/" + z.name);
        }
        if (hits.empty()) {
          out.unmapped_names.push_back(b.name);
          continue;
        }
        for (const auto& p : phys) {
          BcMapping mp;
          mp.file = m->file;
          mp.zone = z.name;
          mp.bc_name = b.name;
          mp.bc_type = b.type;
          mp.family = b.family;
          mp.physical = p;
          mp.first = b.first;
          mp.last = b.last;
          mp.faces = b.n_faces();
          for (std::size_t r : hits)
            if (cfg.rules[r].physical == p) { mp.rule_index = cfg.rules[r].index; break; }
          out.mappings.push_back(std::move(mp));
          ++type_count[p];
        }
      }
    }
  }
  for (const auto& [t, c] : type_count) {
    out.physical_types.push_back(t);
    out.shared_type_max_tags = std::max(out.shared_type_max_tags, c);
  }
  for (const std::string& rq : cfg.require) {
    if (type_count.find(rq) == type_count.end()) out.missing_required.push_back(rq);
  }
  for (std::size_t r = 0; r < cfg.rules.size(); ++r)
    if (rule_hits[r] == 0)
      out.unused_entries.push_back(cfg.rules[r].key_kind() + "=" + cfg.rules[r].key_value());

  if (enforce && (!out.unmapped_names.empty() || !out.missing_required.empty())) {
    std::string msg;
    if (!out.missing_required.empty()) {
      msg = "required physical type '" + out.missing_required.front() + "' has no matching bc";
      for (std::size_t i = 1; i < out.missing_required.size(); ++i)
        msg += ", '" + out.missing_required[i] + "'";
    } else {
      msg = "bc '" + out.unmapped_names.front() + "' matches no config rule";
    }
    throw S1Error(ErrCode::BcUnmapped, msg, cfg.path);
  }
  if (enforce && !out.unused_entries.empty()) {
    std::ostringstream os;
    os << "config entries ";
    for (std::size_t i = 0; i < out.unused_entries.size(); ++i) {
      if (i) os << ", ";
      os << out.unused_entries[i];
    }
    os << " match no bc in any input";
    throw S1Error(ErrCode::BcUnusedConfigEntry, os.str(), cfg.path);
  }
}

}  // namespace s1
