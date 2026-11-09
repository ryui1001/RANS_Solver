#pragma once
// S1 mesh IO kernel (public header) - criteria S1-R1..R10, conventions
// programs/tests/s1/fixtures/analytical.json["conventions"], notes docs/s1_notes.md.
// All failures throw S1Error (s1_core.hpp) with the frozen negative-fixture code,
// a located context and the preserved ADF/CGNS message in `cause` when present.

#include <cstdint>
#include <string>
#include <vector>

#include "s1_core.hpp"

namespace s1 {

enum class Kind { Null, Hex, Tet, Prism, Pyra, Quad, Tri };
const char* kind_name(Kind k);            // "HEXA_8" ... "" for Null
bool kind_is_volume(Kind k);
int kind_nodes(Kind k);                   // 0 for Null

struct Section {
  std::string name;
  Kind kind = Kind::Null;
  std::int64_t first = 0;                 // inclusive 1-based element id (ElementRange begin)
  std::int64_t last = 0;                  // inclusive
  int nbndry = 0;                          // Section_t boundary element count as stored
  std::vector<std::int64_t> conn;         // flat, n_elem * kind_nodes(kind)
  std::int64_t n_elem() const { return kind == Kind::Null ? 0 : last - first + 1; }
};

struct Boco {
  std::string name;
  std::string type;                       // cg_BCTypeName, e.g. "BCWallViscous"
  std::string family;                     // FamilyName node association ("" when absent)
  std::string pointset;                   // "PointRange" | "ElementRange" | "PointList" | ...
  std::int64_t first = 0, last = 0;       // for Point/ElementRange
  std::vector<std::int64_t> points;       // for PointList
  std::string grid_location;              // "" when node absent (read best-effort)
  long long n_faces() const {
    if (pointset == "PointList") return static_cast<long long>(points.size());
    return last >= first ? last - first + 1 : 0;
  }
};

// Zone-local GridConnectivity_t payload. S1 preserves the point set and donor
// identity verbatim; it does not infer cross-zone vertex equality from local
// element numbering.
struct GridConnection {
  std::string name;
  std::string donor_name;
  std::string type;                       // e.g. Abutting / Overset
  std::string location;                   // GridLocation_t
  std::string pointset_type;              // PointList / PointRange / ...
  std::vector<std::int64_t> points;
  std::string donor_zone_type;             // Structured / Unstructured
  std::string donor_pointset_type;
  std::string donor_datatype;
  std::vector<std::int64_t> donor_points;
};

struct Zone {
  std::string name;
  std::string zone_type;                  // "Unstructured" (accepted) / others rejected
  std::int64_t n_node = 0;
  std::int64_t n_cell = 0;                // verified volume-cell count (NCell3D)
  std::int64_t n_cell_declared = 0;       // ZoneSize[1]: NCell3D, including zero if declared
  std::int64_t n_boundary_vertices = 0;   // ZoneSize[2]: optional NBoundVertex, not faces
  std::int64_t n_elements = 0;            // sum of all section elements, including boundary faces
  std::int64_t element_id_max = 0;         // greatest 1-based section element id
  std::vector<double> coords;             // SoA x|y|z, size 3*n_node (raw, unchecked)
  std::vector<std::string> coord_names;    // canonical X/Y/Z array names as read
  std::vector<std::string> coord_datatypes; // RealDouble / RealSingle per coordinate array
  std::vector<Section> sections;
  std::vector<Boco> bocos;
  std::vector<GridConnection> interfaces;
  std::int64_t n_volume_sections() const;
};

struct MeshModel {
  std::string file;                       // path as opened
  std::string base_name;
  int cell_dim = 3;
  int physical_dim = 3;
  std::string cgns_version;               // cg_version() of the opened file
  std::vector<Zone> zones;

  double coord(std::size_t z, std::size_t axis, std::size_t i) const {
    const std::size_t n = static_cast<std::size_t>(zones[z].n_node);
    return zones[z].coords[i + axis * n];
  }
  long long total_cells() const;
  long long total_boco_faces() const;
};

// ---------------------------------------------------------------------------
// Reader / writer / fidelity
// ---------------------------------------------------------------------------
// Throws: FileNotFound, TruncatedFile, NotAnAdfFile, UnsupportedZoneType,
// UnsupportedElement, IndexOutOfRange, CountMismatch, NonFiniteCoordinate (only
// when check_finite), CgnsError. check_finite=false keeps raw NaN/Inf so that
// callers decide where to fail (info vs geometry stages).
void read_mesh(const std::string& path, MeshModel& out, bool check_finite = false);

// Writes one base, zones/sections/coords as stored; bocos as PointRange with
// FamilyName association. Used by the roundtrip check and fixture writer.
void write_cgns(const MeshModel& m, const std::string& path);

struct Fidelity {
  bool zones_ok = false, coords_ok = false, conn_ok = false, bc_ok = false,
       sections_ok = false;
  long long zones_a = 0, zones_b = 0;
  long long nodes_a = 0, nodes_b = 0, cells_a = 0, cells_b = 0;
  long long coord_equal = 0, coord_diff = 0, nan_pairs = 0;  // NaN==NaN counts equal
  long long conn_equal = 0, conn_diff = 0;
  long long bc_equal = 0, bc_diff = 0;
  long long interfaces_equal = 0, interfaces_diff = 0;
  std::string first_diff;                 // "" when bitwise identical
  bool interfaces_ok = false;
  bool identical() const {
    return zones_ok && coords_ok && conn_ok && bc_ok && sections_ok && interfaces_ok &&
           first_diff.empty();
  }
};
// Bitwise model comparison (coordinate bits via memcmp of doubles).
Fidelity compare_models(const MeshModel& a, const MeshModel& b);

// ---------------------------------------------------------------------------
// Geometry + face census (R2/R3/R6/R7)
// ---------------------------------------------------------------------------
struct FaceRef {
  std::int32_t cell = -1;                 // flat cell index over zones
  std::int32_t local = -1;                // local face slot in owner cell
};

// Compact census face. Memory is the dominant constraint on the largest NASA
// grids (21.8M unique faces), so vertices are fixed-size canonical int32 ids
// and owners are inline instead of per-face heap vectors. Global vertex ids are
// checked against INT32_MAX when the census is built (see build_light_census);
// a larger mesh is rejected explicitly rather than truncated. The 64-bit key is
// only a lookup accelerator: equality always compares the canonical vertex ids.
struct FaceRec {
  std::uint64_t key = 0;
  std::int32_t verts[4] = {-1, -1, -1, -1};  // sorted global 1-based ids
  std::int32_t cell[2] = {-1, -1};           // first two owners
  std::uint8_t local[2] = {0, 0};            // local face slot of those owners
  std::uint32_t nowners = 0;                 // exact owner count (>=3 means non-manifold)
};

struct NonManifoldFace {
  long long owners = 0;
  int nverts = 0;
  std::int32_t verts[4] = {-1, -1, -1, -1};
};

// Detailed per-face dump used only by the small analytical fixtures (the CLI
// never retains a full face vector for large meshes).
struct FaceDetail {
  std::uint64_t key = 0;
  std::vector<std::int64_t> verts;
  std::vector<FaceRef> owners;
  double s[3] = {0, 0, 0};
  double s_b[3] = {0, 0, 0};
};

struct CellStats {
  double volume = 0, eta_c = 0, aspect = 0, l_ref = 0, min_detj = 0;
  bool positive_volume = false, jac_positive = false;
};

struct GeometryOut {
  long long n_cells = 0, n_faces = 0, n_unique = 0;
  long long owned_once = 0, owned_twice = 0, owned_more = 0;
  long long duplicate_cells = 0, repeated_vertex_cells = 0;
  long long negative_volume = 0, zero_volume = 0, nonfinite = 0, nonfinite_values = 0;
  long long denominator_bad = 0, orientation_bad = 0, face_pairs = 0;
  long long jac_samples = 0, jac_nonpositive = 0;
  long long jacobian_evaluated_cells = 0;
  double vol_sum = 0, vol_sum_abs = 0, min_volume = 0, min_abs_j = 0, min_detj = 0;
  double eta_c_max = 0, eta_f_max = 0;      // relative closures (criteria R6/R7)
  long long eta_c_argmax_cell = -1, eta_f_argmax_face = -1;
  double area_sum = 0, min_aspect = 0, max_aspect = 0;
  bool orientation_mixed = false;           // sign of compensated volume differs between cells
  long long orientation_negative = 0;
  std::vector<NonManifoldFace> nonmanifold; // only faces with > 2 owners
  std::vector<FaceDetail> detailed_faces;  // only when face_detail is requested
  std::vector<CellStats> cells;             // only when per_cell
};

// Compensated (double-double) evaluation. strict=true enforces the frozen
// negative contract (DegenerateCell on volume<=0, NonManifoldFace, DuplicateCell,
// NonFiniteCoordinate, orientation-consistency per R2). jac_samples: 27|1|0.
void analyze_geometry(const MeshModel& m, GeometryOut& out, bool strict = true,
                      bool per_cell = false, int jac_samples = 27,
                      bool face_metrics = true, bool face_detail = false);

// ---------------------------------------------------------------------------
// BC mapping (R4)
// ---------------------------------------------------------------------------
struct BcRule {
  long long index = 0;                    // 1-based entry index in the config file
  std::string bc_name, family, bc_type, physical;
  std::string key_kind() const { return !bc_name.empty() ? "bc_name" : (!family.empty() ? "family" : "bc_type"); }
  std::string key_value() const { return !bc_name.empty() ? bc_name : (!family.empty() ? family : bc_type); }
  bool matches(const Boco& b) const;
};

struct BcConfig {
  std::string path;
  std::vector<std::string> require;       // required physical types
  std::vector<BcRule> rules;
};
// Minimal TOML subset: `require = ["a","b"]`, `[[bc]]` tables with string
// values, '#' comments. Throws S1Error(CgnsError -> code IoError/Corrupt) with
// "malformed" in the message on anything else.
void parse_bc_toml(const std::string& path, BcConfig& out);

struct BcMapping {
  std::string file, zone, bc_name, bc_type, family, physical;
  long long first = 0, last = 0, faces = 0;
  long long rule_index = 0;
};
struct BcCoverage {
  std::vector<BcMapping> mappings;
  long long boundary_faces = 0;           // singly-owned faces from the census
  long long declared_faces = 0, matched_faces = 0, undeclared_faces = 0;
  long long declared_not_found = 0;       // declared face sets not found in census
  std::vector<std::string> unmapped_names;      // bocos with no rule
  std::vector<std::string> missing_required;    // required physical types with 0 BCs
  std::vector<std::string> unused_entries;      // config rules matching no BC
  std::vector<std::string> ambiguous;           // "bc:<name>" with 2 physical types
  std::vector<std::string> physical_types;      // distinct types in use
  long long shared_type_max_tags = 0;     // R4: most tags sharing one physical type
};
// Validates every boco continuation range against its zone boundary-element
// count; throws BcRangeOutOfBounds including the offending index. Used by the
// `info` stage and by map_bc (frozen negative contract).
void check_bc_ranges(const MeshModel& m);

// Resolves declared boco face sets against the census of `files` (each file's
// model must be complete; census built here unless single_census is supplied
// for files.size()==1). Throws in check order: BcRangeOutOfBounds,
// BcMatchesNoFace, BcAmbiguousMapping, BcUnmapped, BcUnusedConfigEntry.
struct LightCensus;
void map_bc(const std::vector<const MeshModel*>& files, const BcConfig& cfg,
            BcCoverage& out, bool enforce = true,
            const LightCensus* single_census = nullptr);

// ---------------------------------------------------------------------------
// Fixture analysis (`analyze` CLI, in-memory specs from analytical.json inputs)
// ---------------------------------------------------------------------------
// spec_json: {"vertices":[[..8x3]|cells], "faces":[[..]], "cells":[[..]]}
// Emits JSON text (volume, per-cell volume/area vectors/L_ref/min_detJ,
// eta_c, shared-face eta_f table, census counts). Throws on malformed spec.
std::string analyze_fixture_json(const std::string& spec_json);
// Reads analytical.json and reports one fixture selected by id; without an id,
// verifies that the complete independent fixture document is parseable.
std::string analyze_analytical_document_json(const std::string& document_json,
                                             const std::string& only = "");

// ---------------------------------------------------------------------------
// Fixture CGNS builder from a structural spec (bc_family, two_zone_gc,
// extreme_doubles). Writes with the public CGNS writer; prints summary JSON.
// ---------------------------------------------------------------------------
std::string build_fixture_from_spec(const std::string& spec_json, const std::string& out_path);

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------
std::string sha256_file(const std::string& path);
std::string double_bits(double v);        // "0x%016llx"
bool read_file_tail(const std::string& path, long long n, std::string& out);
bool read_file_head(const std::string& path, long long n, std::string& out);

}  // namespace s1
