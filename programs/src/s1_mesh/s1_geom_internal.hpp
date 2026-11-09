#pragma once
// Internal geometry/census API shared by s1_geom.cpp, s1_bc.cpp and the CLI.
// Public entry points live in s1_mesh.hpp; these are the reusable kernels.
#include <cstdint>
#include <vector>

#include "s1_mesh.hpp"

namespace s1 {

// One volume cell, flat over zones (vertices are zone-local 1-based ids as
// stored in CGNS connectivity; global identity = (zone, id)).
struct FlatCell {
  std::int32_t zone = 0;       // index into MeshModel::zones
  std::int32_t section = 0;    // index into Zone::sections (volume sections only)
  std::int64_t elem = 0;       // 0-based element index inside the section
  Kind kind = Kind::Hex;
};

struct LightCensus {
  std::vector<FlatCell> cells;
  std::vector<FaceRec> faces;                       // unique faces, first two owners inline
  std::vector<std::int32_t> hash_head;              // chained key accelerator (bucket -> face)
  std::vector<std::int32_t> hash_next;              // next face in the same bucket
  std::vector<std::pair<std::int64_t, std::int64_t>> duplicate_groups;  // (cell a, cell b)
  long long owned_once = 0, owned_twice = 0, owned_more = 0;
  long long repeated_vertex_cells = 0;
  long long n_instance = 0;
  std::uint64_t dup_groups = 0;
};

// Builds the face census (exact sorted-vertex-set keys, hash-accelerated).
// Throws IndexOutOfRange only defensively; all range checks happen at read.
// Global vertex ids must fit in int32; a larger mesh is rejected explicitly.
void build_light_census(const MeshModel& m, LightCensus& out);

// Same analysis but reuses an already built census (topology/BC sharing).
void analyze_geometry_with_census(const MeshModel& m, LightCensus& lc, GeometryOut& out,
                                  bool strict, bool per_cell, int jac_samples,
                                  bool face_metrics);

// Range check that reuses an already built census (nullptr builds one only if
// a continuation range actually needs it). map_bc keeps one census per file.
void check_bc_ranges_with_census(const MeshModel& m, const LightCensus* lc);

// Declared boundary face = face instance of a boundary section (QUAD_4/TRI_3)
// at flat element position `pos` (1-based over boundary sections of a zone).
// Returns the instance's unique face key info for BC matching: fills the
// per-zone table once per file (lazily). `entries` are keyed by flat position.
struct DeclaredFace {
  std::uint64_t key = 0;
  std::vector<std::int64_t> verts;
  double s[3] = {0, 0, 0};   // outward vector from the declared element's own loop
  double c[3] = {0, 0, 0};   // first vertex − element vertex 0 (bitwise comparable)
  bool found = false;
};
void collect_declared_faces(const MeshModel& m, std::vector<DeclaredFace>& out);

}  // namespace s1
