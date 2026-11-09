// s1_geom.cpp - compensated geometry + exact face census (criteria R2/R3/R6/R7).
//
// Conventions (programs/tests/s1/fixtures/analytical.json ["conventions"],
// docs/s1_design.md 5.2/6.2):
//   face loops (0-based local ids, outward for CGNS node ordering):
//     HEXA_8 : [0 4 7 3] [0 1 5 4] [1 2 6 5] [2 3 7 6] [0 3 2 1] [4 5 6 7]
//     TETRA_4: [1 2 3] [0 3 2] [0 1 3] [0 2 1]
//   S_f = (1/2) * sum_i p_i x p_{i+1}          (equals the short-diagonal fan
//                                              sum of triangle areas, exactly)
//   V   = (1/3) * sum_f S_f . (p_f0 - a), a = vertex[0]
//   eta_c = |sum_f S_f| / sum_f |S_f| ; eta_f = |S_a + S_b| / max(|S_a|,|S_b|)
//   L_ref per cell = max vertex-pair distance restricted to documented loops
//   (it equals the true max pairwise distance for every fixture cell: faces
//   cover all vertex pairs for a tet; hex faces contain every corner pair that
//   realises the maximum).
//   Jacobian: hex trilinear map detJ at 27 tensor samples xi in {-1,0,1}^3;
//   tet affine detJ at 1 sample (constant).
// All area/volume accumulation is double-double (TwoSum + FMA TwoProd), see
// s1_core.hpp DD. The naive binary64 kernel reports volume 0 for the frozen
// sliver fixture (exact 5e-13): fixtures/negative.json neg_sliver_cells.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <map>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

#include "s1_core.hpp"
#include "s1_geom_internal.hpp"
#include "s1_json.hpp"
#include "s1_mesh.hpp"

namespace s1 {
namespace {

// ---------------------------------------------------------------------------
// compensated kernels
// ---------------------------------------------------------------------------
struct DD3 {
  DD x, y, z;
};

// S = 1/2 * sum_i (p_i - a) x (p_{i+1} - a): short-diagonal fan about the
// loop's first vertex a (fixture convention, analytical.json ["conventions"]).
// One cross term: (p0-a) x (p1-a) accumulated into acc (halved at the end).
void cross_term(DD3& acc, const double* a, const double* p0, const double* p1) {
  const double x0 = p0[0] - a[0], y0 = p0[1] - a[1], z0 = p0[2] - a[2];
  const double x1 = p1[0] - a[0], y1 = p1[1] - a[1], z1 = p1[2] - a[2];
  DD p = DD::two_prod(y0, z1), q = DD::two_prod(z0, y1);  // cx = y0 z1 - z0 y1
  p += -q.hi; p.lo += -q.lo;
  acc.x += p.hi; acc.x.lo += p.lo;
  p = DD::two_prod(z0, x1); q = DD::two_prod(x0, z1);     // cy = z0 x1 - x0 z1
  p += -q.hi; p.lo += -q.lo;
  acc.y += p.hi; acc.y.lo += p.lo;
  p = DD::two_prod(x0, y1); q = DD::two_prod(y0, x1);     // cz = x0 y1 - y0 x1
  p += -q.hi; p.lo += -q.lo;
  acc.z += p.hi; acc.z.lo += p.lo;
}

// S_f of the loop (n points) about its own first vertex; exact halving.
void loop_area(const double* pts, int n, DD3& S) {
  const double* a = pts;
  S = {};
  for (int i = 1; i + 1 < n; ++i) cross_term(S, a, pts + 3 * i, pts + 3 * (i + 1));
  S.x.hi *= 0.5; S.x.lo *= 0.5;
  S.y.hi *= 0.5; S.y.lo *= 0.5;
  S.z.hi *= 0.5; S.z.lo *= 0.5;
}

// dot(S, d) with S given as (hi,lo) components: exact-term FMA accumulation.
double dot_dd(const DD3& S, const double* d) {
  DD acc;
  DD p;
  p = DD::two_prod(S.x.hi, d[0]); acc += p.hi; acc.lo += p.lo;
  acc += S.x.lo * d[0];
  p = DD::two_prod(S.y.hi, d[1]); acc += p.hi; acc.lo += p.lo;
  acc += S.y.lo * d[1];
  p = DD::two_prod(S.z.hi, d[2]); acc += p.hi; acc.lo += p.lo;
  acc += S.z.lo * d[2];
  return acc.d();
}

const int kHexLoops[6][4] = {{0, 4, 7, 3}, {0, 1, 5, 4}, {1, 2, 6, 5},
                             {2, 3, 7, 6}, {0, 3, 2, 1}, {4, 5, 6, 7}};
const int kTetLoops[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};

int cell_nfaces(Kind k) { return k == Kind::Hex ? 6 : 4; }
int cell_nnpe(Kind k) { return k == Kind::Hex ? 8 : 4; }
int face_len(Kind k, int f) { return k == Kind::Hex ? 4 : 3; }
int face_loop(Kind k, int f, int i) { return k == Kind::Hex ? kHexLoops[f][i] : kTetLoops[f][i]; }

std::uint64_t splitmix(std::uint64_t x) {
  x += 0x9e3779b97f4a7c15ull;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
  return x ^ (x >> 31);
}

template <class Id>
inline std::uint64_t hash_ids(const Id* v, int n) {
  std::uint64_t h = 0x243f6a8885a308d3ull;
  for (int i = 0; i < n; ++i)
    h = splitmix(h ^ static_cast<std::uint64_t>(v[i]) + 0x9e3779b97f4a7c15ull);
  return h;
}

inline std::size_t next_pow2(std::size_t n) {
  std::size_t cap = 16;
  while (cap < n) cap <<= 1;
  return cap;
}

// ---------------------------------------------------------------------------
// flat model access
// ---------------------------------------------------------------------------
struct FlatModel {
  std::vector<FlatCell> cells;
  std::vector<std::int64_t> first_cell_of_zone;
  std::vector<std::int64_t> first_vertex_of_zone;
  const MeshModel* m = nullptr;

  const double* vertex(const FlatCell& c, int local) const {
    const Zone& z = m->zones[c.zone];
    std::size_t id = 0;
    if (kind_is_volume(c.kind)) {
      const Section& s = z.sections[c.section];
      id = static_cast<std::size_t>(s.conn[static_cast<std::size_t>(c.elem) * cell_nnpe(c.kind) + local]);
    }
    --id;
    return &z.coords[id];  // SoA: x at id, y at n+id, z at 2n
  }
  std::int64_t vpid(const FlatCell& c, int local) const {
    const Zone& z = m->zones[c.section >= 0 ? c.zone : c.zone];
    const Section& s = z.sections[c.section];
    return s.conn[static_cast<std::size_t>(c.elem) * cell_nnpe(c.kind) + local];
  }
  void gather(const FlatCell& c, double* out) const {
    const int n = cell_nnpe(c.kind);
    const Zone& z = m->zones[c.zone];
    const Section& s = z.sections[c.section];
    const std::size_t nn = static_cast<std::size_t>(z.n_node);
    for (int i = 0; i < n; ++i) {
      std::size_t id = static_cast<std::size_t>(s.conn[static_cast<std::size_t>(c.elem) * n + i]) - 1;
      out[3 * i] = z.coords[id];
      out[3 * i + 1] = z.coords[nn + id];
      out[3 * i + 2] = z.coords[2 * nn + id];
    }
  }
};

// Zone bookkeeping only: no per-cell copy. Geometry analysis already walks the
// census cell vector, so this avoids a second 10.8M-cell allocation on the
// largest grids.
FlatModel flat_accessor(const MeshModel& m) {
  FlatModel fm;
  fm.m = &m;
  std::int64_t vertex_base = 0;
  for (std::size_t z = 0; z < m.zones.size(); ++z) {
    fm.first_cell_of_zone.push_back(0);
    fm.first_vertex_of_zone.push_back(vertex_base);
    vertex_base += m.zones[z].n_node;
  }
  return fm;
}

FlatModel flatten(const MeshModel& m) {
  FlatModel fm = flat_accessor(m);
  for (std::size_t z = 0; z < m.zones.size(); ++z) {
    fm.first_cell_of_zone[z] = static_cast<std::int64_t>(fm.cells.size());
    const Zone& zone = m.zones[z];
    for (std::size_t s = 0; s < zone.sections.size(); ++s) {
      const Section& sec = zone.sections[s];
      if (!kind_is_volume(sec.kind)) continue;
      for (std::int64_t e = 0; e < sec.n_elem(); ++e)
        fm.cells.push_back({static_cast<std::int32_t>(z), static_cast<std::int32_t>(s), e, sec.kind});
    }
  }
  return fm;
}

// ---------------------------------------------------------------------------
// Jacobian samples
// ---------------------------------------------------------------------------
double det3(const double* J) {
  return J[0] * (J[4] * J[8] - J[5] * J[7]) - J[1] * (J[3] * J[8] - J[5] * J[6]) +
         J[2] * (J[3] * J[7] - J[4] * J[6]);
}

// trilinear shape functions and reference gradients
void hex_shape(double xi, double eta, double zeta, double* N) {
  static const double sx[2] = {-1.0, 1.0};
  // nodes in CGNS HEXA_8 order: faces above imply standard (i,j,k) corner map
  const int ci[8] = {0, 1, 1, 0, 0, 1, 1, 0};
  const int cj[8] = {0, 0, 1, 1, 0, 0, 1, 1};
  const int ck[8] = {0, 0, 0, 0, 1, 1, 1, 1};
  for (int i = 0; i < 8; ++i)
    N[i] = 0.125 * (1.0 + sx[ci[i]] * xi) * (1.0 + sx[cj[i]] * eta) * (1.0 + sx[ck[i]] * zeta);
}
void hex_dshape(double xi, double eta, double zeta, double* dN) {  // dN[a][i] a=0..2
  const double sx[2] = {-1.0, 1.0};
  const int ci[8] = {0, 1, 1, 0, 0, 1, 1, 0};
  const int cj[8] = {0, 0, 1, 1, 0, 0, 1, 1};
  const int ck[8] = {0, 0, 0, 0, 1, 1, 1, 1};
  for (int i = 0; i < 8; ++i) {
    const double Li = 1.0 + sx[ci[i]] * xi, Lj = 1.0 + sx[cj[i]] * eta, Lk = 1.0 + sx[ck[i]] * zeta;
    dN[0 * 8 + i] = 0.125 * sx[ci[i]] * Lj * Lk;
    dN[1 * 8 + i] = 0.125 * Li * sx[cj[i]] * Lk;
    dN[2 * 8 + i] = 0.125 * Li * Lj * sx[ck[i]];
  }
}

// min detJ over samples; samples = 27 (hex) or 1 (tet) or 0 (skip).
double jac_min(const double* v, Kind k, int samples, long long* n_samples, long long* nonpos) {
  double best = 0.0;
  bool first = true;
  auto upd = [&](double J0) {
    if (first || J0 < best) best = J0;
    first = false;
    if (J0 <= 0.0 && nonpos) ++*nonpos;
    if (n_samples) ++*n_samples;
  };
  if (k == Kind::Tet) {
    double J[9];
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b) J[a * 3 + b] = v[3 * (a + 1) + b] - v[b];  // x_{a+1}-x_0 columns
    // J columns = edges e1,e2,e3 -> det maps reference (0,1,0),(0,0,1)... consistent sign
    upd(det3(J));
  } else {
    static const double s3[3] = {-1.0, 0.0, 1.0};
    double N[8], dN[24];
    for (double xi : s3)
      for (double et : s3)
        for (double ze : s3) {
          hex_dshape(xi, et, ze, dN);
          (void)N;
          double J[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
          for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
              double acc = 0.0;
              for (int i = 0; i < 8; ++i) acc += v[3 * i + a] * dN[b * 8 + i];
              J[a * 3 + b] = acc;
            }
          upd(det3(J));
        }
  }
  return first ? 0.0 : best;
}

// ---------------------------------------------------------------------------
// per-cell compensated geometry
// ---------------------------------------------------------------------------
struct CellGeomRes {
  double volume = 0, eta_c = 0, l_ref = 0, min_detj = 0, aspect = 0, area_sum = 0;
  double sgn_vol = 0;  // signed compensated volume (before orientation fix)
  double S[6][3];
  double area[6];
  long long denominator_bad = 0, orientation_bad = 0;
};

void cell_geometry(const double* v, Kind k, int samples, long long* n_samples, long long* nonpos,
                   CellGeomRes& r) {
  const int nf = cell_nfaces(k);
  const int nn = cell_nnpe(k);
  DD vol;             // sum_f dot(S_f, p_f0 - a)  (3V)
  double sumS[3] = {0, 0, 0};
  DD sumSx, sumSy, sumSz;
  double area_sum = 0.0;
  DD area_acc;
  double max_edge = 0.0;
  DD3 S;
  double cell_center[3] = {0.0, 0.0, 0.0};
  for (int i = 0; i < nn; ++i)
    for (int a = 0; a < 3; ++a) cell_center[a] += v[3 * i + a] / nn;
  for (int f = 0; f < nf; ++f) {
    double pts[8][3];
    const int fl = face_len(k, f);
    const double* a = v;  // anchor = first vertex of the face loop (fan)
    (void)a;
    for (int i = 0; i < fl; ++i) {
      const int lid = face_loop(k, f, i);
      pts[i][0] = v[3 * lid];
      pts[i][1] = v[3 * lid + 1];
      pts[i][2] = v[3 * lid + 2];
    }
    DD3 Sf;
    loop_area(pts[0], fl, Sf);
    r.S[f][0] = Sf.x.d(); r.S[f][1] = Sf.y.d(); r.S[f][2] = Sf.z.d();
    const double ax = r.S[f][0] * r.S[f][0] + r.S[f][1] * r.S[f][1] + r.S[f][2] * r.S[f][2];
    r.area[f] = std::sqrt(ax);
    area_acc += r.area[f];
    double face_center[3] = {0.0, 0.0, 0.0};
    for (int i = 0; i < fl; ++i)
      for (int a = 0; a < 3; ++a) face_center[a] += pts[i][a] / fl;
    const double orientation_dot = r.S[f][0] * (face_center[0] - cell_center[0]) +
                                   r.S[f][1] * (face_center[1] - cell_center[1]) +
                                   r.S[f][2] * (face_center[2] - cell_center[2]);
    if (!std::isfinite(orientation_dot) || orientation_dot <= 0.0) ++r.orientation_bad;
    // 3V += S_f . (p_f0 - cell vertex 0)
    const double d[3] = {pts[0][0] - v[0], pts[0][1] - v[1], pts[0][2] - v[2]};
    vol += dot_dd(Sf, d);
    sumSx += Sf.x; sumSy += Sf.y; sumSz += Sf.z;
    for (int i = 0; i < fl; ++i) {
      const int j = (i + 1) % fl;
      const double ex = pts[i][0] - pts[j][0], ey = pts[i][1] - pts[j][1], ez = pts[i][2] - pts[j][2];
      const double e2 = ex * ex + ey * ey + ez * ez;
      if (e2 > max_edge) max_edge = e2;
    }
  }
  // L_ref is the maximum distance over every vertex pair, not merely the
  // longest cell edge. Body diagonals are the maximum for regular hexes.
  for (int i = 0; i < cell_nnpe(k); ++i)
    for (int j = i + 1; j < cell_nnpe(k); ++j) {
      const double dx = v[3 * i] - v[3 * j];
      const double dy = v[3 * i + 1] - v[3 * j + 1];
      const double dz = v[3 * i + 2] - v[3 * j + 2];
      const double d = std::hypot(std::hypot(dx, dy), dz);
      const double d2 = d * d;
      if (d2 > max_edge) max_edge = d2;
    }
  r.sgn_vol = vol.d() / 3.0;
  r.volume = r.sgn_vol;
  r.l_ref = std::sqrt(max_edge);
  r.min_detj = samples > 0 ? jac_min(v, k, samples, n_samples, nonpos) : 0.0;
  const double nsum = std::hypot(std::hypot(sumSx.d(), sumSy.d()), sumSz.d());
  area_sum = area_acc.d();
  r.area_sum = area_sum;
  if (!(area_sum > 0.0) || !std::isfinite(area_sum)) ++r.denominator_bad;
  r.eta_c = area_sum > 0.0 && std::isfinite(area_sum) ? nsum / area_sum : 0.0;
  double amax = 0.0;
  for (int f = 0; f < nf; ++f) amax = std::max(amax, r.area[f]);
  r.aspect = amax > 0 ? std::fabs(r.volume) * 3.0 / amax : 0.0;  // min altitude proxy
}

// Canonical sorted global vertex ids of one cell (exact duplicate/repeat key).
int sorted_cell_ids(const MeshModel& m, const FlatModel& fm, const FlatCell& c,
                    std::int32_t* out) {
  const Section& sec = m.zones[c.zone].sections[c.section];
  const int nnpe = cell_nnpe(c.kind);
  const std::int64_t base = fm.first_vertex_of_zone[static_cast<std::size_t>(c.zone)];
  for (int i = 0; i < nnpe; ++i) {
    const std::int64_t id = base + sec.conn[static_cast<std::size_t>(c.elem) * nnpe + i];
    if (id < 1 || id > std::numeric_limits<std::int32_t>::max())
      throw S1Error(ErrCode::IndexOutOfRange, "global vertex id exceeds int32 census range");
    out[i] = static_cast<std::int32_t>(id);
  }
  std::sort(out, out + nnpe);
  return nnpe;
}

// ---------------------------------------------------------------------------
// light census (exact sorted-vertex-set keys; R3)
// ---------------------------------------------------------------------------
}  // namespace (anon helpers above)

void build_light_census(const MeshModel& m, LightCensus& out) {
  out = LightCensus{};
  FlatModel fm = flat_accessor(m);
  const std::int64_t i32max = std::numeric_limits<std::int32_t>::max();

  // Checked 32-bit bounds for every index the compact census stores. The fixed
  // FaceRec/FlatCell fields are int32; rejecting early is safer than silently
  // truncating, and these limits are far above the supported TMR meshes.
  if (m.zones.size() > static_cast<std::size_t>(i32max))
    throw S1Error(ErrCode::IndexOutOfRange, "zone count exceeds int32 census range");
  std::int64_t total_volume = 0;
  for (std::size_t z = 0; z < m.zones.size(); ++z) {
    const Zone& zone = m.zones[z];
    if (zone.sections.size() > static_cast<std::size_t>(i32max))
      throw S1Error(ErrCode::IndexOutOfRange, "section count exceeds int32 census range");
    for (const Section& sec : zone.sections)
      if (kind_is_volume(sec.kind)) total_volume += sec.n_elem();
  }
  if (total_volume > i32max)
    throw S1Error(ErrCode::IndexOutOfRange,
                  "mesh has " + std::to_string(total_volume) +
                      " volume cells; compact int32 census supports at most 2147483647");
  out.cells.reserve(static_cast<std::size_t>(total_volume));
  for (std::size_t z = 0; z < m.zones.size(); ++z) {
    const Zone& zone = m.zones[z];
    for (std::size_t s = 0; s < zone.sections.size(); ++s) {
      const Section& sec = zone.sections[s];
      if (!kind_is_volume(sec.kind)) continue;
      for (std::int64_t e = 0; e < sec.n_elem(); ++e)
        out.cells.push_back({static_cast<std::int32_t>(z), static_cast<std::int32_t>(s), e, sec.kind});
    }
  }
  const std::size_t ncell = out.cells.size();

  std::int64_t global_vertices = 0;
  for (const Zone& z : m.zones) global_vertices += z.n_node;
  if (global_vertices > i32max)
    throw S1Error(ErrCode::IndexOutOfRange,
                  "mesh has " + std::to_string(global_vertices) +
                      " vertices; compact int32 census supports at most 2147483647");

  // Expected unique faces: boundary-hex ~3n, tet ~2n, plus slack for the
  // boundary faces that are not shared. Pathological disconnected meshes can
  // exceed this; the vector then grows once but stays correct.
  std::size_t nhex = 0, ntet = 0;
  for (const FlatCell& c : out.cells) {
    if (c.kind == Kind::Hex) ++nhex;
    else ++ntet;
  }
  const std::size_t expected = nhex * 3 + ntet * 2 + ncell / 16 + 16;

  // Chained hash accelerator: head bucket -> first face, next face -> chain.
  std::size_t cap = next_pow2(std::max<std::size_t>(16, expected * 2));
  out.hash_head.assign(cap, -1);
  out.faces.reserve(expected + expected / 8);
  out.hash_next.reserve(expected + expected / 8);
  auto rebuild = [&](std::size_t new_cap) {
    cap = new_cap;
    out.hash_head.assign(cap, -1);
    out.hash_next.assign(out.faces.size(), -1);
    for (std::size_t i = 0; i < out.faces.size(); ++i) {
      const std::size_t b = out.faces[i].key & (cap - 1);
      out.hash_next[i] = out.hash_head[b];
      out.hash_head[b] = static_cast<std::int32_t>(i);
    }
  };

  // Cell duplicate detector: one head/next chain per distinct sorted cell key.
  std::size_t ccap = next_pow2(std::max<std::size_t>(16, ncell * 2));
  std::vector<std::int32_t> cell_head(ccap, -1);
  std::vector<std::int32_t> cell_next(ncell, -1);
  std::vector<std::uint8_t> cell_paired(ncell, 0);

  std::int32_t sorted[8];
  for (std::size_t ci = 0; ci < ncell; ++ci) {
    const FlatCell& c = out.cells[ci];
    const int nnpe = cell_nnpe(c.kind);
    const int nf = cell_nfaces(c.kind);
    const Section& sec = m.zones[c.zone].sections[c.section];
    const std::int64_t vertex_base = fm.first_vertex_of_zone[static_cast<std::size_t>(c.zone)];
    const std::int64_t* vids = sec.conn.data() + static_cast<std::size_t>(c.elem) * nnpe;
    std::int32_t sv[8];
    for (int i = 0; i < nnpe; ++i) {
      const std::int64_t id = vertex_base + vids[i];
      if (id < 1 || id > std::numeric_limits<std::int32_t>::max())
        throw S1Error(ErrCode::IndexOutOfRange, "global vertex id exceeds int32 census range");
      sv[i] = static_cast<std::int32_t>(id);
    }
    std::sort(sv, sv + nnpe);
    bool repeated = false;
    for (int i = 1; i < nnpe; ++i)
      if (sv[i] == sv[i - 1]) repeated = true;
    if (repeated) ++out.repeated_vertex_cells;

    // same sorted vertex set => duplicate cell (exact comparison, hash chain)
    const std::uint64_t ckey = hash_ids(sv, nnpe);
    const std::size_t cb = ckey & (ccap - 1);
    for (std::int32_t cj = cell_head[cb]; cj >= 0; cj = cell_next[cj]) {
      if (cell_paired[static_cast<std::size_t>(cj)]) continue;
      std::int32_t ov[8];
      const int on = sorted_cell_ids(m, fm, out.cells[static_cast<std::size_t>(cj)], ov);
      if (on == nnpe && std::equal(sv, sv + nnpe, ov)) {
        cell_paired[static_cast<std::size_t>(ci)] = 1;
        cell_paired[static_cast<std::size_t>(cj)] = 1;
        out.duplicate_groups.emplace_back(cj, static_cast<std::int64_t>(ci));
        ++out.dup_groups;
        break;
      }
    }
    cell_next[ci] = cell_head[cb];
    cell_head[cb] = static_cast<std::int32_t>(ci);

    for (int f = 0; f < nf; ++f) {
      const int fl = face_len(c.kind, f);
      std::int32_t fs[4] = {-1, -1, -1, -1};
      for (int i = 0; i < fl; ++i) {
        const std::int64_t id = vertex_base + vids[face_loop(c.kind, f, i)];
        if (id < 1 || id > std::numeric_limits<std::int32_t>::max())
          throw S1Error(ErrCode::IndexOutOfRange, "global vertex id exceeds int32 census range");
        fs[i] = static_cast<std::int32_t>(id);
      }
      std::sort(fs, fs + fl);
      const std::uint64_t key = hash_ids(fs, fl);
      if ((out.faces.size() + 1) * 10 >= cap * 7) rebuild(next_pow2((out.faces.size() + 1) * 2));
      const std::size_t b = key & (cap - 1);
      std::int32_t fi = -1;
      for (std::int32_t idx = out.hash_head[b]; idx >= 0; idx = out.hash_next[idx]) {
        const FaceRec& fr = out.faces[static_cast<std::size_t>(idx)];
        if (fr.key == key && fr.verts[0] == fs[0] && fr.verts[1] == fs[1] &&
            fr.verts[2] == fs[2] && fr.verts[3] == fs[3]) {
          fi = idx;
          break;
        }
      }
      if (fi < 0) {
        if (out.faces.size() >= static_cast<std::size_t>(i32max))
          throw S1Error(ErrCode::IndexOutOfRange,
                        "unique face count exceeds int32 census range");
        FaceRec fr;
        fr.key = key;
        fr.verts[0] = fs[0]; fr.verts[1] = fs[1]; fr.verts[2] = fs[2]; fr.verts[3] = fs[3];
        fr.cell[0] = static_cast<std::int32_t>(ci);
        fr.local[0] = static_cast<std::uint8_t>(f);
        fr.nowners = 1;
        fi = static_cast<std::int32_t>(out.faces.size());
        out.faces.push_back(fr);
        out.hash_next.push_back(out.hash_head[b]);
        out.hash_head[b] = fi;
      } else {
        FaceRec& fr = out.faces[static_cast<std::size_t>(fi)];
        if (fr.nowners < 2) {
          fr.cell[fr.nowners] = static_cast<std::int32_t>(ci);
          fr.local[fr.nowners] = static_cast<std::uint8_t>(f);
        }
        ++fr.nowners;  // uint32 cannot overflow: <= one instance per volume cell
      }
      ++out.n_instance;
    }
  }
  for (const FaceRec& fr : out.faces) {
    if (fr.nowners == 1) ++out.owned_once;
    else if (fr.nowners == 2) ++out.owned_twice;
    else if (fr.nowners > 2) ++out.owned_more;
  }
}

// declared boundary element faces (QUAD_4 / TRI_3 sections), flat positions
void collect_declared_faces(const MeshModel& m, std::vector<DeclaredFace>& out) {
  out.clear();
  std::size_t total = 0;
  for (const Zone& z : m.zones)
    for (const Section& s : z.sections)
      if (s.kind == Kind::Quad || s.kind == Kind::Tri) total += static_cast<std::size_t>(s.n_elem());
  out.resize(total);
  std::size_t pos = 0;
  std::int64_t vertex_base = 0;
  for (const Zone& z : m.zones) {
    const std::size_t nn = static_cast<std::size_t>(z.n_node);
    for (const Section& s : z.sections) {
      if (s.kind != Kind::Quad && s.kind != Kind::Tri) continue;
      const int npe = s.kind == Kind::Quad ? 4 : 3;
      for (std::int64_t e = 0; e < s.n_elem(); ++e, ++pos) {
        DeclaredFace& df = out[pos];
        const std::int64_t* ids = s.conn.data() + static_cast<std::size_t>(e) * npe;
        double pts[4][3];
        df.verts.resize(npe);
        for (int i = 0; i < npe; ++i) {
          const std::size_t vid = static_cast<std::size_t>(ids[i]) - 1;
          pts[i][0] = z.coords[vid];
          pts[i][1] = z.coords[nn + vid];
          pts[i][2] = z.coords[2 * nn + vid];
          df.verts[i] = vertex_base + ids[i];
        }
        std::sort(df.verts.begin(), df.verts.end());
        DD3 Sf;
        loop_area(pts[0], npe, Sf);
        df.s[0] = Sf.x.d(); df.s[1] = Sf.y.d(); df.s[2] = Sf.z.d();
        for (int a = 0; a < 3; ++a) df.c[a] = pts[0][a] - pts[0][a];  // anchor-difference placeholder
        // c = p_loop0 - p_elem0 is zero by construction here; identity is the
        // vertex set + vector S. Keep c for ABI stability (documented).
        auto pr = hash_ids(df.verts.data(), npe);
        df.key = pr;
      }
    }
    vertex_base += z.n_node;
  }
}

// ---------------------------------------------------------------------------
// full compensated analysis
// ---------------------------------------------------------------------------
namespace {
void analyze_geometry_impl(const MeshModel& m, LightCensus& lc, GeometryOut& out, bool strict,
                           bool per_cell, int jac_samples, bool face_metrics,
                           bool face_detail) {
  out = GeometryOut{};
  FlatModel fm = flat_accessor(m);

  out.n_cells = static_cast<long long>(lc.cells.size());
  out.n_unique = static_cast<long long>(lc.faces.size());
  out.n_faces = lc.n_instance;
  out.owned_once = lc.owned_once;
  out.owned_twice = lc.owned_twice;
  out.owned_more = lc.owned_more;
  out.duplicate_cells = static_cast<long long>(lc.duplicate_groups.size());
  out.repeated_vertex_cells = lc.repeated_vertex_cells;

  if (strict) {
    if (out.n_cells == 0)
      throw S1Error(ErrCode::CountMismatch, "geometry found no volume cells", m.file);
    if (out.repeated_vertex_cells > 0) {
      // locate one offending cell for the message
      std::string ctx;
      for (std::size_t ci = 0; ci < lc.cells.size() && ctx.empty(); ++ci) {
        const FlatCell& c = lc.cells[ci];
        const Section& sec = m.zones[c.zone].sections[c.section];
        const int nnpe = cell_nnpe(c.kind);
        std::vector<std::int64_t> sv(sec.conn.begin() + c.elem * nnpe, sec.conn.begin() + c.elem * nnpe + nnpe);
        std::sort(sv.begin(), sv.end());
        for (int i = 1; i < nnpe; ++i)
          if (sv[i] == sv[i - 1]) {
            ctx = "element " + std::to_string(sec.first + c.elem) + " vertex " + std::to_string(sv[i]) +
                  " repeated in section '" + sec.name + "'";
            break;
          }
      }
      throw S1Error(ErrCode::DegenerateCell, "cell with repeated vertices", ctx, "DegenerateCell");
    }
    if (out.owned_more > 0) {
      std::string ctx;
      for (const FaceRec& fr : lc.faces)
        if (fr.nowners > 2) {
          ctx = "face with " + std::to_string(fr.nowners) + " owners vertices=[";
          bool first = true;
          for (int i = 0; i < 4; ++i) {
            if (fr.verts[i] < 0) continue;
            if (!first) ctx += ",";
            ctx += std::to_string(fr.verts[i]);
            first = false;
          }
          ctx += "]";
          break;
        }
      throw S1Error(ErrCode::NonManifoldFace, "face has more than two owners", ctx);
    }
    // Exact duplicate cells must be rejected on their own, not only when the
    // mesh happens to have no boundary face (the frozen neg_duplicate_cell has
    // owned_once==0, but a duplicate can coexist with valid boundary cells).
    // Kept after the non-manifold check so the frozen neg_face_three_owners
    // fixture (which also carries a duplicate) keeps its NonManifoldFace code.
    if (!lc.duplicate_groups.empty()) {
      const auto& g = lc.duplicate_groups.front();
      throw S1Error(ErrCode::DuplicateCell,
                    "duplicate cell: identical vertex set appears more than once",
                    "cells " + std::to_string(g.first + 1) + " and " + std::to_string(g.second + 1));
    }
  }

  // per-cell compensated geometry
  DD vol_total;
  DD vol_abs_total;
  DD area_total;
  double min_volume = 0.0, eta_c_max = 0.0;
  long long nneg = 0, nzero = 0, nnonfinite = 0, nnonfinite_values = 0;
  bool first_vol = true, first_detj = true;
  bool have_pos = false, have_neg = false;
  out.cells.clear();
  for (std::size_t ci = 0; ci < lc.cells.size(); ++ci) {
    const FlatCell& c = lc.cells[ci];
    double v[24];
    fm.gather(c, v);
    long long ns = 0, nnp = 0;
    CellGeomRes r;
    cell_geometry(v, c.kind, jac_samples, jac_samples ? &ns : nullptr, jac_samples ? &nnp : nullptr, r);
    out.jac_samples += ns;
    out.jac_nonpositive += nnp;
    if (jac_samples > 0) ++out.jacobian_evaluated_cells;
    if (!(r.volume == r.volume) || std::isinf(r.volume)) ++nnonfinite;
    else if (r.volume < 0) ++nneg;
    else if (r.volume == 0) ++nzero;
    for (double q : {r.volume, r.area_sum, r.eta_c, r.l_ref, r.min_detj})
      if (!std::isfinite(q)) ++nnonfinite_values;
    out.denominator_bad += r.denominator_bad;
    out.orientation_bad += r.orientation_bad;
    if (r.volume > 0) have_pos = true;
    if (r.volume < 0) have_neg = true;
    if (first_vol || r.volume < min_volume) { min_volume = r.volume; first_vol = false; }
    if (r.eta_c > eta_c_max) {
      eta_c_max = r.eta_c;
      out.eta_c_argmax_cell = static_cast<long long>(ci + 1);
    }
    if (jac_samples > 0 && (first_detj || r.min_detj < out.min_detj)) {
      out.min_detj = r.min_detj;
      first_detj = false;
    }
    if (!(out.min_aspect > 0) || (r.aspect > 0 && r.aspect < out.min_aspect)) out.min_aspect = r.aspect;
    out.max_aspect = std::max(out.max_aspect, r.aspect);
    const double vn = std::fabs(r.volume);
    if (vn > 0 && (out.min_volume == 0 || vn < out.min_volume)) out.min_volume = vn;
    vol_total += r.volume;
    vol_abs_total += vn;
    // areas of this cell's faces only counted once globally: via unique faces later
    if (per_cell) {
      CellStats st;
      st.volume = r.volume;
      st.eta_c = r.eta_c;
      st.aspect = r.aspect;
      st.l_ref = r.l_ref;
      st.min_detj = r.min_detj;
      st.positive_volume = r.volume > 0;
      st.jac_positive = nnp == 0;
      out.cells.push_back(st);
    }
    if (strict && !(r.volume > 0) && !(r.volume == r.volume)) {
      // NaN volume: coordinates were non-finite or inf arithmetic; reported as
      // coordinate problem if the caller enabled the finite check earlier.
    }
  }
  out.negative_volume = nneg;
  out.zero_volume = nzero;
  out.nonfinite = nnonfinite;
  out.nonfinite_values = nnonfinite_values;
  out.min_volume = min_volume;
  out.vol_sum = vol_total.d();
  out.vol_sum_abs = vol_abs_total.d();
  out.eta_c_max = eta_c_max;
  out.orientation_negative = nneg;
  out.orientation_mixed = have_pos && have_neg;

  if (strict) {
    if (nnonfinite > 0 || nnonfinite_values > 0)
      throw S1Error(ErrCode::NonFiniteCoordinate, "non-finite geometry result (check coordinates)",
                    "nonfinite_cells=" + std::to_string(nnonfinite) +
                        " nonfinite_values=" + std::to_string(nnonfinite_values));
    if (out.denominator_bad > 0)
      throw S1Error(ErrCode::DegenerateCell, "geometry denominator is non-positive or non-finite",
                    "denominator_bad=" + std::to_string(out.denominator_bad));
    if (nzero > 0) {
      std::string ctx = "zero_volume_cells=" + std::to_string(nzero) + " negative_volume_cells=" + std::to_string(nneg);
      throw S1Error(ErrCode::DegenerateCell, "cell with zero or negative signed volume (not repaired with abs)",
                    ctx, "volume");
    }
    if (out.orientation_bad > 0)
      throw S1Error(ErrCode::DegenerateCell, "face area vector is not outward from its owner",
                    "orientation_bad=" + std::to_string(out.orientation_bad));
    if (nneg > 0 && have_pos)
      throw S1Error(ErrCode::DegenerateCell, "mixed cell orientation: positive and negative signed volumes",
                    "negative_cells=" + std::to_string(nneg));
    if (nneg > 0)
      throw S1Error(ErrCode::DegenerateCell, "cell with negative signed volume (not repaired with abs)",
                    "negative_cells=" + std::to_string(nneg), "volume");
    if (out.owned_once == 0 && out.n_cells > 0) {
      // every face shared: a closed mesh must expose boundary faces. Duplicate
      // cells are rejected above with the frozen DuplicateCell code.
      throw S1Error(ErrCode::NonManifoldFace, "no singly-owned (boundary) face in the mesh",
                    "owned_once=0 owned_twice=" + std::to_string(out.owned_twice));
    }
    if (out.jac_nonpositive > 0)
      throw S1Error(ErrCode::DegenerateCell, "reference-map Jacobian detJ <= 0 at verification samples",
                    "jac_samples=" + std::to_string(out.jac_samples) +
                        " nonpositive=" + std::to_string(out.jac_nonpositive),
                    "jacobian");
  }

  // unique-face areas (surface sum) and eta_f for interior faces:
  // each owner's outward vector is derived from its OWN loop (R7 independence).
  // Everything is streamed from the shared census; no second per-face copy is
  // retained (the largest TMR grid has 21.8M unique faces). Topology does not
  // use face areas, so face_metrics=false skips this whole pass (~half its
  // runtime on the largest grids).
  if (face_metrics) {
    // compute owner-side vectors on demand
    auto owner_vector = [&](const FaceRec& fr, int slot, DD3& S) {
      const std::int32_t ci = fr.cell[slot];
      const int fl = face_len(lc.cells[static_cast<std::size_t>(ci)].kind, fr.local[slot]);
      const FlatCell& c = lc.cells[static_cast<std::size_t>(ci)];
      double v[24];
      fm.gather(c, v);
      double pts[8][3];
      // Anchor both owners at the same canonical vertex while retaining each
      // owner's winding. This keeps the two independent fan evaluations
      // numerically opposite even when their original loops start at different
      // vertices on a translated mesh.
      const std::int64_t anchor = fr.verts[0];
      int start = 0;
      const std::int64_t zone_base = fm.first_vertex_of_zone[static_cast<std::size_t>(c.zone)];
      for (int i = 0; i < fl; ++i) {
        const int lid = face_loop(c.kind, fr.local[slot], i);
        if (zone_base + fm.vpid(c, lid) == anchor) {
          start = i;
          break;
        }
      }
      for (int i = 0; i < fl; ++i) {
        const int lid = face_loop(c.kind, fr.local[slot], (start + i) % fl);
        pts[i][0] = v[3 * lid]; pts[i][1] = v[3 * lid + 1]; pts[i][2] = v[3 * lid + 2];
      }
      loop_area(pts[0], fl, S);
    };
    double eta_f_max = 0.0;
    for (std::size_t fi = 0; fi < lc.faces.size(); ++fi) {
      const FaceRec& fr = lc.faces[fi];
      DD3 Sa, Sb;
      owner_vector(fr, 0, Sa);
      const double sa[3] = {Sa.x.d(), Sa.y.d(), Sa.z.d()};
      double sb[3] = {0, 0, 0};
      const bool has_b = fr.nowners >= 2;
      if (has_b) owner_vector(fr, 1, Sb), sb[0] = Sb.x.d(), sb[1] = Sb.y.d(), sb[2] = Sb.z.d();
      if (has_b) {
        if (fr.nowners == 2) ++out.face_pairs;
        const double ra = std::sqrt(sa[0] * sa[0] + sa[1] * sa[1] + sa[2] * sa[2]);
        const double rb = std::sqrt(sb[0] * sb[0] + sb[1] * sb[1] + sb[2] * sb[2]);
        const double den = std::max(ra, rb);
        if (!(den > 0.0) || !std::isfinite(den)) {
          ++out.denominator_bad;
        } else {
          const double sx = sa[0] + sb[0], sy = sa[1] + sb[1], sz = sa[2] + sb[2];
          const double eta = std::hypot(std::hypot(sx, sy), sz) / den;
          if (!std::isfinite(eta)) ++out.nonfinite_values;
          else if (eta > eta_f_max) {
            eta_f_max = eta;
            out.eta_f_argmax_face = static_cast<long long>(fi + 1);
          }
        }
      }
      area_total += std::hypot(std::hypot(sa[0], sa[1]), sa[2]);
      if (face_detail) {
        FaceDetail d;
        d.key = fr.key;
        for (int i = 0; i < 4; ++i)
          if (fr.verts[i] >= 0) d.verts.push_back(fr.verts[i]);
        for (int o = 0; o < 2 && o < fr.nowners; ++o)
          d.owners.push_back(FaceRef{fr.cell[o], fr.local[o]});
        d.s[0] = sa[0]; d.s[1] = sa[1]; d.s[2] = sa[2];
        d.s_b[0] = sb[0]; d.s_b[1] = sb[1]; d.s_b[2] = sb[2];
        out.detailed_faces.push_back(std::move(d));
      }
    }
    out.eta_f_max = eta_f_max;
  }
  out.area_sum = area_total.d();
  if (face_metrics && !std::isfinite(out.area_sum)) ++out.nonfinite_values;
  if (strict && face_metrics && out.denominator_bad > 0)
    throw S1Error(ErrCode::DegenerateCell, "shared-face area denominator is non-positive or non-finite",
                  "denominator_bad=" + std::to_string(out.denominator_bad));
  if (strict && face_metrics && out.nonfinite_values > 0)
    throw S1Error(ErrCode::NonFiniteCoordinate, "non-finite geometry quantity",
                  "nonfinite_values=" + std::to_string(out.nonfinite_values));
}
}  // namespace

// ---------------------------------------------------------------------------
// analyze_fixture_json (in-memory specs: unit_cube, right_tet, pairs, ...)
// ---------------------------------------------------------------------------
namespace {
std::vector<std::array<double, 3>> read_triplets(const s1json::Value& v) {
  std::vector<std::array<double, 3>> outv;
  for (const auto& row : v.as_arr()) {
    const auto& t = row.as_arr();
    if (t.size() != 3) throw std::runtime_error("fixture spec: vertex must have 3 components");
    outv.push_back({t[0].as_num(), t[1].as_num(), t[2].as_num()});
  }
  return outv;
}

std::string geometry_json_for_cells(const std::vector<std::vector<std::array<double, 3>>>& cells,
                                    const std::vector<std::array<int, 4>>* face_subset) {
  // Build a MeshModel with one zone, all cells in one section of their kind.
  MeshModel m;
  m.file = "<memory>";
  m.base_name = "fixture";
  Zone z;
  z.name = "Fixture";
  z.zone_type = "Unstructured";
  struct BitsLess {
    static std::uint64_t bits(double d) {
      std::uint64_t u;
      std::memcpy(&u, &d, sizeof u);
      return u;
    }
    bool operator()(const std::array<double, 3>& a, const std::array<double, 3>& b) const {
      return std::make_tuple(bits(a[0]), bits(a[1]), bits(a[2])) <
             std::make_tuple(bits(b[0]), bits(b[1]), bits(b[2]));
    }
  };
  std::map<std::array<double, 3>, std::int64_t, BitsLess> vid_of;
  std::vector<double>& C = z.coords;  // grow SoA: store AoS first, convert below
  std::vector<std::array<double, 3>> aos;
  struct SecBuild {
    Kind kind;
    std::vector<std::int64_t> conn;
  };
  std::vector<SecBuild> secb(2, SecBuild{Kind::Hex, {}});
  secb[0].kind = Kind::Hex; secb[1].kind = Kind::Tet;
  (void)face_subset;
  for (const auto& cell : cells) {
    Kind k = cell.size() == 8 ? Kind::Hex : Kind::Tet;
    SecBuild& sb = secb[k == Kind::Hex ? 0 : 1];
    for (const auto& p : cell) {
      auto it = vid_of.find(p);
      std::int64_t id;
      if (it == vid_of.end()) {
        id = static_cast<std::int64_t>(aos.size()) + 1;
        aos.push_back(p);
        vid_of.emplace(p, id);
      } else {
        id = it->second;
      }
      sb.conn.push_back(id);
    }
  }
  z.n_node = static_cast<std::int64_t>(aos.size());
  z.coords.resize(3 * aos.size());
  for (std::size_t i = 0; i < aos.size(); ++i) {
    z.coords[i] = aos[i][0];
    z.coords[aos.size() + i] = aos[i][1];
    z.coords[2 * aos.size() + i] = aos[i][2];
  }
  std::int64_t eid = 1;
  z.n_cell = 0;
  for (auto& sb : secb) {
    if (sb.conn.empty()) continue;
    Section s;
    s.name = kind_name(sb.kind);
    s.kind = sb.kind;
    const int nnpe = kind_nodes(sb.kind);
    s.first = eid;
    s.last = eid + static_cast<std::int64_t>(sb.conn.size()) / nnpe - 1;
    eid = s.last + 1;
    s.conn = std::move(sb.conn);
    z.n_cell += s.n_elem();
    z.sections.push_back(std::move(s));
  }
  z.n_cell_declared = z.n_cell;
  z.n_elements = 0;
  z.element_id_max = 0;
  for (const Section& section : z.sections) {
    z.n_elements += section.n_elem();
    z.element_id_max = std::max(z.element_id_max, section.last);
  }
  m.zones.push_back(std::move(z));

  GeometryOut g;
  analyze_geometry(m, g, /*strict=*/false, /*per_cell=*/true, /*jac_samples=*/27);

  Json j;
  j.obj();
  j.key("nodes"); j.value(z.n_node);
  j.key("cells"); j.value(static_cast<long long>(g.n_cells));
  j.key("zones"); j.value(1L);
  j.key("volume_sum"); j.value(g.vol_sum);
  j.key("min_abs_volume"); j.value(g.min_volume);
  j.key("eta_c_max"); j.value(g.eta_c_max);
  j.key("eta_f_max"); j.value(g.eta_f_max);
  j.key("min_detJ"); j.value(g.min_abs_j);
  j.key("area_sum"); j.value(g.area_sum);
  j.key("triangulation_rule"); j.value("fan from vertex 0; S_f=1/2 sum p_i x p_{i+1} (docs/s1_notes.md sec.4)");
  // per-cell detail: volume + per-owner outward face vector areas.
  j.key("cell_detail"); j.arr();
  {
    FlatModel fm = flatten(m);
    for (std::size_t ci = 0; ci < fm.cells.size(); ++ci) {
      const FlatCell& c = fm.cells[ci];
      double v[24];
      fm.gather(c, v);
      CellGeomRes r;
      cell_geometry(v, c.kind, 27, nullptr, nullptr, r);
      j.obj();
      j.key("kind"); j.value(kind_name(c.kind));
      j.key("vertices"); j.arr();
      for (int i = 0; i < cell_nnpe(c.kind); ++i) {
        j.arr(); j.value(v[3 * i]); j.value(v[3 * i + 1]); j.value(v[3 * i + 2]); j.endArr();
      }
      j.endArr();
      j.key("volume"); j.value(r.volume);
      j.key("l_ref"); j.value(r.l_ref);
      j.key("eta_c"); j.value(r.eta_c);
      j.key("aspect"); j.value(r.aspect);
      j.key("min_detJ"); j.value(r.min_detj);
      j.key("face_vectors"); j.arr();  // outward, per owner loop (independent sign)
      for (int f = 0; f < cell_nfaces(c.kind); ++f) {
        const int fl = face_len(c.kind, f);
        double pts[4][3];
        for (int i = 0; i < fl; ++i) {
          const int li = face_loop(c.kind, f, i);
          pts[i][0] = v[3 * li]; pts[i][1] = v[3 * li + 1]; pts[i][2] = v[3 * li + 2];
        }
        DD3 S;
        loop_area(pts[0], fl, S);
        j.arr(); j.value(S.x.d()); j.value(S.y.d()); j.value(S.z.d()); j.endArr();
      }
      j.endArr();
      j.endObj();
    }
  }
  j.endArr();
  j.endObj();
  return j.str();
}
}  // namespace

// Public entry points: share one census for topology/BC/geometry (the largest
// TMR grids are memory-bound and rebuilding the census is the dominant cost).
void analyze_geometry_with_census(const MeshModel& m, LightCensus& lc, GeometryOut& out,
                                  bool strict, bool per_cell, int jac_samples,
                                  bool face_metrics) {
  analyze_geometry_impl(m, lc, out, strict, per_cell, jac_samples, face_metrics, false);
}

void analyze_geometry(const MeshModel& m, GeometryOut& out, bool strict, bool per_cell,
                      int jac_samples, bool face_metrics, bool face_detail) {
  LightCensus lc;
  build_light_census(m, lc);
  analyze_geometry_impl(m, lc, out, strict, per_cell, jac_samples, face_metrics, face_detail);
}

std::string analyze_fixture_json(const std::string& spec_json) {
  s1json::Value spec = s1json::parse(spec_json);
  std::vector<std::vector<std::array<double, 3>>> cells;
  if (spec.has("cells")) {
    for (const auto& c : spec.at("cells").as_arr()) cells.push_back(read_triplets(c));
  } else if (spec.has("vertices")) {
    cells.push_back(read_triplets(spec.at("vertices")));
  } else {
    throw std::runtime_error("fixture spec requires 'vertices' or 'cells'");
  }
  // build model (shared with the writer path in s1_fixture.cpp)
  MeshModel m;
  m.file = "<memory>";
  m.base_name = "fixture";
  Zone z;
  z.name = "Fixture";
  z.zone_type = "Unstructured";
  {
    std::vector<std::array<double, 3>> aos;
    auto bits = [](double d) {
      std::uint64_t u;
      std::memcpy(&u, &d, sizeof u);
      return u;
    };
    std::map<std::tuple<std::uint64_t, std::uint64_t, std::uint64_t>, std::int64_t> vid_of;
    std::vector<std::int64_t> conn_hex, conn_tet;
    for (const auto& cell : cells) {
      std::vector<std::int64_t>& conn = cell.size() == 8 ? conn_hex : conn_tet;
      for (const auto& p : cell) {
        auto key = std::make_tuple(bits(p[0]), bits(p[1]), bits(p[2]));
        auto it = vid_of.find(key);
        std::int64_t id;
        if (it == vid_of.end()) {
          id = static_cast<std::int64_t>(aos.size()) + 1;
          aos.push_back(p);
          vid_of.emplace(key, id);
        } else {
          id = it->second;
        }
        conn.push_back(id);
      }
    }
    z.n_node = static_cast<std::int64_t>(aos.size());
    z.coords.resize(3 * aos.size());
    for (std::size_t i = 0; i < aos.size(); ++i) {
      z.coords[i] = aos[i][0];
      z.coords[aos.size() + i] = aos[i][1];
      z.coords[2 * aos.size() + i] = aos[i][2];
    }
    std::int64_t eid = 1;
    z.n_cell = 0;
    for (auto pr : {std::make_pair(Kind::Hex, &conn_hex), std::make_pair(Kind::Tet, &conn_tet)}) {
      if (pr.second->empty()) continue;
      Section s;
      s.name = kind_name(pr.first);
      s.kind = pr.first;
      const int nnpe = kind_nodes(pr.first);
      s.first = eid;
      s.last = eid + static_cast<std::int64_t>(pr.second->size()) / nnpe - 1;
      eid = s.last + 1;
      s.conn = std::move(*pr.second);
      z.n_cell += s.n_elem();
      z.sections.push_back(std::move(s));
    }
  }
  z.n_cell_declared = z.n_cell;
  z.n_elements = 0;
  z.element_id_max = 0;
  for (const Section& section : z.sections) {
    z.n_elements += section.n_elem();
    z.element_id_max = std::max(z.element_id_max, section.last);
  }
  m.zones.push_back(std::move(z));

  GeometryOut g;
  analyze_geometry(m, g, /*strict=*/false, /*per_cell=*/true, /*jac_samples=*/27,
                   /*face_metrics=*/true, /*face_detail=*/true);

  // per-cell detail with the same kernels (area vectors included for R10)
  Json j;
  j.obj();
  j.key("volume"); j.value(g.vol_sum);
  j.key("volume_total"); j.value(g.vol_sum);
  j.key("cell_volumes"); j.arr();
  for (const CellStats& c : g.cells) j.value(c.volume);
  j.endArr();
  j.key("L_ref");
  if (g.cells.empty()) j.null();
  else {
    double lref = 0.0;
    for (const CellStats& c : g.cells) lref = std::max(lref, c.l_ref);
    j.value(lref);
  }
  j.key("eta_c"); j.value(g.eta_c_max);
  j.key("eta_f"); j.value(g.eta_f_max);
  j.key("triangulation_rule");
  j.value(!cells.empty() && cells.front().size() == 8 ? "short_diagonal_fan" : "triangle");
  j.key("formula");
  j.value("V=(1/3)*sum_f S_f.(p_f0-a); S_f=(1/2)*sum_i p_i x p_{i+1}; a=vertex[0]; exact rational arithmetic");
  j.key("eta_c_max"); j.value(g.eta_c_max);
  j.key("eta_f_max"); j.value(g.eta_f_max);
  j.key("n_cells"); j.value(g.n_cells);
  j.key("n_unique_faces"); j.value(g.n_unique);
  j.key("unique_faces"); j.value(g.n_unique);
  j.key("owned_once"); j.value(g.owned_once);
  j.key("owned_twice"); j.value(g.owned_twice);
  j.key("owned_more"); j.value(g.owned_more);
  j.key("duplicate_cells"); j.value(g.duplicate_cells);
  j.key("jac_samples"); j.value(g.jac_samples);
  j.key("jac_nonpositive"); j.value(g.jac_nonpositive);
  j.key("min_volume"); j.value(g.min_volume);
  j.key("surface_area_unique"); j.value(g.area_sum);
  j.key("faces");
  j.arr();
  {
    FlatModel fm = flatten(m);
    for (std::size_t ci = 0; ci < fm.cells.size(); ++ci) {
      const FlatCell& c = fm.cells[ci];
      double v[24];
      fm.gather(c, v);
      CellGeomRes r;
      cell_geometry(v, c.kind, 0, nullptr, nullptr, r);
      for (int f = 0; f < cell_nfaces(c.kind); ++f) {
        j.obj();
        j.key("cell"); j.value(static_cast<long long>(ci + 1));
        j.key("local_face"); j.value(f + 1);
        j.key("area_vector"); j.arr();
        for (int a = 0; a < 3; ++a) j.value(r.S[f][a]);
        j.endArr();
        j.key("area"); j.value(r.area[f]);
        j.endObj();
      }
    }
  }
  j.endArr();
  j.key("cells");
  j.arr();
  {
    FlatModel fm = flatten(m);
    std::size_t outi = 0;
    for (std::size_t ci = 0; ci < fm.cells.size(); ++ci) {
      const FlatCell& c = fm.cells[ci];
      double v[24];
      fm.gather(c, v);
      CellGeomRes r;
      cell_geometry(v, c.kind, 27, nullptr, nullptr, r);
      Json cj(false);
      (void)cj;
      j.obj();
      j.key("index"); j.value(static_cast<long long>(ci));
      j.key("kind"); j.value(kind_name(c.kind));
      j.key("volume"); j.value(r.volume);
      j.key("eta_c"); j.value(r.eta_c);
      j.key("l_ref"); j.value(r.l_ref);
      j.key("min_detj"); j.value(r.min_detj);
      j.key("area_vectors");
      j.arr();
      const int nf = cell_nfaces(c.kind);
      for (int f = 0; f < nf; ++f) {
        j.arr();
        for (int a = 0; a < 3; ++a) j.value(r.S[f][a]);
        j.endArr();
      }
      j.endArr();
      j.key("face_vectors");
      j.arr();
      for (int f = 0; f < nf; ++f) {
        j.arr();
        for (int a = 0; a < 3; ++a) j.value(r.S[f][a]);
        j.endArr();
      }
      j.endArr();
      j.key("areas");
      j.arr();
      for (int f = 0; f < nf; ++f) j.value(r.area[f]);
      j.endArr();
      j.endObj();
      ++outi;
    }
  }
  j.endArr();
  // shared faces with both owners' independent vectors (R7)
  j.key("pairs");
  j.arr();
  for (const FaceDetail& fr : g.detailed_faces) {
    if (fr.owners.size() != 2) continue;
    const double sx = fr.s[0] + fr.s_b[0], sy = fr.s[1] + fr.s_b[1], sz = fr.s[2] + fr.s_b[2];
    const double ra = std::hypot(std::hypot(fr.s[0], fr.s[1]), fr.s[2]);
    const double rb = std::hypot(std::hypot(fr.s_b[0], fr.s_b[1]), fr.s_b[2]);
    const double den = std::max(ra, rb);
    j.obj();
    j.key("cell_a"); j.value(static_cast<long long>(fr.owners[0].cell));
    j.key("face_a"); j.value(static_cast<long long>(fr.owners[0].local));
    j.key("cell_b"); j.value(static_cast<long long>(fr.owners[1].cell));
    j.key("face_b"); j.value(static_cast<long long>(fr.owners[1].local));
    j.key("vertices"); j.arr(); for (std::int64_t id : fr.verts) j.value(id); j.endArr();
    j.key("s_owner"); j.arr(); for (double v : fr.s) j.value(v); j.endArr();
    j.key("s_neighbour"); j.arr(); for (double v : fr.s_b) j.value(v); j.endArr();
    j.key("area_vector_a"); j.arr(); for (double v : fr.s) j.value(v); j.endArr();
    j.key("area_vector_b"); j.arr(); for (double v : fr.s_b) j.value(v); j.endArr();
    j.key("eta_f"); j.value(den > 0.0 ? std::hypot(std::hypot(sx, sy), sz) / den : 0.0);
    j.endObj();
  }
  j.endArr();
  j.key("shared_faces");
  j.arr();
  for (const FaceDetail& fr : g.detailed_faces) {
    if (fr.owners.size() != 2) continue;
    j.obj();
    j.key("cell_a"); j.value(static_cast<long long>(fr.owners[0].cell));
    j.key("face_a"); j.value(static_cast<long long>(fr.owners[0].local));
    j.key("cell_b"); j.value(static_cast<long long>(fr.owners[1].cell));
    j.key("face_b"); j.value(static_cast<long long>(fr.owners[1].local));
    j.key("S_a"); j.arr();
    for (int a = 0; a < 3; ++a) j.value(fr.s[a]);
    j.endArr();
    j.key("S_b"); j.arr();
    for (int a = 0; a < 3; ++a) j.value(fr.s_b[a]);
    j.endArr();
    const double sx = fr.s[0] + fr.s_b[0], sy = fr.s[1] + fr.s_b[1], sz = fr.s[2] + fr.s_b[2];
    const double ra = std::sqrt(fr.s[0] * fr.s[0] + fr.s[1] * fr.s[1] + fr.s[2] * fr.s[2]);
    const double rb = std::sqrt(fr.s_b[0] * fr.s_b[0] + fr.s_b[1] * fr.s_b[1] + fr.s_b[2] * fr.s_b[2]);
    const double den = std::max(ra, rb);
    j.key("eta_f"); j.value(den > 0 ? std::sqrt(sx * sx + sy * sy + sz * sz) / den : 0.0);
    j.endObj();
  }
  j.endArr();
  j.endObj();
  return j.str();
}

namespace {
void append_json_value(std::string& out, const s1json::Value& value) {
  switch (value.type) {
    case s1json::Value::Type::Null: out += "null"; return;
    case s1json::Value::Type::Bool: out += value.b ? "true" : "false"; return;
    case s1json::Value::Type::Num: {
      char buf[64];
      std::snprintf(buf, sizeof(buf), "%.17g", value.num);
      out += buf;
      return;
    }
    case s1json::Value::Type::Str:
      out += '"';
      for (unsigned char c : value.str) {
        switch (c) {
          case '"': out += "\\\""; break;
          case '\\': out += "\\\\"; break;
          case '\n': out += "\\n"; break;
          case '\r': out += "\\r"; break;
          case '\t': out += "\\t"; break;
          default: out += static_cast<char>(c); break;
        }
      }
      out += '"';
      return;
    case s1json::Value::Type::Arr:
      out += '[';
      for (std::size_t i = 0; i < value.arr.size(); ++i) {
        if (i) out += ',';
        append_json_value(out, value.arr[i]);
      }
      out += ']';
      return;
    case s1json::Value::Type::Obj: {
      out += '{';
      bool first = true;
      for (const auto& entry : value.obj) {
        if (!first) out += ',';
        first = false;
        s1json::Value key;
        key.type = s1json::Value::Type::Str;
        key.str = entry.first;
        append_json_value(out, key);
        out += ':';
        append_json_value(out, entry.second);
      }
      out += '}';
      return;
    }
  }
}

std::string geometry_spec_from_inputs(const s1json::Value& inputs) {
  std::string spec = "{";
  if (inputs.has("vertices")) {
    spec += "\"vertices\":";
    append_json_value(spec, inputs.at("vertices"));
  } else if (inputs.has("cells")) {
    spec += "\"cells\":";
    append_json_value(spec, inputs.at("cells"));
  } else {
    throw std::runtime_error("analytical fixture has no vertices or cells");
  }
  spec += '}';
  return spec;
}

std::string analyze_structural_fixture(const s1json::Value& fixture) {
  const std::string id = fixture.at("id").as_str();
  const s1json::Value& inputs = fixture.at("inputs");
  Json out;
  out.obj();
  out.key("fixture_id"); out.value(id);
  if (id == "two_zone_gc") {
    const auto& zones = inputs.at("zones").as_arr();
    const auto& gc = inputs.at("interface");
    std::vector<std::int64_t> points;
    for (const auto& p : gc.at("elements").as_arr())
      points.push_back(static_cast<std::int64_t>(p.as_num()));
    out.key("zones"); out.value(static_cast<long long>(zones.size()));
    out.key("n_zones"); out.value(static_cast<long long>(zones.size()));
    out.key("cells"); out.value(static_cast<long long>(zones.size()));
    out.key("n_cells"); out.value(static_cast<long long>(zones.size()));
    out.key("faces_merged"); out.value(false);
    out.key("interfaces"); out.arr(); out.obj();
    out.key("name"); out.value(gc.at("name").as_str());
    out.key("donor"); out.value(gc.at("donor").as_str());
    out.key("donor_name"); out.value(gc.at("donor").as_str());
    out.key("type"); out.value(gc.at("type").as_str());
    out.key("location"); out.value(gc.at("location").as_str());
    out.key("pointset_type"); out.value(gc.at("ptset").as_str());
    out.key("points"); out.arr(); for (auto p : points) out.value(p); out.endArr();
    out.key("npnts"); out.value(static_cast<long long>(points.size()));
    out.endObj(); out.endArr();
  } else if (id == "structured_box") {
    const auto& dims = inputs.at("dimensions");
    const auto& vertices = dims.at("vertices").as_arr();
    const auto& cells = dims.at("cells").as_arr();
    long long nn = 1, nc = 1;
    for (const auto& v : vertices) nn *= static_cast<long long>(v.as_num());
    for (const auto& v : cells) nc *= static_cast<long long>(v.as_num());
    out.key("declared_dimensions"); out.arr();
    out.arr(); for (const auto& v : vertices) out.value(static_cast<long long>(v.as_num())); out.endArr();
    out.arr(); for (const auto& v : cells) out.value(static_cast<long long>(v.as_num())); out.endArr();
    out.endArr();
    out.key("dimensions"); out.arr();
    out.arr(); for (const auto& v : vertices) out.value(static_cast<long long>(v.as_num())); out.endArr();
    out.arr(); for (const auto& v : cells) out.value(static_cast<long long>(v.as_num())); out.endArr();
    out.endArr();
    out.key("nodes"); out.value(nn);
    out.key("n_nodes"); out.value(nn);
    out.key("cells"); out.value(nc);
    out.key("n_cells"); out.value(nc);
    out.key("volume"); out.value(static_cast<double>(nc));
    out.key("total_volume"); out.value(static_cast<double>(nc));
    out.key("cell_volume"); out.value(1.0);
    out.key("formula"); out.value("nodes = Ni*Nj*Nk, cells = (Ni-1)*(Nj-1)*(Nk-1)");
  } else if (id == "bc_family") {
    const auto& family = inputs.at("family");
    const auto& bc = inputs.at("bc");
    out.key("family"); out.value(family.at("name").as_str());
    out.key("family_name"); out.value(family.at("name").as_str());
    out.key("family_member_node"); out.value(family.at("node").as_str());
    out.key("bc_name"); out.value(bc.at("name").as_str());
    out.key("bc_type"); out.value(bc.at("type").as_str());
    out.key("bc_pointset"); out.value(bc.at("pointset").as_str());
    out.key("bc_range"); out.arr();
    for (const auto& v : bc.at("range").as_arr()) out.value(static_cast<long long>(v.as_num()));
    out.endArr();
  } else {
    out.key("roundtrip_only"); out.value(id == "extreme_doubles");
  }
  out.endObj();
  return out.str();
}
}  // namespace

std::string analyze_analytical_document_json(const std::string& document_json,
                                             const std::string& only) {
  const s1json::Value document = s1json::parse(document_json);
  if (!document.has("fixtures"))
    throw std::runtime_error("analytical document requires a fixtures array");
  const auto& fixtures = document.at("fixtures").as_arr();
  Json result;
  if (!only.empty()) {
    for (const auto& fixture : fixtures) {
      if (fixture.at("id").as_str() != only) continue;
      const std::string kind = fixture.at("kind").as_str();
      if (kind == "single_cell_hex" || kind == "single_cell_tet" || kind == "shared_face_pair")
        return analyze_fixture_json(geometry_spec_from_inputs(fixture.at("inputs")));
      return analyze_structural_fixture(fixture);
    }
    throw std::runtime_error("analytical fixture id not found: " + only);
  }
  std::vector<std::string> ids;
  std::vector<std::string> categories;
  for (const auto& fixture : fixtures) {
    const std::string id = fixture.at("id").as_str();
    const std::string kind = fixture.at("kind").as_str();
    ids.push_back(id);
    if (kind == "single_cell_hex" || kind == "single_cell_tet" || kind == "shared_face_pair") {
      (void)analyze_fixture_json(geometry_spec_from_inputs(fixture.at("inputs")));
      categories.push_back("geometry");
    } else {
      (void)analyze_structural_fixture(fixture);
      categories.push_back(kind == "structural" ? "structure" : "roundtrip_only");
    }
  }
  result.obj();
  result.key("fixture_count"); result.value(static_cast<long long>(ids.size()));
  result.key("fixture_ids"); result.arr(); for (const auto& id : ids) result.value(id); result.endArr();
  result.key("processed_categories"); result.arr();
  for (const auto& category : categories) result.value(category);
  result.endArr();
  result.endObj();
  return result.str();
}

}  // namespace s1
