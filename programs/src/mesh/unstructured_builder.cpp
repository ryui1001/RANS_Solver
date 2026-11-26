// ============================================================================
// ① 役割 (Role):
//   UnstructuredMeshBuilder の実装。面センサス(整列頂点集合ハッシュ)、倍々精度
//   補償幾何(DD)、内面先行の faces 構築、patch 割当、Mesh::validate()。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//   - DD(2 倍精度和 TwoSum / FMA 積 TwoProd)、loop_area(S_f = 1/2 Σ (p_i-p_0)×(p_{i+1}-p_0))
//     dot_dd(S_f, p_{f0}-p_{cell,0}) を faces で和 -> V = /3
//   - 面キー = 整列頂点集合のハッシュ(hash_verts)。同一キー・同一集合で 3 件目なら非多様体
//   - 面幾何は owner(最初に見つけたセル)のループ回転系で計算(census の順序依存を排除)
// ③ 対応する設計書セクション (Design Reference):
//   - docs/architecture_design.md §6.1, §7.1
//   - cgns_reader.cpp 旧 `:34-125`(DD・ハッシュ)と `:299-441`(census・patch)の抽出元
// ============================================================================
#include "rans/mesh/unstructured_builder.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "rans/core/state.hpp"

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
    const std::size_t o0 = 3 * static_cast<std::size_t>(i);
    const std::size_t o1 = 3 * static_cast<std::size_t>(i + 1);
    const double* p0 = pts + o0;
    const double* p1 = pts + o1;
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

constexpr int kHexLoops[6][4] = {{0, 4, 7, 3}, {0, 1, 5, 4}, {1, 2, 6, 5},
                                 {2, 3, 7, 6}, {0, 3, 2, 1}, {4, 5, 6, 7}};
constexpr int kTetLoops[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};

std::uint64_t hash_verts(const long long* v, int n) {
  std::uint64_t h = 0x243f6a8885a308d3ull;
  for (int i = 0; i < n; ++i) {
    std::uint64_t x = h ^ (static_cast<std::uint64_t>(v[i]) + 0x9e3779b97f4a7c15ull);
    x += 0x9e3779b97f4a7c15ull;
    x = (x ^ (x >> 30u)) * 0xbf58476d1ce4e5b9ull;
    x = (x ^ (x >> 27u)) * 0x94d049bb133111ebull;
    h = x ^ (x >> 31u);
  }
  return h;
}

}  // namespace

int nodes_per_element(CellKind kind) {
  return (kind == CellKind::Hex) ? 8 : 4;
}

UnstructuredMeshBuilder::UnstructuredMeshBuilder(std::string origin)
    : origin_(std::move(origin)) {}

void UnstructuredMeshBuilder::add_node(double x, double y, double z) {
  if (built_) throw SolverError(ErrCode::InvalidMesh, "builder already used", origin_);
  if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z)) {
    throw SolverError(ErrCode::NonFiniteState, "non-finite node coordinate", origin_);
  }
  coords_.insert(coords_.end(), {x, y, z});
}

UnstructuredMeshBuilder::FaceCandidate& UnstructuredMeshBuilder::find_or_insert_face(
    const FaceCandidate& proto) {
  for (std::size_t idx : face_buckets_[proto.key]) {
    if (cands_[idx].n_v == proto.n_v && cands_[idx].sorted_v == proto.sorted_v) return cands_[idx];
  }
  face_buckets_[proto.key].push_back(cands_.size());
  cands_.push_back(proto);
  return cands_.back();
}

void UnstructuredMeshBuilder::add_cell(CellKind kind, const long long* nodes) {
  if (built_) throw SolverError(ErrCode::InvalidMesh, "builder already used", origin_);
  const int npe = nodes_per_element(kind);
  const long long n_node = static_cast<long long>(coords_.size() / 3);
  double pts[8][3], cc[3] = {0.0, 0.0, 0.0};
  for (int i = 0; i < npe; ++i) {
    const long long id = nodes[i];
    if (id < 0 || id >= n_node) {
      throw SolverError(ErrCode::InvalidMesh, "cell node id out of range", origin_);
    }
    for (int d = 0; d < 3; ++d) {
      pts[i][d] = coords_[3 * static_cast<std::size_t>(id) + static_cast<std::size_t>(d)];
      cc[d] += pts[i][d] / npe;
    }
  }
  const int nf = (kind == CellKind::Hex) ? 6 : 4;
  const int fl = (kind == CellKind::Hex) ? 4 : 3;
  DD vol_acc;
  const long long ci = n_cells_;
  double max_area = 0.0;
  for (int f = 0; f < nf; ++f) {
    const int* loop = (kind == CellKind::Hex) ? kHexLoops[f] : kTetLoops[f];
    std::array<long long, 4> sv{-1, -1, -1, -1};
    for (int i = 0; i < fl; ++i) sv[static_cast<std::size_t>(i)] = nodes[loop[i]];
    std::sort(sv.begin(), sv.begin() + fl);
    const std::uint64_t key = hash_verts(sv.data(), fl);
    int start = 0;
    for (int i = 0; i < fl; ++i) if (nodes[loop[i]] == sv[0]) { start = i; break; }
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
    double fradius = 0.0;  // 面内の最遠頂点距離(面の実寸)
    for (int i = 0; i < fl; ++i) {
      const double rv[3] = {fpts[i][0] - fc[0], fpts[i][1] - fc[1], fpts[i][2] - fc[2]};
      fradius = std::max(fradius, std::sqrt(rv[0] * rv[0] + rv[1] * rv[1] + rv[2] * rv[2]));
    }

    FaceCandidate proto;
    proto.key = key;
    proto.sorted_v = sv;
    proto.n_v = fl;
    proto.owner = ci;
    for (int d = 0; d < 3; ++d) {
      proto.area_vec[d] = (d == 0) ? sx : (d == 1 ? sy : sz);
      proto.centroid[d] = fc[d];
    }
    proto.area = farea;
    proto.radius = fradius;
    FaceCandidate& cand = find_or_insert_face(proto);
    if (cand.owner != ci) {
      if (cand.neighbour >= 0) {
        throw SolverError(ErrCode::InvalidMesh, "non-manifold face", origin_);
      }
      cand.neighbour = ci;
    }
  }
  const double vol = vol_acc.d() / 3.0;
  if (!std::isfinite(vol) || !(vol > 0.0)) {
    throw SolverError(ErrCode::InvalidMesh, "non-positive cell volume", origin_);
  }
  ++n_cells_;
  cell_centroid_.insert(cell_centroid_.end(), {cc[0], cc[1], cc[2]});
  cell_volume_.push_back(vol);
  cell_inv_volume_.push_back(1.0 / vol);
  cell_h_.push_back((max_area > 0.0) ? (3.0 * vol / max_area) : 0.0);
}

void UnstructuredMeshBuilder::add_patch_face(const std::string& patch_name,
                                             const long long* nodes, int n) {
  if (built_) throw SolverError(ErrCode::InvalidMesh, "builder already used", origin_);
  if (n != 3 && n != 4) {
    throw SolverError(ErrCode::InvalidMesh, "boundary face needs 3 or 4 nodes", patch_name);
  }
  PatchDecl decl;
  decl.name = patch_name;
  decl.n_v = n;
  for (int i = 0; i < 4; ++i) decl.sorted[i] = (i < n) ? nodes[i] : -1;
  std::sort(decl.sorted.begin(), decl.sorted.begin() + n);
  patch_decls_.push_back(std::move(decl));
}

Mesh UnstructuredMeshBuilder::build() {
  if (built_) throw SolverError(ErrCode::InvalidMesh, "builder already used", origin_);
  built_ = true;
  if (n_cells_ == 0) {
    throw SolverError(ErrCode::InvalidMesh, "mesh contains no volume cells", origin_);
  }

  Mesh mesh;
  mesh.n_cells = n_cells_;
  mesh.cell_volume = std::move(cell_volume_);
  mesh.cell_inv_volume = std::move(cell_inv_volume_);
  mesh.cell_centroid = std::move(cell_centroid_);
  mesh.cell_h = std::move(cell_h_);

  auto make_geom = [&](const FaceCandidate& fcnd) -> FaceGeom {
    FaceGeom fg;
    fg.owner = fcnd.owner;
    fg.neighbour = fcnd.neighbour;
    fg.area = fcnd.area;
    fg.face_radius = fcnd.radius;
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

  // faces は内面を先に並べる(mesh.hpp の並び規約)。境界面は作成順、key で patch から引ける。
  for (const FaceCandidate& fcnd : cands_) if (fcnd.neighbour >= 0) mesh.faces.push_back(make_geom(fcnd));
  mesh.n_interior_faces = static_cast<long long>(mesh.faces.size());

  std::unordered_map<std::uint64_t, std::vector<long long>> bnd_lookup;
  std::vector<const FaceCandidate*> bnd_cands;
  for (const FaceCandidate& fcnd : cands_) {
    if (fcnd.neighbour < 0) {
      const long long fid = static_cast<long long>(mesh.faces.size());
      mesh.faces.push_back(make_geom(fcnd));
      bnd_lookup[fcnd.key].push_back(fid);
      bnd_cands.push_back(&fcnd);
    }
  }
  mesh.n_boundary_faces = static_cast<long long>(mesh.faces.size()) - mesh.n_interior_faces;

  std::unordered_map<std::string, std::size_t> pmap;
  for (const PatchDecl& decl : patch_decls_) {
    const std::uint64_t key = hash_verts(decl.sorted.data(), decl.n_v);
    long long hit = -1;
    for (long long fid : bnd_lookup[key]) {
      const FaceCandidate& fc = *bnd_cands[static_cast<std::size_t>(fid - mesh.n_interior_faces)];
      if (fc.n_v == decl.n_v && fc.sorted_v == decl.sorted) { hit = fid; break; }
    }
    if (hit < 0) {
      throw SolverError(ErrCode::InvalidBc, "boundary face declaration matches no boundary face",
                        origin_ + " / patch=" + decl.name);
    }
    auto it = pmap.find(decl.name);
    if (it == pmap.end()) {
      it = pmap.emplace(decl.name, mesh.patches.size()).first;
      mesh.patches.push_back(BoundaryPatch{decl.name, {}});
    }
    mesh.patches[it->second].face_ids.push_back(hit);
  }

  if (mesh.patches.empty() && !default_patch_.empty()) {
    BoundaryPatch def{default_patch_, {}};
    for (long long fi = mesh.n_interior_faces; fi < static_cast<long long>(mesh.faces.size()); ++fi)
      def.face_ids.push_back(fi);
    mesh.patches.push_back(std::move(def));
  }

  // 非構造ビルダの真実をここで明示する（設計 §7.1。Box/FlatPlate 側は既定 true を維持）。
  mesh.structured = false;
  mesh.validate();
  return mesh;
}

}  // namespace rans
