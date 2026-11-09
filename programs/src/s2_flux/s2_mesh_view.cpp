// S2 mesh adapter implementation. Face loops and compensated area accumulation
// follow the documented S1 conventions (s1_geom.cpp header, docs/s1_design.md
// §5.2/§6.2). S2 recomputes its own vectors so the S1 implementation and public
// behaviour stay untouched.
#include "s2_mesh_view.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <sstream>
#include <string>

#include "s1_core.hpp"
#include "s1_geom_internal.hpp"

namespace s2 {
namespace {

const int kHexLoops[6][4] = {{0, 4, 7, 3}, {0, 1, 5, 4}, {1, 2, 6, 5},
                             {2, 3, 7, 6}, {0, 3, 2, 1}, {4, 5, 6, 7}};
const int kTetLoops[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};

int cell_nnpe(s1::Kind k) { return k == s1::Kind::Hex ? 8 : 4; }
int face_len(s1::Kind k) { return k == s1::Kind::Hex ? 4 : 3; }
const int* face_loop(s1::Kind k, int f) {
  return k == s1::Kind::Hex ? kHexLoops[f] : kTetLoops[f];
}

struct DD3 {
  s1::DD x, y, z;
};

// S = 1/2 sum_i (p_i - a) x (p_{i+1} - a), a = loop's first point, exactly the
// short-diagonal fan of the documented loop. Compensated accumulation matches
// the S1 kernel (s1_geom.cpp).
void cross_term(DD3& acc, const double* a, const double* p0, const double* p1) {
  const double x0 = p0[0] - a[0], y0 = p0[1] - a[1], z0 = p0[2] - a[2];
  const double x1 = p1[0] - a[0], y1 = p1[1] - a[1], z1 = p1[2] - a[2];
  s1::DD p = s1::DD::two_prod(y0, z1), q = s1::DD::two_prod(z0, y1);
  p += -q.hi; p.lo += -q.lo;
  acc.x += p.hi; acc.x.lo += p.lo;
  p = s1::DD::two_prod(z0, x1); q = s1::DD::two_prod(x0, z1);
  p += -q.hi; p.lo += -q.lo;
  acc.y += p.hi; acc.y.lo += p.lo;
  p = s1::DD::two_prod(x0, y1); q = s1::DD::two_prod(y0, x1);
  p += -q.hi; p.lo += -q.lo;
  acc.z += p.hi; acc.z.lo += p.lo;
}

void loop_area(const double* pts, int n, DD3& S) {
  const double* a = pts;
  S = {};
  for (int i = 1; i + 1 < n; ++i) cross_term(S, a, pts + 3 * i, pts + 3 * (i + 1));
  S.x.hi *= 0.5; S.x.lo *= 0.5;
  S.y.hi *= 0.5; S.y.lo *= 0.5;
  S.z.hi *= 0.5; S.z.lo *= 0.5;
}

[[noreturn]] void fail(Diagnostics& diag, ErrCode code, long long face,
                       const std::string& detail) {
  diag.record(code, -1, face, -1, detail);
  std::ostringstream ctx;
  ctx << "face=" << face;
  throw S2Error(code, detail, ctx.str());
}

// Gather the owner cell's vertices in local order.
void gather_cell(const s1::MeshModel& mesh, const s1::FlatCell& c, double* pts) {
  if (c.zone < 0 || static_cast<std::size_t>(c.zone) >= mesh.zones.size())
    throw S2Error(ErrCode::IndexOutOfRange, "cell zone index out of range");
  const s1::Zone& z = mesh.zones[static_cast<std::size_t>(c.zone)];
  if (c.section < 0 ||
      static_cast<std::size_t>(c.section) >= z.sections.size())
    throw S2Error(ErrCode::IndexOutOfRange, "cell section index out of range");
  const s1::Section& sec = z.sections[static_cast<std::size_t>(c.section)];
  const int nn = cell_nnpe(c.kind);
  const std::size_t nnodes = static_cast<std::size_t>(z.n_node);
  for (int i = 0; i < nn; ++i) {
    const std::int64_t conn =
        sec.conn[static_cast<std::size_t>(c.elem) * nn + i];
    if (conn < 1 || static_cast<std::uint64_t>(conn) > nnodes)
      throw S2Error(ErrCode::IndexOutOfRange, "connectivity index out of range");
    const std::size_t id = static_cast<std::size_t>(conn - 1);
    pts[3 * i] = z.coords[id];
    pts[3 * i + 1] = z.coords[nnodes + id];
    pts[3 * i + 2] = z.coords[2 * nnodes + id];
  }
}

std::int64_t vertex_base(const s1::MeshModel& mesh, std::int32_t zone) {
  std::int64_t base = 0;
  for (std::int32_t z = 0; z < zone; ++z)
    base += mesh.zones[static_cast<std::size_t>(z)].n_node;
  return base;
}

}  // namespace

void build_mesh_view(const s1::MeshModel& mesh, MeshView& out,
                     Diagnostics& diag) {
  s1::LightCensus census;
  try {
    s1::build_light_census(mesh, census);
  } catch (const s1::S1Error& e) {
    diag.record(ErrCode::IndexOutOfRange, -1, -1, -1,
                "S1 census rejected the mesh");
    throw S2Error(ErrCode::IndexOutOfRange, e.what(), "mesh census",
                  e.context);
  }

  out = MeshView{};
  out.n_cells = static_cast<long long>(census.cells.size());
  out.faces.clear();
  out.faces.reserve(census.faces.size());
  diag.cells_checked += out.n_cells;

  for (std::size_t fi = 0; fi < census.faces.size(); ++fi) {
    const s1::FaceRec& fr = census.faces[fi];
    const long long face_index = static_cast<long long>(fi);
    ++diag.faces_checked;

    if (fr.nowners == 0)
      fail(diag, ErrCode::FaceGeometry, face_index, "face has no owner");
    if (fr.nowners > 2)
      fail(diag, ErrCode::NonManifoldFace, face_index,
           "face has more than two owners");
    const s1::FlatCell& c = census.cells[static_cast<std::size_t>(fr.cell[0])];
    const s1::Kind kind = c.kind;
    if (kind != s1::Kind::Hex && kind != s1::Kind::Tet)
      fail(diag, ErrCode::FaceGeometry, face_index,
           "unsupported cell kind for S2 face geometry");

    double pts[8 * 3] = {0.0};
    gather_cell(mesh, c, pts);
    const int fl = face_len(kind);
    const std::int64_t base = vertex_base(mesh, c.zone);
    const s1::Section& sec =
        mesh.zones[static_cast<std::size_t>(c.zone)]
            .sections[static_cast<std::size_t>(c.section)];
    const int nn = cell_nnpe(kind);
    const std::int64_t anchor = fr.verts[0];

    int start = 0;
    const int* loop = face_loop(kind, fr.local[0]);
    for (int i = 0; i < fl; ++i) {
      const std::int64_t conn =
          sec.conn[static_cast<std::size_t>(c.elem) * nn + loop[i]];
      if (base + conn == anchor) {
        start = i;
        break;
      }
    }
    double lpts[8][3] = {{0.0}};
    for (int i = 0; i < fl; ++i) {
      const int lid = loop[(start + i) % fl];
      lpts[i][0] = pts[3 * lid];
      lpts[i][1] = pts[3 * lid + 1];
      lpts[i][2] = pts[3 * lid + 2];
    }
    DD3 S;
    loop_area(lpts[0], fl, S);
    const double s[3] = {S.x.d(), S.y.d(), S.z.d()};
    if (!std::isfinite(s[0]) || !std::isfinite(s[1]) || !std::isfinite(s[2]))
      fail(diag, ErrCode::FaceGeometry, face_index,
           "non-finite owner area vector");
    const double area = std::hypot(std::hypot(s[0], s[1]), s[2]);
    if (!std::isfinite(area) || !(area > 0.0))
      fail(diag, ErrCode::FaceGeometry, face_index,
           "owner area is non-positive or non-finite");

    FaceGeometry fg;
    fg.owner = fr.cell[0];
    fg.neighbour = fr.nowners == 2 ? fr.cell[1] : -1;
    fg.s[0] = s[0];
    fg.s[1] = s[1];
    fg.s[2] = s[2];
    fg.area = area;
    if (fg.owner < 0 ||
        static_cast<std::size_t>(fg.owner) >= static_cast<std::size_t>(out.n_cells))
      fail(diag, ErrCode::IndexOutOfRange, face_index, "owner index out of range");
    if (fg.neighbour >= 0) {
      if (static_cast<std::size_t>(fg.neighbour) >=
          static_cast<std::size_t>(out.n_cells))
        fail(diag, ErrCode::IndexOutOfRange, face_index,
             "neighbour index out of range");
      if (!(fg.owner < fg.neighbour))
        fail(diag, ErrCode::FaceGeometry, face_index,
             "owner is not lower than neighbour");
      ++out.interior_faces;
    } else {
      ++out.boundary_faces;
    }
    out.faces.push_back(fg);
  }
  diag.interior_faces += out.interior_faces;
  diag.boundary_faces += out.boundary_faces;
}

}  // namespace s2
