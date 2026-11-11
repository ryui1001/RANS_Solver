// S3 synthetic Cartesian mesh + S1 unit-cube adapter.
//
// The synthetic bundle is an axis-aligned hex box built as an s1::MeshModel so
// that the S2 read-only mesh view (build_mesh_view) and S1 conventions are
// reused unchanged. Cell volumes are the exact analytic dx*dy*dz. Boundary
// faces are classified from the owner-outward area vector: axes marked periodic
// are paired x-min/x-max etc.; all others are slip walls.
#include "s3_euler.hpp"

#include <cmath>
#include <cstdint>
#include <map>
#include <string>

namespace s3 {
namespace {

std::int64_t node_id(int i, int j, int k, int nx, int ny) {
  return static_cast<std::int64_t>(k) * (nx + 1) * (ny + 1) +
         static_cast<std::int64_t>(j) * (nx + 1) + i + 1;
}

std::int64_t cell_id(int i, int j, int k, int nx, int ny) {
  return static_cast<std::int64_t>(i) + static_cast<std::int64_t>(nx) *
                                           (static_cast<std::int64_t>(j) +
                                            static_cast<std::int64_t>(ny) * k);
}

}  // namespace

MeshBundle make_cartesian_bundle(const CartesianSpec& spec) {
  if (spec.nx < 1 || spec.ny < 1 || spec.nz < 1 ||
      !(spec.lx > 0.0) || !(spec.ly > 0.0) || !(spec.lz > 0.0) ||
      !std::isfinite(spec.lx) || !std::isfinite(spec.ly) ||
      !std::isfinite(spec.lz))
    throw S3Error(S3ErrCode::InvalidMesh, "invalid Cartesian mesh spec");

  const int nx = spec.nx, ny = spec.ny, nz = spec.nz;
  const long long ncell = static_cast<long long>(nx) * ny * nz;
  const long long nnode =
      static_cast<long long>(nx + 1) * (ny + 1) * (nz + 1);
  if (nnode > 2147483647LL)
    throw S3Error(S3ErrCode::InvalidMesh, "synthetic mesh exceeds int32 census");
  const double dx = spec.lx / nx, dy = spec.ly / ny, dz = spec.lz / nz;

  MeshBundle out;
  s1::MeshModel& m = out.mesh;
  m.file = "<cartesian>";
  m.base_name = "cartesian";
  m.cell_dim = 3;
  m.physical_dim = 3;
  m.cgns_version = "synthetic";
  m.zones.resize(1);
  s1::Zone& z = m.zones[0];
  z.name = "Cartesian";
  z.zone_type = "Unstructured";
  z.n_node = nnode;
  z.n_cell = ncell;
  z.n_cell_declared = ncell;
  z.n_elements = ncell;
  z.element_id_max = ncell;
  z.coords.resize(static_cast<std::size_t>(3 * nnode));
  z.coord_names = {"CoordinateX", "CoordinateY", "CoordinateZ"};
  z.coord_datatypes = {"RealDouble", "RealDouble", "RealDouble"};
  for (int k = 0; k <= nz; ++k)
    for (int j = 0; j <= ny; ++j)
      for (int i = 0; i <= nx; ++i) {
        const std::size_t id = static_cast<std::size_t>(node_id(i, j, k, nx, ny) - 1);
        z.coords[id] = dx * i;
        z.coords[static_cast<std::size_t>(nnode) + id] = dy * j;
        z.coords[static_cast<std::size_t>(2 * nnode) + id] = dz * k;
      }

  s1::Section sec;
  sec.name = "Hex";
  sec.kind = s1::Kind::Hex;
  sec.first = 1;
  sec.last = ncell;
  sec.nbndry = 0;
  sec.conn.resize(static_cast<std::size_t>(8 * ncell));
  for (int k = 0; k < nz; ++k)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const long long c = cell_id(i, j, k, nx, ny);
        const std::size_t o = static_cast<std::size_t>(8 * c);
        sec.conn[o + 0] = node_id(i, j, k, nx, ny);
        sec.conn[o + 1] = node_id(i + 1, j, k, nx, ny);
        sec.conn[o + 2] = node_id(i + 1, j + 1, k, nx, ny);
        sec.conn[o + 3] = node_id(i, j + 1, k, nx, ny);
        sec.conn[o + 4] = node_id(i, j, k + 1, nx, ny);
        sec.conn[o + 5] = node_id(i + 1, j, k + 1, nx, ny);
        sec.conn[o + 6] = node_id(i + 1, j + 1, k + 1, nx, ny);
        sec.conn[o + 7] = node_id(i, j + 1, k + 1, nx, ny);
      }
  z.sections.push_back(std::move(sec));

  s2::Diagnostics diag;
  s2::build_mesh_view(m, out.view, diag);
  if (out.view.n_cells != ncell)
    throw S3Error(S3ErrCode::InvalidMesh, "synthetic cell census mismatch");

  const double vol = dx * dy * dz;
  out.geom.volume.assign(static_cast<std::size_t>(ncell), vol);
  out.geom.inv_volume.assign(static_cast<std::size_t>(ncell), 1.0 / vol);
  out.geom.min_volume = vol;

  // Cell centroids are the exact box centres. Face centroids are the exact
  // quad centres: for a parallelepiped cell the distance from the cell centre
  // to a face along its outward unit normal is volume/area, so the face centre
  // is centre + 0.5 * (volume/area) * n. This is exact for every cell in the
  // synthetic bundle and is required by MUSCL2.
  out.geom.centroid.assign(static_cast<std::size_t>(3 * ncell), 0.0);
  for (int k = 0; k < nz; ++k)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const long long c = cell_id(i, j, k, nx, ny);
        out.geom.centroid[static_cast<std::size_t>(3 * c + 0)] =
            (static_cast<double>(i) + 0.5) * dx;
        out.geom.centroid[static_cast<std::size_t>(3 * c + 1)] =
            (static_cast<double>(j) + 0.5) * dy;
        out.geom.centroid[static_cast<std::size_t>(3 * c + 2)] =
            (static_cast<double>(k) + 0.5) * dz;
      }
  out.geom.face_centroid.assign(
      static_cast<std::size_t>(3 * out.view.faces.size()), 0.0);
  for (std::size_t fi = 0; fi < out.view.faces.size(); ++fi) {
    const s2::FaceGeometry& f = out.view.faces[fi];
    const std::size_t c = static_cast<std::size_t>(f.owner);
    const double half_h = 0.5 * out.geom.volume[c] / f.area;
    for (int d = 0; d < 3; ++d)
      out.geom.face_centroid[3 * fi + static_cast<std::size_t>(d)] =
          out.geom.centroid[3 * c + static_cast<std::size_t>(d)] +
          half_h * (f.s[d] / f.area);
  }

  // Boundary classification from the owner-outward area vector.
  std::map<long long, long long> xmin, xmax, ymin, ymax, zmin, zmax;
  out.bc.boundary_kind.clear();
  out.bc.periodic.clear();
  long long boundary_ord = 0;
  for (std::size_t fi = 0; fi < out.view.faces.size(); ++fi) {
    const s2::FaceGeometry& f = out.view.faces[fi];
    if (f.neighbour >= 0) continue;
    int axis = -1;
    for (int d = 0; d < 3; ++d)
      if (std::fabs(f.s[d]) > 0.999 * f.area) axis = d;
    if (axis < 0)
      throw S3Error(S3ErrCode::InvalidMesh,
                    "synthetic boundary face is not axis aligned",
                    "face=" + std::to_string(fi));
    int i, j, k;
    i = static_cast<int>(f.owner % nx);
    const long long rest = f.owner / nx;
    j = static_cast<int>(rest % ny);
    k = static_cast<int>(rest / ny);

    bool periodic = false;
    long long key = 0;
    std::map<long long, long long>* target = nullptr;
    if (axis == 0) {
      periodic = spec.periodic_x;
      key = static_cast<long long>(j) + static_cast<long long>(ny) * k;
      target = f.s[0] < 0.0 ? &xmin : &xmax;
      if (periodic && ((f.s[0] < 0.0 && i != 0) ||
                       (f.s[0] > 0.0 && i != nx - 1)))
        throw S3Error(S3ErrCode::InvalidMesh,
                      "synthetic periodic x face has wrong owner");
    } else if (axis == 1) {
      periodic = spec.periodic_y;
      key = static_cast<long long>(i) + static_cast<long long>(nx) * k;
      target = f.s[1] < 0.0 ? &ymin : &ymax;
      if (periodic && ((f.s[1] < 0.0 && j != 0) ||
                       (f.s[1] > 0.0 && j != ny - 1)))
        throw S3Error(S3ErrCode::InvalidMesh,
                      "synthetic periodic y face has wrong owner");
    } else {
      periodic = spec.periodic_z;
      key = static_cast<long long>(i) + static_cast<long long>(nx) * j;
      target = f.s[2] < 0.0 ? &zmin : &zmax;
      if (periodic && ((f.s[2] < 0.0 && k != 0) ||
                       (f.s[2] > 0.0 && k != nz - 1)))
        throw S3Error(S3ErrCode::InvalidMesh,
                      "synthetic periodic z face has wrong owner");
    }
    if (periodic) {
      if (!target->emplace(key, static_cast<long long>(fi)).second)
        throw S3Error(S3ErrCode::InvalidMesh,
                      "duplicate synthetic periodic face key");
      out.bc.boundary_kind.push_back(BcKind::Periodic);
    } else {
      out.bc.boundary_kind.push_back(BcKind::SlipWall);
    }
    ++boundary_ord;
  }
  if (boundary_ord != out.view.boundary_faces)
    throw S3Error(S3ErrCode::InvalidMesh,
                  "synthetic boundary ordinal count mismatch");

  auto pair = [&](const std::map<long long, long long>& lo,
                  const std::map<long long, long long>& hi, int axis) {
    if (lo.size() != hi.size())
      throw S3Error(S3ErrCode::InvalidMesh,
                    "synthetic periodic face counts differ",
                    "axis=" + std::to_string(axis));
    for (const auto& entry : lo) {
      auto it = hi.find(entry.first);
      if (it == hi.end())
        throw S3Error(S3ErrCode::InvalidMesh,
                      "synthetic periodic face has no partner",
                      "axis=" + std::to_string(axis));
      PeriodicExchange ex;
      ex.face_a = entry.second;
      ex.face_b = it->second;
      ex.cell_a = out.view.faces[static_cast<std::size_t>(ex.face_a)].owner;
      ex.cell_b = out.view.faces[static_cast<std::size_t>(ex.face_b)].owner;
      out.bc.periodic.push_back(ex);
    }
  };
  if (spec.periodic_x) pair(xmin, xmax, 0);
  if (spec.periodic_y) pair(ymin, ymax, 1);
  if (spec.periodic_z) pair(zmin, zmax, 2);
  if (!spec.periodic_x && !spec.periodic_y && !spec.periodic_z) {
    // walls only; nothing to add
  }
  return out;
}

MeshBundle make_unit_cube_bundle(const std::string& path) {
  MeshBundle out;
  s1::read_mesh(path, out.mesh, /*check_finite=*/true);
  s2::Diagnostics diag;
  s2::build_mesh_view(out.mesh, out.view, diag);
  try {
    out.geom = build_cell_geometry(out.mesh, out.view, diag);
  } catch (const S3Error&) {
    throw;
  }
  if (out.view.n_cells != 1 || out.view.boundary_faces != 6 ||
      out.view.interior_faces != 0)
    throw S3Error(S3ErrCode::InvalidMesh,
                  "unit-cube fixture must be one hex cell with six boundary faces",
                  "unit_cube");
  if (std::fabs(out.geom.volume[0] - 1.0) > 1e-12)
    throw S3Error(S3ErrCode::InvalidMesh,
                  "unit-cube cell volume is not 1 m^3", "unit_cube");
  out.bc.boundary_kind.assign(6, BcKind::SlipWall);
  out.bc.periodic.clear();
  for (std::size_t fi = 0; fi < out.view.faces.size(); ++fi) {
    const s2::FaceGeometry& f = out.view.faces[fi];
    int axis = -1;
    for (int d = 0; d < 3; ++d)
      if (std::fabs(f.s[d]) > 0.999 * f.area) axis = d;
    if (axis < 0 || std::fabs(f.area - 1.0) > 1e-12)
      throw S3Error(S3ErrCode::InvalidMesh,
                    "unit-cube boundary face is not a unit box plane",
                    "face=" + std::to_string(fi));
  }
  return out;
}

}  // namespace s3
