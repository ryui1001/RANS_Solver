// S5 structured orthogonal mesh builders (boxes and the Blasius flat plate).
// All cells are axis-aligned boxes; face area vectors are exact. No S1-S4 file
// is modified. Periodic sides are paired in matching (j,k)/(i,k)/(i,j) order.
#include "s5_navier.hpp"

#include <algorithm>
#include <cmath>

namespace s5 {
namespace {

struct NodeIndex {
  int nx, ny;
  long long node(int i, int j, int k) const {
    return static_cast<long long>(k) * (nx + 1) * (ny + 1) +
           static_cast<long long>(j) * (nx + 1) + i;
  }
  long long cell(int i, int j, int k) const {
    return static_cast<long long>(i) +
           static_cast<long long>(nx) *
               (static_cast<long long>(j) + static_cast<long long>(ny) * k);
  }
};

void require(bool ok, ErrCode code, const std::string& msg,
             const std::string& ctx = "") {
  if (!ok) throw S5Error(code, msg, ctx);
}

void check_nodes(const std::vector<double>& n, const char* axis) {
  require(n.size() >= 2, ErrCode::InvalidMesh, std::string(axis) + " nodes too short");
  for (std::size_t i = 0; i < n.size(); ++i) {
    require(std::isfinite(n[i]), ErrCode::InvalidMesh,
            std::string(axis) + " node is not finite",
            "index=" + std::to_string(i));
    if (i > 0)
      require(n[i] > n[i - 1], ErrCode::InvalidMesh,
              std::string(axis) + " nodes must be strictly increasing",
              "index=" + std::to_string(i));
  }
}

Mesh finish_box(const std::vector<double>& x, const std::vector<double>& y,
                const std::vector<double>& z, int nx, int ny, int nz,
                const std::array<BcType, 6>& side,
                const std::array<int, 6>& wall) {
  check_nodes(x, "x");
  check_nodes(y, "y");
  check_nodes(z, "z");
  require(static_cast<int>(x.size()) == nx + 1, ErrCode::CountMismatch,
          "x node count does not match nx");
  require(static_cast<int>(y.size()) == ny + 1, ErrCode::CountMismatch,
          "y node count does not match ny");
  require(static_cast<int>(z.size()) == nz + 1, ErrCode::CountMismatch,
          "z node count does not match nz");
  require(nx >= 1 && ny >= 1 && nz >= 1, ErrCode::InvalidMesh,
          "grid sizes must be positive");

  Mesh m;
  const long long nc = static_cast<long long>(nx) * ny * nz;
  m.n_cells = nc;
  m.volume.assign(static_cast<std::size_t>(nc), 0.0);
  m.inv_volume.assign(static_cast<std::size_t>(nc), 0.0);
  m.centroid.assign(static_cast<std::size_t>(3 * nc), 0.0);
  m.h.assign(static_cast<std::size_t>(nc), 0.0);
  NodeIndex id{nx, ny};
  for (int k = 0; k < nz; ++k)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const double dx = x[i + 1] - x[i];
        const double dy = y[j + 1] - y[j];
        const double dz = z[k + 1] - z[k];
        const long long c = id.cell(i, j, k);
        m.volume[static_cast<std::size_t>(c)] = dx * dy * dz;
        m.inv_volume[static_cast<std::size_t>(c)] = 1.0 / (dx * dy * dz);
        m.h[static_cast<std::size_t>(c)] = std::min(dx, std::min(dy, dz));
        const std::size_t c3 = static_cast<std::size_t>(3 * c);
        m.centroid[c3 + 0] = 0.5 * (x[i] + x[i + 1]);
        m.centroid[c3 + 1] = 0.5 * (y[j] + y[j + 1]);
        m.centroid[c3 + 2] = 0.5 * (z[k] + z[k + 1]);
      }

  auto add_face = [&](long long owner, long long neighbour, double sx,
                      double sy, double sz, double fx, double fy, double fz,
                      BcType t, int wall_id) {
    s2::FaceGeometry f;
    f.owner = owner;
    f.neighbour = neighbour;
    f.s[0] = sx;
    f.s[1] = sy;
    f.s[2] = sz;
    f.area = std::sqrt(sx * sx + sy * sy + sz * sz);
    require(std::isfinite(f.area) && f.area > 0.0, ErrCode::InvalidMesh,
            "non-positive face area");
    m.faces.push_back(f);
    m.bc.push_back(t);
    m.wall_index.push_back(wall_id);
    m.face_centroid.push_back(fx);
    m.face_centroid.push_back(fy);
    m.face_centroid.push_back(fz);
    if (neighbour >= 0)
      ++m.interior_faces;
    else
      ++m.boundary_faces;
  };

  // x-normal faces (owner-outward +x unless x-min boundary).
  for (int k = 0; k < nz; ++k)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i <= nx; ++i) {
        const double area = (y[j + 1] - y[j]) * (z[k + 1] - z[k]);
        const double fx = x[i];
        const double fy = 0.5 * (y[j] + y[j + 1]);
        const double fz = 0.5 * (z[k] + z[k + 1]);
        if (i == 0) {
          add_face(id.cell(0, j, k), -1, -area, 0.0, 0.0, fx, fy, fz,
                   side[0], wall[0]);
        } else if (i == nx) {
          add_face(id.cell(nx - 1, j, k), -1, area, 0.0, 0.0, fx, fy, fz,
                   side[1], wall[1]);
        } else {
          add_face(id.cell(i - 1, j, k), id.cell(i, j, k), area, 0.0, 0.0, fx,
                   fy, fz, BcType::Interior, -1);
        }
      }
  // y-normal faces.
  for (int k = 0; k < nz; ++k)
    for (int j = 0; j <= ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const double area = (x[i + 1] - x[i]) * (z[k + 1] - z[k]);
        const double fx = 0.5 * (x[i] + x[i + 1]);
        const double fy = y[j];
        const double fz = 0.5 * (z[k] + z[k + 1]);
        if (j == 0) {
          add_face(id.cell(i, 0, k), -1, 0.0, -area, 0.0, fx, fy, fz,
                   side[2], wall[2]);
        } else if (j == ny) {
          add_face(id.cell(i, ny - 1, k), -1, 0.0, area, 0.0, fx, fy, fz,
                   side[3], wall[3]);
        } else {
          add_face(id.cell(i, j - 1, k), id.cell(i, j, k), 0.0, area, 0.0, fx,
                   fy, fz, BcType::Interior, -1);
        }
      }
  // z-normal faces.
  for (int k = 0; k <= nz; ++k)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const double area = (x[i + 1] - x[i]) * (y[j + 1] - y[j]);
        const double fx = 0.5 * (x[i] + x[i + 1]);
        const double fy = 0.5 * (y[j] + y[j + 1]);
        const double fz = z[k];
        if (k == 0) {
          add_face(id.cell(i, j, 0), -1, 0.0, 0.0, -area, fx, fy, fz,
                   side[4], wall[4]);
        } else if (k == nz) {
          add_face(id.cell(i, j, nz - 1), -1, 0.0, 0.0, area, fx, fy, fz,
                   side[5], wall[5]);
        } else {
          add_face(id.cell(i, j, k - 1), id.cell(i, j, k), 0.0, 0.0, area, fx,
                   fy, fz, BcType::Interior, -1);
        }
      }

  m.periodic_partner.assign(m.faces.size(), -1);
  // Pair periodic sides. The face ordering on opposing sides is (j,k)/(i,k)/
  // (i,j) in the same nesting, so equal indices pair one-to-one.
  auto pair_sides = [&](int lo, int hi, BcType lo_side, BcType hi_side) {
    if (lo_side != BcType::Periodic && hi_side != BcType::Periodic) return;
    require(lo_side == BcType::Periodic && hi_side == BcType::Periodic,
            ErrCode::UnsupportedBc,
            "periodic sides must come in opposing pairs");
  };
  pair_sides(0, 1, side[0], side[1]);
  pair_sides(2, 3, side[2], side[3]);
  pair_sides(4, 5, side[4], side[5]);

  auto collect = [&](BcType type, std::vector<long long>& out) {
    for (std::size_t fi = 0; fi < m.faces.size(); ++fi)
      if (m.bc[fi] == type) out.push_back(static_cast<long long>(fi));
  };
  (void)collect;
  std::vector<long long> p0, p1, p2, p3, p4, p5;
  // A side tagged Periodic is one of the six box sides; all periodic sides of
  // one direction are paired. There can only be one face per side per (j,k).
  // Reconstruct per-direction lists by geometry sign instead of tags.
  for (std::size_t fi = 0; fi < m.faces.size(); ++fi) {
    if (m.bc[fi] != BcType::Periodic) continue;
    const s2::FaceGeometry& f = m.faces[fi];
    const double nx0 = f.s[0] / f.area;
    const double ny0 = f.s[1] / f.area;
    const double nz0 = f.s[2] / f.area;
    if (std::fabs(nx0) > 0.5) (nx0 < 0 ? p0 : p1).push_back(fi);
    else if (std::fabs(ny0) > 0.5) (ny0 < 0 ? p2 : p3).push_back(fi);
    else (nz0 < 0 ? p4 : p5).push_back(fi);
  }
  auto pair = [&](const std::vector<long long>& a,
                  const std::vector<long long>& b) {
    require(a.size() == b.size(), ErrCode::CountMismatch,
            "periodic side face counts differ");
    for (std::size_t q = 0; q < a.size(); ++q) {
      const long long fa = a[q];
      const long long fb = b[q];
      const s2::FaceGeometry& A = m.faces[static_cast<std::size_t>(fa)];
      const s2::FaceGeometry& B = m.faces[static_cast<std::size_t>(fb)];
      require(A.neighbour < 0 && B.neighbour < 0, ErrCode::InvalidMesh,
              "periodic face is not a boundary face");
      require(std::fabs(A.area - B.area) <= 1e-12 * std::fmax(1.0, A.area),
              ErrCode::InvalidMesh, "periodic pair areas differ");
      for (int d = 0; d < 3; ++d)
        require(std::fabs(A.s[d] + B.s[d]) <= 1e-12 * std::fmax(1.0, A.area),
                ErrCode::InvalidMesh, "periodic pair normals are not opposite");
      PeriodicPair pp;
      pp.face_a = fa;
      pp.face_b = fb;
      pp.cell_a = A.owner;
      pp.cell_b = B.owner;
      m.periodic.push_back(pp);
      m.periodic_partner[static_cast<std::size_t>(fa)] = pp.cell_b;
      m.periodic_partner[static_cast<std::size_t>(fb)] = pp.cell_a;
    }
  };
  pair(p0, p1);
  pair(p2, p3);
  pair(p4, p5);
  return m;
}

}  // namespace

const char* err_name(ErrCode c) {
  switch (c) {
    case ErrCode::InvalidGas: return "InvalidGas";
    case ErrCode::InvalidParameter: return "InvalidParameter";
    case ErrCode::InvalidMesh: return "InvalidMesh";
    case ErrCode::CountMismatch: return "CountMismatch";
    case ErrCode::UnsupportedBc: return "UnsupportedBc";
    case ErrCode::NonFiniteState: return "NonFiniteState";
    case ErrCode::NonPositiveState: return "NonPositiveState";
    case ErrCode::StepAbort: return "StepAbort";
    case ErrCode::InvalidCase: return "InvalidCase";
  }
  return "Unknown";
}

const char* bc_name(BcType t) {
  switch (t) {
    case BcType::Interior: return "interior";
    case BcType::Periodic: return "periodic";
    case BcType::NoSlipWall: return "no_slip_wall";
    case BcType::SlipWall: return "slip_wall";
    case BcType::SubsonicInflow: return "subsonic_inflow";
    case BcType::SubsonicOutflow: return "subsonic_outflow";
    case BcType::Farfield: return "farfield";
  }
  return "unknown";
}

void Gas::validate(const std::string& where) const {
  auto bad = [&](const char* what) {
    throw S5Error(ErrCode::InvalidGas, std::string("invalid gas ") + what,
                  where);
  };
  if (!std::isfinite(gamma) || !(gamma > 1.0)) bad("gamma");
  if (!std::isfinite(R) || !(R > 0.0)) bad("R");
  if (!std::isfinite(mu) || mu < 0.0) bad("mu");
  if (!std::isfinite(Pr) || !(Pr > 0.0)) bad("Pr");
  if (!std::isfinite(kappa) || kappa < 0.0) bad("kappa");
}

Mesh make_box_mesh(const BoxSpec& spec) {
  return finish_box(spec.x, spec.y, spec.z, spec.nx, spec.ny, spec.nz,
                    spec.side, spec.wall);
}

BoxSpec uniform_box(int nx, int ny, int nz, double lx, double ly, double lz,
                    const std::array<BcType, 6>& side,
                    const std::array<int, 6>& wall) {
  BoxSpec b;
  b.nx = nx;
  b.ny = ny;
  b.nz = nz;
  auto lin = [](int n, double l) {
    std::vector<double> v(static_cast<std::size_t>(n + 1));
    for (int i = 0; i <= n; ++i) v[static_cast<std::size_t>(i)] = l * i / n;
    return v;
  };
  b.x = lin(nx, lx);
  b.y = lin(ny, ly);
  b.z = lin(nz, lz);
  b.side = side;
  b.wall = wall;
  return b;
}

Mesh make_flat_plate_mesh(const FlatPlateSpec& spec) {
  require(spec.nx >= 4 && spec.ny >= 2 && spec.nz >= 1, ErrCode::InvalidMesh,
          "flat plate grid too small");
  require(spec.L > 0.0 && spec.U > 0.0 && spec.nu > 0.0, ErrCode::InvalidParameter,
          "flat plate L/U/nu must be positive");
  require(static_cast<int>(spec.eta.size()) == spec.ny + 1,
          ErrCode::CountMismatch, "eta node count does not match ny");
  require(std::fabs(spec.eta[0]) <= 1e-14, ErrCode::InvalidParameter,
          "eta[0] must be zero");
  const double scale = std::sqrt(2.0 * spec.nu * spec.L / spec.U);
  // x=0 must be a grid line. The upstream part stays uniform with the historic
  // dx = L/(nx - n_up); the downstream part can be geometrically clustered
  // toward the leading edge (x_cluster = beta > 0), keeping the cell count and
  // x=L. r = 1 + beta/n_down -> 1 as nx grows, so the refinement family stays
  // consistent.  x_cluster = 0 reproduces the uniform NASA reference grid.
  const int n_up = static_cast<int>(std::ceil(0.2 * spec.nx));
  const int n_down = spec.nx - n_up;
  const double dx = spec.L / static_cast<double>(n_down);
  std::vector<double> x(static_cast<std::size_t>(spec.nx + 1));
  for (int i = 0; i <= n_up; ++i)
    x[static_cast<std::size_t>(i)] = dx * (i - n_up);
  if (spec.x_cluster > 0.0) {
    const double r = 1.0 + spec.x_cluster / static_cast<double>(n_down);
    const double denom = std::pow(r, n_down) - 1.0;
    for (int i = 0; i <= n_down; ++i) {
      const double t = (std::pow(r, i) - 1.0) / denom;
      x[static_cast<std::size_t>(n_up + i)] = spec.L * t;
    }
  } else {
    for (int i = 0; i <= n_down; ++i)
      x[static_cast<std::size_t>(n_up + i)] = spec.L * static_cast<double>(i) / n_down;
  }
  std::vector<double> y(static_cast<std::size_t>(spec.ny + 1));
  for (int j = 0; j <= spec.ny; ++j) y[static_cast<std::size_t>(j)] = spec.eta[j] * scale;
  std::vector<double> z{0.0, 1.0};  // one cell, unit thickness, periodic
  // The bottom side is built by make_box_mesh only as a single tag, so build
  // the box with slip walls and then retag the plate faces.
  std::array<BcType, 6> side{BcType::SubsonicInflow, BcType::SubsonicOutflow,
                             BcType::SlipWall, BcType::Farfield,
                             BcType::Periodic, BcType::Periodic};
  std::array<int, 6> wall{-1, -1, -1, -1, -1, -1};
  Mesh m = finish_box(x, y, z, spec.nx, spec.ny, spec.nz, side, wall);
  WallGroup plate;
  plate.name = "plate";
  plate.isothermal = false;
  plate.moving = false;
  m.walls.push_back(plate);
  for (std::size_t fi = 0; fi < m.faces.size(); ++fi) {
    const s2::FaceGeometry& f = m.faces[fi];
    if (f.neighbour >= 0) continue;
    if (m.bc[fi] != BcType::SlipWall) continue;
    const double ny0 = f.s[1] / f.area;
    if (ny0 < -0.5) {  // bottom face
      const double xf = m.face_centroid[3 * fi + 0];
      if (xf >= 0.0) {
        m.bc[fi] = BcType::NoSlipWall;
        m.wall_index[fi] = 0;
      }
    }
  }
  return m;
}

}  // namespace s5
