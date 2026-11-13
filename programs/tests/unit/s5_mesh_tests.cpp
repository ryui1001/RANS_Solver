// S5 mesh-build tests: periodic pairing, box volume/axis-aligned normals,
// Blasius flat-plate wall classification (I-12) and uniform node sequences.
#include <array>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "s5_kernel.hpp"
#include "s5_navier.hpp"

#define CHECK(cond) ::s5test::check((cond), #cond, __FILE__, __LINE__)
#define CHECK_NEAR(a, b, rel) \
  ::s5test::check_near((a), (b), (rel), #a " ~ " #b, __FILE__, __LINE__)
#define CHECK_EQ(a, b) ::s5test::check((a) == (b), #a " == " #b, __FILE__, __LINE__)

namespace s5test {

int failures = 0;

void check(bool ok, const char* expr, const char* file, int line) {
  if (!ok) {
    ++failures;
    std::printf("FAIL %s:%d: %s\n", file, line, expr);
  }
}

void check_near(double a, double b, double rel, const char* expr,
                const char* file, int line) {
  const double scale = std::fmax(std::fabs(a), std::fabs(b));
  const double err = std::fabs(a - b);
  const bool ok = (scale == 0.0) ? (err == 0.0) : (err <= rel * scale);
  if (!ok) {
    ++failures;
    std::printf("FAIL %s:%d: %s (a=%.17g b=%.17g err=%.3g rel=%.3g)\n", file,
                line, expr, a, b, err, rel);
  }
}

std::array<s5::BcType, 6> all_sides(s5::BcType t) {
  std::array<s5::BcType, 6> s{};
  s.fill(t);
  return s;
}

std::array<int, 6> no_wall() {
  std::array<int, 6> w{};
  w.fill(-1);
  return w;
}

bool is_periodic_face(const s5::Mesh& m, long long fi) {
  return m.bc[static_cast<std::size_t>(fi)] == s5::BcType::Periodic;
}

// Every periodic boundary face appears in exactly one pair, with matching
// areas, opposite normals and distinct (except single-cell) partner cells.
void test_fully_periodic_pairing() {
  const std::array<s5::BcType, 6> sides =
      all_sides(s5::BcType::Periodic);
  const s5::BoxSpec spec = s5::uniform_box(3, 4, 2, 1.0, 1.0, 1.0, sides);
  const s5::Mesh m = s5::make_box_mesh(spec);

  CHECK_EQ(m.n_cells, 24LL);
  CHECK_EQ(m.boundary_faces, 52LL);
  CHECK_EQ((long long)m.periodic.size(), 26LL);
  CHECK_EQ((long long)m.periodic_partner.size(),
           (long long)m.faces.size());

  std::vector<int> used(m.faces.size(), 0);
  int pairs_x = 0;
  int pairs_y = 0;
  int pairs_z = 0;

  for (const s5::PeriodicPair& pp : m.periodic) {
    CHECK(pp.face_a >= 0 && pp.face_b >= 0);
    CHECK(static_cast<std::size_t>(pp.face_a) < m.faces.size());
    CHECK(static_cast<std::size_t>(pp.face_b) < m.faces.size());
    ++used[static_cast<std::size_t>(pp.face_a)];
    ++used[static_cast<std::size_t>(pp.face_b)];

    const s2::FaceGeometry& A =
        m.faces[static_cast<std::size_t>(pp.face_a)];
    const s2::FaceGeometry& B =
        m.faces[static_cast<std::size_t>(pp.face_b)];
    CHECK(A.neighbour < 0);
    CHECK(B.neighbour < 0);
    CHECK_EQ(pp.cell_a, A.owner);
    CHECK_EQ(pp.cell_b, B.owner);
    CHECK(pp.cell_a != pp.cell_b);  // more than one cell in every direction
    CHECK(std::fabs(A.area - B.area) <=
          1e-12 * std::fmax(1.0, A.area));
    for (int d = 0; d < 3; ++d)
      CHECK(std::fabs(A.s[d] + B.s[d]) <= 1e-12 * std::fmax(1.0, A.area));
    CHECK_EQ(m.periodic_partner[static_cast<std::size_t>(pp.face_a)],
             pp.cell_b);
    CHECK_EQ(m.periodic_partner[static_cast<std::size_t>(pp.face_b)],
             pp.cell_a);

    const double ax = std::fabs(A.s[0]) / A.area;
    const double ay = std::fabs(A.s[1]) / A.area;
    const double az = std::fabs(A.s[2]) / A.area;
    if (ax > 0.5) ++pairs_x;
    else if (ay > 0.5) ++pairs_y;
    else if (az > 0.5) ++pairs_z;
    else CHECK(false);
  }

  for (std::size_t fi = 0; fi < m.faces.size(); ++fi) {
    if (is_periodic_face(m, static_cast<long long>(fi)))
      CHECK_EQ(used[fi], 1);
    else
      CHECK_EQ(used[fi], 0);
  }
  CHECK_EQ(pairs_x, 8);
  CHECK_EQ(pairs_y, 6);
  CHECK_EQ(pairs_z, 12);
}

// Volume accounting and axis-aligned owner-outward face normals.
void test_box_volume_and_normals() {
  const std::array<s5::BcType, 6> sides = all_sides(s5::BcType::SlipWall);
  const s5::BoxSpec spec =
      s5::uniform_box(4, 5, 3, 2.0, 1.5, 0.75, sides, no_wall());
  const s5::Mesh m = s5::make_box_mesh(spec);

  CHECK_EQ(m.n_cells, 60LL);
  double volume_sum = 0.0;
  for (double v : m.volume) {
    CHECK(v > 0.0);
    volume_sum += v;
  }
  CHECK_NEAR(volume_sum, 2.0 * 1.5 * 0.75, 1e-14);

  const double expected_cell =
      (2.0 / 4.0) * (1.5 / 5.0) * (0.75 / 3.0);
  for (double v : m.volume) CHECK_NEAR(v, expected_cell, 1e-14);

  for (std::size_t fi = 0; fi < m.faces.size(); ++fi) {
    const s2::FaceGeometry& f = m.faces[fi];
    CHECK(f.area > 0.0);
    const double n[3] = {f.s[0] / f.area, f.s[1] / f.area,
                         f.s[2] / f.area};
    int axis = -1;
    int non_axis = 0;
    for (int d = 0; d < 3; ++d) {
      if (std::fabs(n[d]) > 0.5) {
        axis = d;
        ++non_axis;
      } else {
        CHECK(std::fabs(n[d]) == 0.0);
      }
    }
    CHECK_EQ(non_axis, 1);
    CHECK(axis >= 0);
    if (axis >= 0)
      CHECK(std::fabs(std::fabs(n[axis]) - 1.0) <= 1e-14);
  }
}

// Flat plate topology: x=0 is a grid line, plate is adiabatic no-slip, upstream
// bottom is slip, and inflow/outflow/farfield/z-periodic tags are exact.
void test_flat_plate_topology() {
  s5::FlatPlateSpec spec;
  spec.nx = 64;
  spec.ny = 48;
  spec.nz = 1;
  spec.eta.resize(static_cast<std::size_t>(spec.ny + 1));
  for (int j = 0; j <= spec.ny; ++j)
    spec.eta[static_cast<std::size_t>(j)] =
        50.0 * static_cast<double>(j) / static_cast<double>(spec.ny);
  spec.eta[0] = 0.0;

  const s5::Mesh m = s5::make_flat_plate_mesh(spec);
  CHECK_EQ(m.n_cells, 64LL * 48LL);
  CHECK_EQ(m.interior_faces, 6032LL);
  CHECK_EQ(m.boundary_faces, 6368LL);
  CHECK_EQ((long long)m.walls.size(), 1LL);
  CHECK_EQ(m.walls[0].name, std::string("plate"));
  CHECK(!m.walls[0].isothermal);
  CHECK(!m.walls[0].moving);

  long long x0_faces = 0;
  long long plate_faces = 0;
  long long upstream_slip = 0;
  long long inflow = 0;
  long long outflow = 0;
  long long farfield = 0;
  long long periodic_faces = 0;

  for (std::size_t fi = 0; fi < m.faces.size(); ++fi) {
    const s2::FaceGeometry& f = m.faces[fi];
    const double nx = f.s[0] / f.area;
    const double ny = f.s[1] / f.area;
    const double nz = f.s[2] / f.area;
    const double fx = m.face_centroid[3 * fi + 0];
    const double fy = m.face_centroid[3 * fi + 1];

    // x=0 must be a grid line: x-normal face centroids on that plane.
    if (std::fabs(nx) > 0.5 && std::fabs(fx) <= 1e-14) ++x0_faces;

    switch (m.bc[fi]) {
      case s5::BcType::NoSlipWall:
        CHECK_EQ(m.wall_index[fi], 0);
        CHECK(f.s[1] < 0.0);              // bottom wall
        CHECK(std::fabs(fy) <= 1e-14);    // y=0
        CHECK(fx >= 0.0);                 // plate x>=0
        ++plate_faces;
        break;
      case s5::BcType::SlipWall:
        CHECK(f.s[1] < 0.0);              // upstream bottom symmetry
        CHECK(fx < 0.0);
        ++upstream_slip;
        break;
      case s5::BcType::SubsonicInflow:
        CHECK(f.s[0] < 0.0);
        ++inflow;
        break;
      case s5::BcType::SubsonicOutflow:
        CHECK(f.s[0] > 0.0);
        ++outflow;
        break;
      case s5::BcType::Farfield:
        CHECK(f.s[1] > 0.0);
        ++farfield;
        break;
      case s5::BcType::Periodic:
        CHECK(std::fabs(nz) > 0.5);
        ++periodic_faces;
        break;
      case s5::BcType::Interior:
        break;
    }
  }

  CHECK_EQ(x0_faces, 48LL);
  CHECK_EQ(plate_faces, 51LL);
  CHECK(plate_faces > 0);
  CHECK_EQ(upstream_slip, 13LL);
  CHECK_EQ(inflow, 48LL);
  CHECK_EQ(outflow, 48LL);
  CHECK_EQ(farfield, 64LL);
  CHECK_EQ(periodic_faces, 6144LL);
  CHECK_EQ((long long)m.periodic.size(), 3072LL);
  for (const s5::PeriodicPair& pp : m.periodic) {
    CHECK_EQ(pp.cell_a, pp.cell_b);  // one z cell: self-pair
    CHECK_EQ(pp.face_a >= 0, true);
    CHECK_EQ(pp.face_b >= 0, true);
    const s2::FaceGeometry& A =
        m.faces[static_cast<std::size_t>(pp.face_a)];
    const s2::FaceGeometry& B =
        m.faces[static_cast<std::size_t>(pp.face_b)];
    CHECK(std::fabs(A.s[2] + B.s[2]) <= 1e-12 * std::fmax(1.0, A.area));
  }
}

// uniform_box node counts and strictly increasing node sequences.
void test_uniform_box_nodes() {
  const std::array<s5::BcType, 6> sides = all_sides(s5::BcType::SlipWall);
  const s5::BoxSpec spec =
      s5::uniform_box(5, 4, 3, 1.0, 2.0, 3.0, sides);
  CHECK_EQ(spec.nx, 5);
  CHECK_EQ(spec.ny, 4);
  CHECK_EQ(spec.nz, 3);
  CHECK_EQ((int)spec.x.size(), 6);
  CHECK_EQ((int)spec.y.size(), 5);
  CHECK_EQ((int)spec.z.size(), 4);

  auto check_nodes = [](const std::vector<double>& n) {
    CHECK(n[0] == 0.0);
    for (std::size_t i = 1; i < n.size(); ++i)
      CHECK(n[i] > n[i - 1]);
  };
  check_nodes(spec.x);
  check_nodes(spec.y);
  check_nodes(spec.z);
  CHECK(spec.x.back() == 1.0);
  CHECK(spec.y.back() == 2.0);
  CHECK(spec.z.back() == 3.0);
  CHECK_NEAR(spec.x[1] - spec.x[0], 1.0 / 5.0, 1e-15);
  CHECK_NEAR(spec.y[1] - spec.y[0], 2.0 / 4.0, 1e-15);
  CHECK_NEAR(spec.z[1] - spec.z[0], 3.0 / 3.0, 1e-15);
}

}  // namespace s5test

int main() {
  s5test::test_fully_periodic_pairing();
  s5test::test_box_volume_and_normals();
  s5test::test_flat_plate_topology();
  s5test::test_uniform_box_nodes();

  if (s5test::failures == 0) {
    std::printf("ALL PASS s5_mesh_tests\n");
    return 0;
  }
  std::printf("%d FAILURE(S) s5_mesh_tests\n", s5test::failures);
  return 1;
}
