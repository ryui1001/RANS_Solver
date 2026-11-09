// S2 mesh-view integration tests on S1-generated CGNS fixtures.
// Usage: s2_mesh_view_tests <hex_pair.cgns> <tet_pair.cgns> <unit_cube.cgns>
#include <cmath>
#include <cstdio>
#include <string>

#include "s1_mesh.hpp"
#include "s2_mesh_view.hpp"
#include "s2_test_util.hpp"

using namespace s2;

namespace {

struct Expect {
  long long cells = 0;
  long long faces = 0;
  long long interior = 0;
  long long boundary = 0;
};

void check_one(const char* path, const Expect& e) {
  s1::MeshModel mesh;
  s1::read_mesh(path, mesh, /*check_finite=*/false);
  MeshView view;
  Diagnostics diag;
  build_mesh_view(mesh, view, diag);
  CHECK(diag.ok());
  CHECK_EQ(view.n_cells, e.cells);
  CHECK_EQ((long long)view.faces.size(), e.faces);
  CHECK_EQ(view.interior_faces, e.interior);
  CHECK_EQ(view.boundary_faces, e.boundary);

  double sum_s[3] = {0.0, 0.0, 0.0};
  double sum_area = 0.0;
  long long interior_seen = 0;
  for (const FaceGeometry& f : view.faces) {
    CHECK(f.area > 0.0);
    CHECK(std::isfinite(f.area));
    CHECK_EQ(f.area, std::hypot(std::hypot(f.s[0], f.s[1]), f.s[2]));
    if (f.neighbour >= 0) {
      CHECK(f.owner < f.neighbour);
      ++interior_seen;
    } else {
      CHECK_EQ(f.neighbour, (long long)-1);
      sum_s[0] += f.s[0];
      sum_s[1] += f.s[1];
      sum_s[2] += f.s[2];
      sum_area += f.area;
    }
  }
  CHECK_EQ(interior_seen, e.interior);
  const double closure = std::hypot(std::hypot(sum_s[0], sum_s[1]), sum_s[2]);
  CHECK(sum_area > 0.0);
  CHECK(closure <= 1e-12 * sum_area);

  // Independent S1 census cross-check: same cell and face ownership counts.
  s1::GeometryOut geo;
  s1::analyze_geometry(mesh, geo, /*strict=*/true, /*per_cell=*/false,
                       /*jac_samples=*/0, /*face_metrics=*/true,
                       /*face_detail=*/true);
  CHECK_EQ(geo.n_cells, e.cells);
  CHECK_EQ(geo.owned_once, e.boundary);
  CHECK_EQ(geo.owned_twice, e.interior);
  CHECK_EQ(geo.owned_more, (long long)0);
  CHECK_EQ((long long)geo.detailed_faces.size(), (long long)view.faces.size());
  double view_area_sum = 0.0;
  for (std::size_t i = 0; i < view.faces.size() && i < geo.detailed_faces.size();
       ++i) {
    const FaceGeometry& vf = view.faces[i];
    const s1::FaceDetail& sd = geo.detailed_faces[i];
    CHECK_EQ(sd.s[0], vf.s[0]);
    CHECK_EQ(sd.s[1], vf.s[1]);
    CHECK_EQ(sd.s[2], vf.s[2]);
    view_area_sum += vf.area;
  }
  CHECK_NEAR(view_area_sum, geo.area_sum, 1e-12);
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 4) {
    std::printf("usage: %s hex_pair.cgns tet_pair.cgns unit_cube.cgns\n",
                argv[0]);
    return 2;
  }
  check_one(argv[1], Expect{2, 11, 1, 10});
  check_one(argv[2], Expect{2, 7, 1, 6});
  check_one(argv[3], Expect{1, 6, 0, 6});
  s2test::summary("s2_mesh_view_tests");
  return s2test::failures == 0 ? 0 : 1;
}
