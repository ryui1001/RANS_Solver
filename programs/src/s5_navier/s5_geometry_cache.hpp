#pragma once

#include <array>

// Internal geometry-only data cached for the lifetime of an S5 operator.
namespace s5::detail {

struct LeastSquaresGeometryCache {
  std::array<double, 9> pseudoinverse{};
  int rank = 0;
};

struct WallReconstructionCache {
  double d1 = 0.0;
  double d2 = 0.0;
  double d3 = 0.0;
  double g2_h1 = 0.0;
  double g2_h2 = 0.0;
  double g2_a00 = 0.0;
  double g2_a01 = 0.0;
  double g2_a10 = 0.0;
  double g2_a11 = 0.0;
  double g2_determinant = 0.0;
  double g3_matrix[3][3] = {};
  double g3_determinant = 0.0;
  bool g3_widths_valid = false;
};

struct WallFaceGeometryCache {
  long long second_cell = -1;
  long long third_cell = -1;
  WallReconstructionCache reconstruction;
};

WallReconstructionCache make_wall_reconstruction_cache(double d1, double d2,
                                                        double d3);

double wall_derivative(const WallReconstructionCache& geometry, double phi_w,
                       double phi1, double phi2, bool has_second);

double wall_derivative_avg(const WallReconstructionCache& geometry, double phi_w,
                           double phi1, double phi2, double phi3);

}  // namespace s5::detail
