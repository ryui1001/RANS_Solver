#pragma once

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

#include "s5_navier.hpp"

namespace s5::detail {

struct BlasiusWallMetrics {
  std::vector<double> cf;
  double tau_mean = 0.0;
};

inline BlasiusWallMetrics blasius_wall_metrics(
    const Mesh& mesh, const std::vector<WallMeasure>& wall_measures,
    const std::vector<double>& x_samples, double q_ref) {
  std::vector<std::pair<double, double>> tau;
  double tau_sum = 0.0;
  for (const WallMeasure& wm : wall_measures) {
    if (wm.face < 0 || static_cast<std::size_t>(wm.face) >= mesh.bc.size()) {
      throw S5Error(ErrCode::InvalidMesh,
                    "wall measure face index is outside mesh boundary array",
                    "blasius_wall_metrics");
    }
    const std::size_t fi = static_cast<std::size_t>(wm.face);
    if (mesh.bc[fi] != BcType::NoSlipWall) continue;
    if (mesh.face_centroid.size() < 3 ||
        fi > (mesh.face_centroid.size() - 3) / 3) {
      throw S5Error(ErrCode::InvalidMesh,
                    "face centroid array is too short for wall measure face",
                    "blasius_wall_metrics");
    }
    const double xf = mesh.face_centroid[3 * fi + 0];
    const double yf = mesh.face_centroid[3 * fi + 1];
    if (std::fabs(yf) > 1e-12 || xf < 0.0) continue;
    tau.emplace_back(xf, wm.tau_t);
    tau_sum += wm.tau_t;
  }
  std::sort(tau.begin(), tau.end(),
            [](const auto& a, const auto& b) { return a.first < b.first; });

  auto tau_at = [&](double x) {
    if (tau.empty()) return 0.0;
    if (x <= tau.front().first) return tau.front().second;
    if (x >= tau.back().first) return tau.back().second;
    for (std::size_t i = 1; i < tau.size(); ++i) {
      if (x <= tau[i].first) {
        const double x0 = tau[i - 1].first;
        const double x1 = tau[i].first;
        const double h = x1 - x0;
        if (!(h > 0.0)) return tau[i].second;
        const double w = (x - x0) / h;
        return (1.0 - w) * tau[i - 1].second + w * tau[i].second;
      }
    }
    return tau.back().second;
  };

  BlasiusWallMetrics result;
  result.cf.reserve(x_samples.size());
  for (double x : x_samples) result.cf.push_back(tau_at(x) / q_ref);
  result.tau_mean = tau.empty() ? 0.0 : tau_sum / static_cast<double>(tau.size());
  return result;
}

}  // namespace s5::detail
