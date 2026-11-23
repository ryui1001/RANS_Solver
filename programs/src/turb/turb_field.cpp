// ============================================================================
// ① 役割 (Role):
//    セル主スカラー場 TurbField の実装。零埋め確保、スカラー別スパン、
//    下限クリップ（D4）と異常値検知用の χ = max(ν̂/ν) を提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - TurbField::resize(): values[s*n_cells+c] = 0
//    - TurbField::scalar(): values + s*n_cells から n_cells 要素のスパン
//    - TurbField::clip_min(): ν̂ = max(ν̂, floor)
//    - TurbField::max_chi(): χ = max_c(ν̂_c/ν_c)、ν_c > 0
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 1
//    - openspec/changes/s6-turbulence-2d/design.md D1 / D4
// ============================================================================
#include "rans/turb/turb_field.hpp"

#include <algorithm>
#include <limits>
#include <string>

#include "rans/core/state.hpp"

namespace rans {

void TurbField::check_scalar(int s) const {
  if (s < 0 || s >= n_scalars_) {
    throw SolverError(ErrCode::InvalidParameter,
                      "TurbField: スカラー番号が範囲外", std::to_string(s));
  }
}

void TurbField::resize(std::size_t n_cells, int n_scalars) {
  if (n_scalars < 0 || n_scalars > 2) {
    throw SolverError(ErrCode::InvalidParameter,
                      "TurbField::resize: n_scalars は 0/1/2 のみ対応",
                      std::to_string(n_scalars));
  }
  n_cells_ = n_cells;
  n_scalars_ = n_scalars;
  values_.assign(n_cells * static_cast<std::size_t>(n_scalars), 0.0);
}

std::span<double> TurbField::scalar(int s) {
  check_scalar(s);
  if (values_.empty()) return {};
  return {values_.data() + static_cast<std::size_t>(s) * n_cells_, n_cells_};
}

std::span<const double> TurbField::scalar(int s) const {
  check_scalar(s);
  if (values_.empty()) return {};
  return {values_.data() + static_cast<std::size_t>(s) * n_cells_, n_cells_};
}

// スカラー番号と下限値は役割が異なり、計画書 Task 1 固定の署名を維持する。
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
void TurbField::clip_min(int s, double floor) {
  check_scalar(s);
  const std::size_t offset = static_cast<std::size_t>(s) * n_cells_;
  for (std::size_t c = 0; c < n_cells_; ++c) {
    double& value = values_[offset + c];
    value = std::max(value, floor);
  }
}

double TurbField::max_chi(std::span<const double> nu) const {
  if (nu.size() != n_cells_) {
    throw SolverError(ErrCode::CountMismatch, "TurbField::max_chi: nu のセル数が不一致");
  }
  if (n_cells_ == 0 || n_scalars_ == 0) return 0.0;
  if (std::any_of(nu.begin(), nu.end(), [](double value) { return !(value > 0.0); })) {
    throw SolverError(ErrCode::InvalidParameter,
                      "TurbField::max_chi: nu は全セルで正でなければならない");
  }
  double worst = std::numeric_limits<double>::lowest();
  // ν̂ はスカラー 0。スカラー 1 は k/ω 用で χ には使わない。
  for (std::size_t c = 0; c < n_cells_; ++c) {
    worst = std::max(worst, values_[c] / nu[c]);
  }
  return worst;
}

}  // namespace rans
