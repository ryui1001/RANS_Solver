#pragma once
// ============================================================================
// ① 役割 (Role):
//    乱流輸送方程式が解くスカラー 1〜2 本を保持するセル主の場。
//    平均流 5×5 を変更せず独立部品として保持する（分離解 D1）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::TurbField: resize / n_scalars / n_cells / scalar / clip_min / max_chi
//    - 格納: values[s*n_cells + c]（s: スカラー番号、c: セル。s ごとに連続 n_cells 要素）
//    - clip_min: ν̂ = max(ν̂, floor)（クリップ形のみ・D4）
//    - max_chi: χ = max_c(ν̂_c / ν_c)（ν_c > 0）
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 1
//    - openspec/changes/s6-turbulence-2d/design.md D1 / D4
// ============================================================================
#include <cstddef>
#include <span>
#include <vector>

namespace rans {

class TurbField {
 public:
  // n_scalars は 0/1/2 のみ。既存の値は破棄して零埋めする。
  void resize(std::size_t n_cells, int n_scalars);

  int n_scalars() const { return n_scalars_; }
  std::size_t n_cells() const { return n_cells_; }

  // スカラー s の連続 n_cells 要素（values[s*n_cells+c]）を返す。
  std::span<double> scalar(int s);
  std::span<const double> scalar(int s) const;

  void clip_min(int s, double floor);
  double max_chi(std::span<const double> nu) const;

 private:
  void check_scalar(int s) const;

  std::vector<double> values_;
  std::size_t n_cells_ = 0;
  int n_scalars_ = 0;
};

}  // namespace rans
