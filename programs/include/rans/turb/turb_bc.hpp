#pragma once
// ============================================================================
// ① 役割 (Role):
//    乱流スカラー専用の境界条件と patch 名による管理コンテナ。平均流 5 変数の
//    BoundaryCondition とは並設し、スカラー 1 本の境界面外部値だけを供給する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::TurbBc: face_value(interior, nu)。interior = owner セル値、
//      nu = owner セルの分子動粘性係数 ν = μ_mol/ρ。
//    - class rans::TurbBcSet: add(patch_name, bc) / find(patch_name)。
//      未登録 patch は nullptr（呼び出し側で preserve 扱い）。同名再登録は SolverError。
//    - class rans::TurbWallZeroBc: ν̂_ext = 0。
//    - class rans::TurbInletRatioBc: ν̂_ext = ratio·ν（既定 ratio = 3.0）。
//    - class rans::TurbPreserveBc: ν̂_ext = interior。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 3
//    - openspec/changes/s6-turbulence-2d/design.md D1 / D2
// ============================================================================
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#include "rans/core/state.hpp"

namespace rans {

class TurbBc {
 public:
  virtual ~TurbBc() = default;
  virtual double face_value(double interior, double nu) const = 0;
  // 壁距離依存 BC（SST の ω_wall = 60ν/(β_1 d^2) 等）向け拡張。
  // 既定は既存 2 引数版へ委譲するため既存 BC は無変更で動作する。
  virtual double face_value(double interior, double nu, double /*d_wall*/) const {
    return face_value(interior, nu);
  }
};

class TurbBcSet {
 public:
  void add(std::string patch_name, std::unique_ptr<TurbBc> bc);
  const TurbBc* find(std::string_view patch_name) const;

 private:
  struct Entry {
    std::string name;
    std::unique_ptr<TurbBc> bc;
  };
  std::vector<Entry> entries_;
};

class TurbWallZeroBc final : public TurbBc {
 public:
  double face_value(double interior, double nu) const override;
};

class TurbInletRatioBc final : public TurbBc {
 public:
  explicit TurbInletRatioBc(double ratio = 3.0);
  double face_value(double interior, double nu) const override;

 private:
  double ratio_;
};

class TurbPreserveBc final : public TurbBc {
 public:
  double face_value(double interior, double nu) const override;
};

// 固定 Dirichlet 値 BC（SST の遠方・入口 k_inf / ω_inf / ln(ω_inf) 向け）。
class TurbInletFixedBc final : public TurbBc {
 public:
  using TurbBc::face_value;
  explicit TurbInletFixedBc(double value, bool allow_negative = false);
  double face_value(double interior, double nu) const override;

 private:
  double value_;
};

// Menter (1994) SST 壁面 ω 境界条件: ω_wall = 60 ν / (β_1 d_1^2)（temp1sst.tex Eq.(36)）。
class TurbWallOmegaBc final : public TurbBc {
 public:
  explicit TurbWallOmegaBc(double beta1 = 0.075);
  double face_value(double interior, double nu) const override;
  double face_value(double interior, double nu, double d_wall) const override;

 private:
  double beta1_;
};

// Bassi et al. (2005) SST ln(ω) 変換用の壁面境界条件: ω̃_wall = ln(60 ν / (β_1 d_1^2))。
class TurbWallLogOmegaBc final : public TurbBc {
 public:
  explicit TurbWallLogOmegaBc(double beta1 = 0.075);
  double face_value(double interior, double nu) const override;
  double face_value(double interior, double nu, double d_wall) const override;

 private:
  double beta1_;
};

}  // namespace rans
