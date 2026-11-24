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

}  // namespace rans
