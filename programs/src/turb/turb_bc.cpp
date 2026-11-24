// ============================================================================
// ① 役割 (Role):
//    turb_bc.hpp で宣言した乱流スカラー専用 BC と patch 管理コンテナの実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - TurbBcSet::add(): 空名・null・同名再登録は ErrCode::InvalidBc で拒否。
//    - TurbBcSet::find(): 登録済み patch は BC へのポインタ、未登録は nullptr。
//    - TurbWallZeroBc::face_value = 0、TurbInletRatioBc::face_value = ratio·ν、
//      TurbPreserveBc::face_value = interior。
//    - TurbInletRatioBc 構築時は ratio が有限かつ >0 でなければ SolverError。
//      NaN を通すと ν̂_ext を経て場全体が汚染されるため。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 3
//    - openspec/changes/s6-turbulence-2d/design.md D1 / D2
// ============================================================================
#include "rans/turb/turb_bc.hpp"

#include <cmath>
#include <string>
#include <utility>

namespace rans {

void TurbBcSet::add(std::string patch_name, std::unique_ptr<TurbBc> bc) {
  if (patch_name.empty()) {
    throw SolverError(ErrCode::InvalidBc, "乱流 BC の patch 名が空");
  }
  if (!bc) {
    throw SolverError(ErrCode::InvalidBc, "乱流 BC が null", patch_name);
  }
  for (const Entry& e : entries_) {
    if (e.name == patch_name) {
      throw SolverError(ErrCode::InvalidBc, "乱流 BC の同名再登録", patch_name);
    }
  }
  entries_.push_back(Entry{std::move(patch_name), std::move(bc)});
}

const TurbBc* TurbBcSet::find(std::string_view patch_name) const {
  for (const Entry& e : entries_) {
    if (e.name == patch_name) return e.bc.get();
  }
  return nullptr;
}

double TurbWallZeroBc::face_value(double, double) const { return 0.0; }

TurbInletRatioBc::TurbInletRatioBc(double ratio) : ratio_(ratio) {
  // NaN や負・0 の比を入れると ν̂_ext = ratio·ν が不正値になり場全体へ伝播する。
  if (!std::isfinite(ratio) || !(ratio > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter,
                      "TurbInletRatioBc: ratio は有限かつ正でなければならない",
                      std::to_string(ratio));
  }
}

double TurbInletRatioBc::face_value(double, double nu) const { return ratio_ * nu; }

double TurbPreserveBc::face_value(double interior, double) const { return interior; }

}  // namespace rans
