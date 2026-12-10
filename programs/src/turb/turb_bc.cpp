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

TurbInletFixedBc::TurbInletFixedBc(double value, bool allow_negative) : value_(value) {
  if (!std::isfinite(value) || (!allow_negative && value < 0.0)) {
    throw SolverError(ErrCode::InvalidParameter,
                      "TurbInletFixedBc: value は有限かつ非負でなければならない",
                      std::to_string(value));
  }
}

double TurbInletFixedBc::face_value(double, double) const { return value_; }

TurbWallOmegaBc::TurbWallOmegaBc(double beta1) : beta1_(beta1) {
  if (!std::isfinite(beta1) || !(beta1 > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter,
                      "TurbWallOmegaBc: beta1 は有限かつ正でなければならない",
                      std::to_string(beta1));
  }
}

double TurbWallOmegaBc::face_value(double, double) const {
  throw SolverError(ErrCode::InvalidParameter,
                    "TurbWallOmegaBc: 壁距離 d_wall を渡す 3 引数版を呼ぶ必要がある");
}

double TurbWallOmegaBc::face_value(double, double nu, double d_wall) const {
  if (!std::isfinite(d_wall) || !(d_wall > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter,
                      "TurbWallOmegaBc: d_wall は有限かつ正でなければならない",
                      std::to_string(d_wall));
  }
  return 60.0 * nu / (beta1_ * d_wall * d_wall);
}

TurbWallLogOmegaBc::TurbWallLogOmegaBc(double beta1) : beta1_(beta1) {
  if (!std::isfinite(beta1) || !(beta1 > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter,
                      "TurbWallLogOmegaBc: beta1 は有限かつ正でなければならない",
                      std::to_string(beta1));
  }
}

double TurbWallLogOmegaBc::face_value(double, double) const {
  throw SolverError(ErrCode::InvalidParameter,
                    "TurbWallLogOmegaBc: 壁距離 d_wall を渡す 3 引数版を呼ぶ必要がある");
}

double TurbWallLogOmegaBc::face_value(double, double nu, double d_wall) const {
  if (!std::isfinite(d_wall) || !(d_wall > 0.0) || !std::isfinite(nu) || !(nu > 0.0)) {
    throw SolverError(ErrCode::InvalidParameter,
                      "TurbWallLogOmegaBc: nu と d_wall は有限かつ正でなければならない",
                      std::to_string(d_wall));
  }
  return std::log(60.0 * nu / (beta1_ * d_wall * d_wall));
}

}  // namespace rans
