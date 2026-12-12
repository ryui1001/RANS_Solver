// ============================================================================
// ① 役割 (Role):
//    全セルから最近接壁面フェイスまでの距離場 (WallDistanceField) の計算インターフェースを提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::WallDistanceField / rans::compute_wall_distance()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3.2, docs/roadmap.md §S6
// ============================================================================
#pragma once
// ============================================================================
// ① 役割 (Role):
//    rans::Mesh のセル中心から最近傍壁面までの距離場(A1 壁距離)を 1 種類の定義で
//    全乱流モデルへ供給する部品。壁パッチを持たないセルは「未定義」として区別する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::WallDistanceSpec  (wall_patch_names, n_candidate_faces)
//    - struct rans::WallDistanceField (distance[], defined[], n_undefined, at(), check_all_defined())
//    - class  rans::WallDistance      (compute(mesh): 初回 1 回だけ計算しキャッシュ再利用)
//    - rans::kWallDistanceUndefined = -1.0  (未定義マーカー。物理的にあり得ない負値)
//    距離: 最近傍壁面 f の内法線 m = -n_f を取り
//      h = (x_c - x_f).m, q = a U^2 + b U V + c V^2, U = (x_c - x_f).t1, V = (x_c - x_f).t2
//      h - q > 0(前面)の面: d(c) = max( h - q, L - R_f ) / h - q <= 0(背面)の面: 候補から除外
//      U = (x_c - x_f).t1, V = (x_c - x_f).t2, L = sqrt(U^2 + V^2), R_f = 面実寸(face_radius)
//      a,b,c は f の周囲壁面中心から最小二乗で決める偶数次曲面フィット
//        z = a u^2 + b u v + c v^2 (観測できない方向は係数を落として解く)
//        法線が 45 度以上変わる面 = 直墙角の相手側壁・折り返し面は stencil から除外する
//        (混ぜると角の近傍で数 % の誤差になる。除外すれば角の両側が平面として厳密解)
//      L - R_f の下限は面の実寸より横へ接平面を伸ばさないための拘束で、前面(t-q>0)の
//      面だけに適用する。背面の面は従来どおり候補から落とす(同じ位置に法線反向の面が
//      並ぶノズル板格子で、板裏の値が表へ漏れて min が壊れたため)。面直上では
//      L <= R_f で従来式そのまま。面の延長線上の遠方で d → 0 になるのを防ぎ
//      (SA 破壊項 ∝ 1/d²・SST F1 が遠方で暴れる)壁端の外では面端までの距離に近づく。
//    → 平面壁では a=b=c=0 となり d = 平面への垂直距離(機械精度)。
//      曲率のある壁では接平面距離に曲面の深さを補正(多面体近似格子では近似面への距離)。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §2, §6.1
//    - openspec/changes/s6-turbulence-2d/specs/turbulence-closure/spec.md
//      (壁距離は単一の定義で全モデルに供給される / 未定義セルの扱い)
//    - programs/tests/criteria/turbulence_2d.toml [thresholds.wall_distance]
//      (第 2 回承認済み 2026-11-21: 格子自身の境界面への厳密距離 / max_err_vs_mesh_wall_over_cell_width = 0.25)
// ============================================================================
#include <string>
#include <string_view>
#include <vector>

#include "rans/core/state.hpp"  // ErrCode / SolverError(未定義セル・未知 patch 名の例外)
#include "rans/mesh/mesh.hpp"

namespace rans {

// 未定義セルの距離値。壁距離は定義上正値なので、負値は物理的に成立しない。
// 乱流源項へ渡ると y+ や壁項が有限値として成立せず、無言で 0 や無限大が流入しない。
inline constexpr double kWallDistanceUndefined = -1.0;

struct WallDistanceSpec {
  // 壁として扱う patch 名。1 つ以上を呼び出し側が明示する(BoundarySet 側に
  // 壁判定 API が無いための取決め)。空なら全セルが未定義になる(エラーにしない)。
  std::vector<std::string> wall_patch_names;
  // セルごとに評価する最近傍壁面の数。1 以上。境界近傍で複数候補を比較するため既定 4。
  int n_candidate_faces = 4;
};

struct WallDistanceField {
  long long n_cells = 0;
  std::vector<double> distance;         // size n_cells。未定義セルは kWallDistanceUndefined
  std::vector<unsigned char> defined;   // size n_cells。1 = 定義済み
  long long n_undefined = 0;            // 未定義セル数(壁パッチなし / 正値が取れない)
  double d_min = 0.0;                   // 定義済みセルの最小・最大(両方 0 は未定義のみ)
  double d_max = 0.0;
  long long n_wall_faces = 0;              // 壁として登録された境界面数
  long long n_curvature_fit_fallback = 0;  // 曲面フィットを平面仮定へ落とした壁面の数
  double curv_rms = 0.0;                   // 壁面の |a+c| の二乗平均平方根(平面壁では 0、
                                           // 曲率半径 R の円筒壁では約 1/(2R))

  bool all_defined() const { return n_undefined == 0; }
  bool is_defined(long long cell) const;
  // 未定義セルを要求されたら例外。呼び出し側が未定義を許すときは is_defined() で分岐する。
  double at(long long cell) const;
  // 1 つでも未定義があれば例外(乱流閉包の組立前に使う)。context はエラー文に添える。
  void check_all_defined(std::string_view context = "") const;
  // 定義済み距離がすべて (0, inf) であることを検証(Gate 用。壊れた値の流出を防ぐ)。
  void check_finite_positive(std::string_view context = "") const;
};

class WallDistance {
 public:
  explicit WallDistance(WallDistanceSpec spec = {});

  // 初回呼び出し時に 1 度だけ計算し、mesh ポインタ / n_cells / patch 顔ぶれ / spec が
  // 変わるまで結果を再利用する(再計算タイミングの固定 = task 2.4)。
  const WallDistanceField& compute(const Mesh& mesh);
  const WallDistanceField& field() const { return field_; }
  long long compute_calls() const { return compute_calls_; }
  void reset() { cache_key_.clear(); }

 private:
  WallDistanceSpec spec_;
  WallDistanceField field_;
  std::string cache_key_;  // mesh ポインタ・n_cells・patch 名・候補数の文字列
  long long compute_calls_ = 0;
};

}  // namespace rans
