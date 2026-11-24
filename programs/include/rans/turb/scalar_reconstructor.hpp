#pragma once
// ============================================================================
// ① 役割 (Role):
//    スカラー 1 成分の面値再構成（1 次風上と一般化 κ-MUSCL + 勾配制限関数）の
//    抽象 API と部品群。面ごとの両側値 phi_L / phi_R をまとめて埋める。
//    面接続は呼び出し側が渡し、mesh は cell_centroid と境界の内側ステンシル探索に使う。
//    二次部品は Dirichlet 登録面の流出側に 3 点二次補外を適用する（1 次部品は適用しない）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::ScalarFaceGeom: 面接続（owner / neighbour / centroid / centroid_nb / active）
//    - class rans::ScalarReconstructor: reconstruct()（全 face 一括）
//    - class rans::FirstOrderScalarReconstructor: 既存 1 次上流流束と厳密等価。
//      内部面 phi_L = q[owner], phi_R = q[neighbour]、
//      BC 登録境界 phi_R = external[fi]、preserve 境界は両側 q[owner]。
//    - class rans::MusclScalarReconstructor:
//      q_{f,L} = q_L + φ_L[(1−κ)(∇q)_L·r_L + (κ/2)(q_R − q_L)]
//      q_{f,R} = q_R + φ_R[(1−κ)(∇q)_R·r_R + (κ/2)(q_L − q_R)]
//      r_L = x_f − x_L、r_R = x_f − x_R、既定 κ = 0（MUSCL2 線形外挿）。
//      BC 境界面は phi_R = external[fi]、preserve 境界面は両側 q[owner]。
//      BC 登録面の phi_L は内側 3 セルの二次補外（セル平均→面上点値）で上書きする。
//      （van Leer / Blazek 一般化 κ-スキーム、立石敦 (2015) §4.1.2）
//    - 配列はすべて faces.size() 長。external / bc_flag は境界面のみ意味を持ち、
//      bc_flag[fi] は BC 登録 = 1 / preserve = 0。内部面・周期面は active で判別する。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch5-second-order-mms.md Task 2
//    - docs/superpowers/specs/2026-11-24-s6-ch5-mms-second-order-design.md 6.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2 (van Leer / Blazek 一般化 κ-スキーム)
// ============================================================================
#include <memory>
#include <span>
#include <vector>

#include "rans/mesh/mesh.hpp"
#include "rans/turb/scalar_slope_limiter.hpp"

namespace rans {

// 面接続は ScalarTransport の自前 faces_（FaceConn と周期面スロット）に対応する。
// mesh.faces を直接読むと周期面の neighbour が -1 になり再構成できないため、
// 呼び出し側が active = 1 の周期面スロットとして渡す。
struct ScalarFaceGeom {
  long long owner = -1;
  long long neighbour = -1;  // 境界面は owner と同値（寄与は active = 0 で消す）
  double centroid[3]{};      // owner 側が見る面中心（r_L = centroid − x_owner）
  // 周期面では face_a / face_b の面中心が異なる。neighbour 側が見る面中心を
  // 別スロットで渡し、r_R = centroid_nb − x_neighbour とする（分岐を面ループへ入れない）。
  // 内面・境界面は centroid と同一値を入れる（呼び出し側の責務）。
  double centroid_nb[3]{};
  double active = 0.0;       // 内面・周期面 = 1、境界面 = 0
};

class ScalarReconstructor {
 public:
  virtual ~ScalarReconstructor() = default;

  // faces / external / bc_flag / phi_L / phi_R は faces.size() 長。
  // q / grad3 はセル値（grad3[3c+k] = ∂q/∂x_k）。長さ不一致は
  // SolverError(ErrCode::CountMismatch)。mesh は cell_centroid 取得にだけ使う。
  // active = 1 の面では q[neighbour] を相手側として再構成し、
  // active = 0 の面では bc_flag で external と q[owner] を切り替える。
  // NOLINTBEGIN(bugprone-easily-swappable-parameters): スパンは役割名で区別する統一 API。
  virtual void reconstruct(const Mesh& mesh, std::span<const ScalarFaceGeom> faces,
                           std::span<const double> q, std::span<const double> grad3,
                           std::span<const double> external, std::span<const double> bc_flag,
                           std::span<double> phi_L, std::span<double> phi_R) const = 0;
  // NOLINTEND(bugprone-easily-swappable-parameters)
};

// 1 次上流流束 F1 = wpos·φ_o + wneg·φ_n と厳密等価な退化形。
// 既存 Gate の 1 次リテラル検証と 2 次系の切り分けに使う製品部品。
class FirstOrderScalarReconstructor final : public ScalarReconstructor {
 public:
  // NOLINTBEGIN(bugprone-easily-swappable-parameters): 基底クラスと同じ統一 API。
  void reconstruct(const Mesh& mesh, std::span<const ScalarFaceGeom> faces,
                   std::span<const double> q, std::span<const double> grad3,
                   std::span<const double> external, std::span<const double> bc_flag,
                   std::span<double> phi_L, std::span<double> phi_R) const override;
  // NOLINTEND(bugprone-easily-swappable-parameters)
};

class MusclScalarReconstructor final : public ScalarReconstructor {
 public:
  explicit MusclScalarReconstructor(std::unique_ptr<ScalarSlopeLimiter> limiter,
                                    double kappa = 0.0);

  double kappa() const { return kappa_; }

  // NOLINTBEGIN(bugprone-easily-swappable-parameters): 基底クラスと同じ統一 API。
  void reconstruct(const Mesh& mesh, std::span<const ScalarFaceGeom> faces,
                   std::span<const double> q, std::span<const double> grad3,
                   std::span<const double> external, std::span<const double> bc_flag,
                   std::span<double> phi_L, std::span<double> phi_R) const override;
  // NOLINTEND(bugprone-easily-swappable-parameters)

 private:
  // Dirichlet 面の二次補外に使う内側 2 セルの添字をメッシュ 1 つにつき 1 回だけ探索する。
  // セットアップ時の選択であり、面ループ内には分岐を置かない。
  void ensure_boundary_cache(const Mesh& mesh, std::span<const ScalarFaceGeom> faces) const;

  std::unique_ptr<ScalarSlopeLimiter> limiter_;
  double kappa_;
  // 制限関数は reconstruct() 冒頭で 1 回だけ呼ぶ（面ループ内では読むだけ）。
  mutable std::vector<double> phi_;
  mutable const Mesh* bnd_mesh_ = nullptr;
  mutable std::size_t bnd_nfaces_ = 0;
  mutable std::vector<long long> bnd_nb1_;
  mutable std::vector<long long> bnd_nb2_;
  mutable std::vector<double> bnd_w_;
};

}  // namespace rans
