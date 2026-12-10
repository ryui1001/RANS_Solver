#pragma once
// ============================================================================
// ① 役割 (Role):
//    セル中心の 3D 速度・温度勾配（∇u, ∇v, ∇w, ∇T）を 1 箇所にキャッシュし、
//    粘性流束・乱流閉包・乱流スカラー輸送間で重複計算せずに共有するバンク。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::GradientBank: update() で (∇u, ∇v, ∇w, ∇T) を一括計算・保持
//    - vorticity_magnitude_3d(gu, gv, gw): 3D 渦度大きさ
//      Ω = sqrt((∂w/∂y − ∂v/∂z)² + (∂u/∂z − ∂w/∂x)² + (∂v/∂x − ∂u/∂y)²)
//    - strain_invariant_3d(gu, gv, gw): 3D 圧縮性ひずみ不変量
//      2 S_ij S_ij − (2/3)(∇·u)²
// ③ 対応する設計書セクション (Design Reference):
//    - docs/redesign_traceability.md W2-01, W2-02
// ============================================================================
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

#include "rans/core/state.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/mesh.hpp"

namespace rans {

// 3D 渦度大きさ Ω = |∇ × u|。2D 場（w=0, ∂_z=0）では |∂v/∂x − ∂u/∂y| に厳密帰着。
inline double vorticity_magnitude_3d(const double gu[3], const double gv[3],
                                     const double gw[3]) {
  const double wx = gw[1] - gv[2];
  const double wy = gu[2] - gw[0];
  const double wz = gv[0] - gu[1];
  return std::sqrt(wx * wx + wy * wy + wz * wz);
}

// 3D 圧縮性ひずみ生成不変量 2 S_ij S_ij − (2/3)(∇·u)²。
// 2D 場（w=0, ∂_z=0）では 2(u_x² + v_y²) + (u_y + v_x)² − (2/3)(u_x + v_y)² に一致。
inline double strain_invariant_3d(const double gu[3], const double gv[3],
                                  const double gw[3]) {
  const double div_u = gu[0] + gv[1] + gw[2];
  const double s_xy = gu[1] + gv[0];
  const double s_xz = gu[2] + gw[0];
  const double s_yz = gv[2] + gw[1];
  const double two_s2 =
      2.0 * (gu[0] * gu[0] + gv[1] * gv[1] + gw[2] * gw[2]) +
      s_xy * s_xy + s_xz * s_xz + s_yz * s_yz;
  return two_s2 - (2.0 / 3.0) * div_u * div_u;
}

class GradientBank {
 public:
  void update(const GradientEvaluator& evaluator, const Mesh& mesh,
              std::span<const Primitive> prim);

  long long n_cells() const { return n_cells_; }
  bool empty() const { return n_cells_ <= 0; }

  std::span<const double> grad_u() const { return grad_u_; }
  std::span<const double> grad_v() const { return grad_v_; }
  std::span<const double> grad_w() const { return grad_w_; }
  std::span<const double> grad_T() const { return grad_T_; }

  const std::vector<double>& grad_u_vec() const { return grad_u_; }
  const std::vector<double>& grad_v_vec() const { return grad_v_; }
  const std::vector<double>& grad_w_vec() const { return grad_w_; }
  const std::vector<double>& grad_T_vec() const { return grad_T_; }

 private:
  long long n_cells_ = 0;
  std::vector<double> grad_u_;
  std::vector<double> grad_v_;
  std::vector<double> grad_w_;
  std::vector<double> grad_T_;
};

}  // namespace rans
