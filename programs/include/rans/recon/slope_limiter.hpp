#pragma once
// ============================================================================
// ① 役割 (Role):
//    MUSCL 再構成の勾配制限関数（Slope Limiter）抽象 API および実装群。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::SlopeLimiter: compute_limiters() (セル一括処理)
//    - class rans::NoLimiter (φ = 1)
//    - class rans::VenkatakrishnanLimiter (φ = (r^2 + 2r + η^2)/(r^2 + r + 2 + η^2), η^2 = (Kh)^3 / δ_f^2)
//    - class rans::VanAlbadaLimiter (立石 §4.1.2 式(4.25) 準拠の微分可能 Van Albada 制限関数)
//    - class rans::MinmodLimiter (将来拡張枠)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §5, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2 (式4.25)
// ============================================================================
#include <span>

#include "rans/core/state.hpp"
#include "rans/mesh/mesh.hpp"

namespace rans {

class SlopeLimiter {
 public:
  virtual ~SlopeLimiter() = default;

  // cell_grad: 15 * n_cells (per cell: grad(rho), grad(u), grad(v), grad(w), grad(p), each 3D)
  // phi_out:   5 * n_cells (per cell limiter factor in [0, 1] for rho, u, v, w, p)
  virtual void compute_limiters(
      const Mesh& mesh, std::span<const Primitive> prim,
      std::span<const double> cell_grad, std::span<double> phi_out) const = 0;
};

class NoLimiter final : public SlopeLimiter {
 public:
  void compute_limiters(const Mesh& mesh, std::span<const Primitive> prim,
                        std::span<const double> cell_grad,
                        std::span<double> phi_out) const override;
};

class VenkatakrishnanLimiter final : public SlopeLimiter {
 public:
  explicit VenkatakrishnanLimiter(double k = 1.0);

  double k() const { return k_; }

  void compute_limiters(const Mesh& mesh, std::span<const Primitive> prim,
                        std::span<const double> cell_grad,
                        std::span<double> phi_out) const override;

 private:
  double k_;
};

// Future API placeholder
class MinmodLimiter final : public SlopeLimiter {
 public:
  MinmodLimiter();
  void compute_limiters(const Mesh& mesh, std::span<const Primitive> prim,
                        std::span<const double> cell_grad,
                        std::span<double> phi_out) const override;
};

class VanAlbadaLimiter final : public SlopeLimiter {
 public:
  explicit VanAlbadaLimiter(double eps_scale = 1.0);

  double eps_scale() const { return eps_scale_; }

  void compute_limiters(const Mesh& mesh, std::span<const Primitive> prim,
                        std::span<const double> cell_grad,
                        std::span<double> phi_out) const override;

 private:
  double eps_scale_;
};

}  // namespace rans
