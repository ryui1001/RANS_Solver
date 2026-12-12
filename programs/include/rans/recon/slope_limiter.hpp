#pragma once
// ============================================================================
// ① 役割 (Role):
//    MUSCL 再構成の勾配制限関数（Slope Limiter）抽象 API および実装群。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::SlopeLimiter: compute_limiters() (セル一括処理)
//    - class rans::NoLimiter (φ = 1)
//    - class rans::VenkatakrishnanLimiter (φ = (r^2 + 2r + η^2)/(r^2 + r + 2 + η^2), η^2 = (Kh)^3 / δ_f^2)
//      セル別 CSR による並列 min/max gather・φ fmin 減約（ビット一致・スレッド数非依存）
//    - class rans::VanAlbadaLimiter (立石 §4.1.2 式(4.25) 準拠の微分可能 Van Albada 制限関数・CSR 並列)
//    - class rans::MinmodLimiter (将来拡張枠)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §5, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2 (式4.25)
// ============================================================================
#include <cstddef>
#include <span>
#include <vector>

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

// セル別隣接 CSR（1 メッシュ 1 回構築）。追加順は従来の面昇順ループと同一
// （内面昇順 → 周期ペア出現順 [→ 境界面昇順]）で、セル単位の減約は
// 直列版と完全に同じ演算順 → 並列化してもビット一致（docs/s5_perf_design.md §5 A5）。
struct LimiterCsrCache {
  struct LimitEntry {
    double v[3];   // Venkatakrishnan: 法線 n, VanAlbada: 変位 r = x_f - x_c
    double sdist;  // Venkatakrishnan: 符号付き距離, VanAlbada: 未使用 (1.0)
  };
  const Mesh* mesh = nullptr;
  long long cells = -1;
  long long int_faces = -1;
  std::vector<std::size_t> gather_off;    // nc+1
  std::vector<std::size_t> gather_other;  // min/max gather 先セル
  std::vector<int> gather_rot_id;         // rotational transform id (0 = identity)
  std::vector<double> rot_mats;           // 9 * n_rot row-major matrices
  std::vector<std::size_t> limit_off;     // nc+1
  std::vector<LimitEntry> limit_adj;
};

class VenkatakrishnanLimiter final : public SlopeLimiter {
 public:
  explicit VenkatakrishnanLimiter(double k = 1.0, bool scale_invariant = false);

  double k() const { return k_; }
  bool scale_invariant() const { return scale_invariant_; }

  void compute_limiters(const Mesh& mesh, std::span<const Primitive> prim,
                        std::span<const double> cell_grad,
                        std::span<double> phi_out) const override;

 private:
  double k_;
  bool scale_invariant_;
  mutable std::vector<double> q_min_;
  mutable std::vector<double> q_max_;
  mutable std::vector<double> eps3_;
  mutable LimiterCsrCache csr_;
};

// Nishikawa (2022, AIAA-2022-1374) smooth C1 R3 slope limiter with scale-invariant eps3:
// phi(a, b) = (a^3 + eps3 + 4 a b^2) / (a^3 + eps3 + b (a^2 + 4 b^2)) for a <= 2b, else 1.
class R3Limiter final : public SlopeLimiter {
 public:
  explicit R3Limiter(double k = 5.0);

  double k() const { return k_; }

  void compute_limiters(const Mesh& mesh, std::span<const Primitive> prim,
                        std::span<const double> cell_grad,
                        std::span<double> phi_out) const override;

 private:
  void ensure_cache(const Mesh& mesh) const;

  double k_;
  mutable std::vector<double> h_over_l4_;
  mutable LimiterCsrCache csr_;
};

class VanAlbadaLimiter final : public SlopeLimiter {
 public:
  explicit VanAlbadaLimiter(double eps_scale = 1.0);

  double eps_scale() const { return eps_scale_; }

  void compute_limiters(const Mesh& mesh, std::span<const Primitive> prim,
                        std::span<const double> cell_grad,
                        std::span<double> phi_out) const override;

 private:
  void ensure_cache(const Mesh& mesh) const;

  double eps_scale_;
  mutable std::vector<double> q_min_;
  mutable std::vector<double> q_max_;
  mutable std::vector<double> eps_base_;
  mutable std::vector<double> chunk_min_;
  mutable std::vector<double> chunk_max_;
  mutable LimiterCsrCache csr_;
};

}  // namespace rans
