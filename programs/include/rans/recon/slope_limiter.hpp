#pragma once
// ============================================================================
// ① 役割 (Role):
//    MUSCL 再構成の勾配制限関数（Slope Limiter）抽象 API および実装群。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::SlopeLimiter: compute_limiters() (セル一括処理)
//    - class rans::NoLimiter (φ = 1)
//    - class rans::VenkatakrishnanLimiter (φ = (r^2 + 2r + η^2)/(r^2 + r + 2 + η^2), η^2 = (Kh)^3 / δ_f^2)
//      実装はセル別 CSR（追加順=内面昇順→周期→境界で直列版と同一減約順）による
//      並列 min/max gather・φ fmin 減約（ビット一致・スレッド数非依存）
//    - class rans::MinmodLimiter, class rans::VanAlbadaLimiter (将来拡張枠)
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

class VenkatakrishnanLimiter final : public SlopeLimiter {
 public:
  explicit VenkatakrishnanLimiter(double k = 1.0);

  double k() const { return k_; }

  void compute_limiters(const Mesh& mesh, std::span<const Primitive> prim,
                        std::span<const double> cell_grad,
                        std::span<double> phi_out) const override;

 private:
  // セル別邻接 CSR（1 メッシュ 1 回構築）。追加順は従来の面昇順ループと同一
  // （内面昇順 → 周期ペア出現順 → 境界面昇順）で、セル単位の fmin/fmax 減約は
  // 直列版と完全に同じ演算順 → 並列化してもビット一致（docs/s5_perf_design.md §5 A5）。
  struct LimitEntry {
    double n[3];
    double sdist;
  };
  void ensure_cache(const Mesh& mesh) const;

  double k_;
  // 近傍最大・最小と η^3 の作業領域。compute_limiters() の途中で全要素を書き直すため
  // 前回の残値は結果に影響しない。セル単位の書き込みはセル別スロットのみ
  // （呼出は 1 残差評価につき 1 回、内部のみ parallel_for）。
  mutable std::vector<double> q_min_;
  mutable std::vector<double> q_max_;
  mutable std::vector<double> eps3_;

  mutable const Mesh* cached_mesh_ = nullptr;
  mutable long long cached_cells_ = 0;
  mutable long long cached_int_faces_ = 0;
  mutable std::vector<std::size_t> gather_off_;      // nc+1
  mutable std::vector<std::size_t> gather_other_;    // min/max gather 先セル
  mutable std::vector<std::size_t> limit_off_;       // nc+1
  mutable std::vector<LimitEntry> limit_adj_;        // (n, sdist) 列
};

// Future API placeholders
class MinmodLimiter final : public SlopeLimiter {
 public:
  MinmodLimiter();
  void compute_limiters(const Mesh& mesh, std::span<const Primitive> prim,
                        std::span<const double> cell_grad,
                        std::span<double> phi_out) const override;
};

class VanAlbadaLimiter final : public SlopeLimiter {
 public:
  VanAlbadaLimiter();
  void compute_limiters(const Mesh& mesh, std::span<const Primitive> prim,
                        std::span<const double> cell_grad,
                        std::span<double> phi_out) const override;
};

}  // namespace rans
