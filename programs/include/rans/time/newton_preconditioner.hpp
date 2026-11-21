#pragma once
// ============================================================================
// ① 役割 (Role):
//    Newton-Krylov 線形系用右前処理器の抽象 API、対角/ブロック対角前処理器、
//    および行・列スケーリング付き前処理適用インターフェース。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::NewtonPreconditioner: build(), apply_raw(), apply_scaled()
//    - class rans::NoPreconditioner, ScalarJacobiPreconditioner, BlockJacobiPreconditioner
//    - P_scaled^{-1} = D^{-1} M^{-1} S^{-1} (行重み S = ΔV^{-1/2}, 列尺度 D)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.4, §4.1.5
// ============================================================================
#include <span>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/time/block_linalg.hpp"

namespace rans {

struct PrecondOptions {
  double omega = 1.0;
  double diag_mult = 1.0;
  bool low_mach = true;
  double lm_mcut = 0.05;
};

class NewtonPreconditioner {
 public:
  virtual ~NewtonPreconditioner() = default;

  virtual void build(const Mesh& mesh, const IdealGas& gas,
                     const StateField& states, std::span<const Primitive> prim,
                     const std::vector<double>* mu_eff,
                     const std::vector<double>* kappa_eff,
                     double ptc_diag) = 0;

  virtual void apply_raw(std::span<const double> rhs, std::vector<double>& out) const = 0;

  virtual void apply_scaled(std::span<const double> rhs,
                            std::span<const double> row_weight,
                            const double col_scale[5],
                            std::vector<double>& out,
                            std::vector<double>& scratch) const;

  virtual const std::vector<double>& cell_diag() const = 0;

  // 実効設定値の記録用アクセス（S5.5 前処理スキャンの JSON 記録専用。数値経路不変）。
  virtual PrecondOptions options() const { return {}; }
  virtual const char* scheme_name() const { return "none"; }
};

class ScalarJacobiPreconditioner : public NewtonPreconditioner {
 public:
  explicit ScalarJacobiPreconditioner(PrecondOptions opt = {});

  void build(const Mesh& mesh, const IdealGas& gas,
             const StateField& states, std::span<const Primitive> prim,
             const std::vector<double>* mu_eff,
             const std::vector<double>* kappa_eff,
             double ptc_diag) override;

  void apply_raw(std::span<const double> rhs, std::vector<double>& out) const override;

  const std::vector<double>& cell_diag() const override { return diag_; }

  PrecondOptions options() const override { return opt_; }

 protected:
  struct CellFace {
    long long face = -1;
    long long other = -1;
    double sign = 1.0;
  };

  void ensure_face_cache(const Mesh& mesh);
  void build_scalar_diags(const Mesh& mesh, const IdealGas& gas,
                          std::span<const Primitive> prim,
                          const std::vector<double>* mu_eff,
                          const std::vector<double>* kappa_eff,
                          double ptc_diag);

  PrecondOptions opt_;
  const Mesh* cached_mesh_ = nullptr;
  long long cached_cells_ = -1;
  long long cached_faces_ = -1;
  std::vector<std::vector<CellFace>> cf_;
  std::vector<double> lc_, lv_, diag_, diag_inv_;
};

class NoPreconditioner final : public ScalarJacobiPreconditioner {
 public:
  explicit NoPreconditioner(PrecondOptions opt = {})
      : ScalarJacobiPreconditioner(opt) {}

  void apply_raw(std::span<const double> rhs, std::vector<double>& out) const override;
  void apply_scaled(std::span<const double> rhs,
                    std::span<const double> row_weight,
                    const double col_scale[5],
                    std::vector<double>& out,
                    std::vector<double>& scratch) const override;
};

class BlockJacobiPreconditioner : public ScalarJacobiPreconditioner {
 public:
  explicit BlockJacobiPreconditioner(PrecondOptions opt = {})
      : ScalarJacobiPreconditioner(opt) {}

  void build(const Mesh& mesh, const IdealGas& gas,
             const StateField& states, std::span<const Primitive> prim,
             const std::vector<double>* mu_eff,
             const std::vector<double>* kappa_eff,
             double ptc_diag) override;

  void apply_raw(std::span<const double> rhs, std::vector<double>& out) const override;

 protected:
  void build_block_diags(const Mesh& mesh, const IdealGas& gas,
                         std::span<const Primitive> prim, double ptc_diag);

  std::vector<M5> bdiag_, bdiag_inv_;
};

}  // namespace rans
