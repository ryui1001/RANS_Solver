#pragma once
// ============================================================================
// ① 役割 (Role):
//    面状態再構成（1次風上、4次精度片側風上、一般化 κ-MUSCL + 制限関数）の抽象 API および部品群。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::Reconstructor: reconstruct_faces() (全内面・周期面一括再構成)
//    - class rans::FirstOrderReconstructor
//    - class rans::Upwind4Reconstructor (4次片側増分式 + 接触不連続センサ)
//    - class rans::MusclReconstructor (最小二乗勾配 + SlopeLimiter + 一般化 κ-スキーム):
//      q_{f,L} = q_L + φ_L [ (1 - κ)(∇q)_L·r_L + (κ/2)(q_R - q_L) ]
//      q_{f,R} = q_R + φ_R [ (1 - κ)(∇q)_R·r_R + (κ/2)(q_L - q_R) ]
//      (κ=0: MUSCL2線形外挿, κ=1/3: 3次風上バイアス, κ=1: 中心差分, κ=-1: 2次完全風上)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §4.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2 (van Leer / Blazek 一般化 κ-スキーム)
// ============================================================================
#include <array>
#include <memory>
#include <span>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/grad/ls_stencil.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/recon/slope_limiter.hpp"

namespace rans {

class Reconstructor {
 public:
  virtual ~Reconstructor() = default;

  // prim は呼び出し側（EquationSystem）が残差評価あたり 1 回だけ変換した
  // セルの基本状態量。部品内では再変換しない（docs/s5_perf_design.md §5 A3）。
  // wL_out / wR_out は再構成で既に作り終えた面の基本状態量（finish 済み・T/a 設定済み）。
  // 流束側はこれをそのまま使い、面あたり 2 回の to_primitive を省略する
  // （docs/s5_perf_design.md §5 A4）。境界面スロットは未使用（0 のまま）。
  virtual void reconstruct_faces(
      const Mesh& mesh, const IdealGas& gas, const StateField& states,
      std::span<const Primitive> prim,
      std::vector<Conservative>& qL_out, std::vector<Conservative>& qR_out,
      std::vector<Primitive>& wL_out, std::vector<Primitive>& wR_out) = 0;
};

class FirstOrderReconstructor final : public Reconstructor {
 public:
  void reconstruct_faces(const Mesh& mesh, const IdealGas& gas,
                         const StateField& states, std::span<const Primitive> prim,
                         std::vector<Conservative>& qL_out,
                         std::vector<Conservative>& qR_out,
                         std::vector<Primitive>& wL_out,
                         std::vector<Primitive>& wR_out) override;
};

// 4 次片側風上（等間隔 4 点 Lagrange 増分式 + 接触不連続センサ）。
// 不変条件: メッシュの structured == false のとき reconstruct_faces は
// SolverError(ErrCode::InvalidParameter) を投げる（fail-fast。静黙フォールバックなし。
// docs/superpowers/specs/2026-11-26-unstructured-mesh-support-design.md §7.2）。
class Upwind4Reconstructor final : public Reconstructor {
 public:
  void reconstruct_faces(const Mesh& mesh, const IdealGas& gas,
                         const StateField& states, std::span<const Primitive> prim,
                         std::vector<Conservative>& qL_out,
                         std::vector<Conservative>& qR_out,
                         std::vector<Primitive>& wL_out,
                         std::vector<Primitive>& wR_out) override;

 private:
  struct FaceStencil {
    long long o1 = -1, o2 = -1, n1 = -1, n2 = -1;
  };
  void ensure_cache(const Mesh& mesh);

  const Mesh* cached_mesh_ = nullptr;
  long long cached_cells_ = -1;
  long long cached_int_faces_ = -1;
  std::vector<FaceStencil> stencils_;
  std::vector<FaceStencil> periodic_stencils_;
};

class MusclReconstructor final : public Reconstructor {
 public:
  explicit MusclReconstructor(std::unique_ptr<SlopeLimiter> limiter,
                              double kappa = 0.0,
                              bool upwind_bound = false,
                              bool boundary_grad_extrap = false);

  double kappa() const { return kappa_; }

  void reconstruct_faces(const Mesh& mesh, const IdealGas& gas,
                         const StateField& states, std::span<const Primitive> prim,
                         std::vector<Conservative>& qL_out,
                         std::vector<Conservative>& qR_out,
                         std::vector<Primitive>& wL_out,
                         std::vector<Primitive>& wR_out) override;

 private:
  void ensure_cache(const Mesh& mesh);

  std::unique_ptr<SlopeLimiter> limiter_;
  double kappa_;
  bool upwind_bound_;
  bool boundary_grad_extrap_ = false;
  struct BndGradCorr {
    long long own = -1, c1 = -1, c2 = -1;
    double n[3] = {0.0, 0.0, 0.0};
    double t = 1.0;
  };
  const Mesh* cached_mesh_ = nullptr;
  long long cached_cells_ = -1;
  long long cached_int_faces_ = -1;
  // 幾何ステンシルは共通部品 build_ls_stencils_csr の出力（平坦 CSR 配列）。
  LsStencilCsr grad_stencils_;
  std::vector<BndGradCorr> bnd_grad_corrs_;
  std::vector<double> cell_grad_;
  std::vector<double> phi_;
};

}  // namespace rans
