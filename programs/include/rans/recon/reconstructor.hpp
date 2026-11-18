#pragma once
// ============================================================================
// ① 役割 (Role):
//    面状態再構成（1次風上、4次精度片側風上、MUSCL2 + 制限関数）の抽象 API および部品群。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::Reconstructor: reconstruct_faces() (全内面・周期面一括再構成)
//    - class rans::FirstOrderReconstructor
//    - class rans::Upwind4Reconstructor (4次片側増分式 + 接触不連続センサ)
//    - class rans::MusclReconstructor (最小二乗勾配 + SlopeLimiter + 面法線外挿)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §4.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2
// ============================================================================
#include <array>
#include <memory>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/recon/slope_limiter.hpp"

namespace rans {

class Reconstructor {
 public:
  virtual ~Reconstructor() = default;

  virtual void reconstruct_faces(
      const Mesh& mesh, const IdealGas& gas, const StateField& states,
      std::vector<Conservative>& qL_out,
      std::vector<Conservative>& qR_out) = 0;
};

class FirstOrderReconstructor final : public Reconstructor {
 public:
  void reconstruct_faces(const Mesh& mesh, const IdealGas& gas,
                         const StateField& states,
                         std::vector<Conservative>& qL_out,
                         std::vector<Conservative>& qR_out) override;
};

class Upwind4Reconstructor final : public Reconstructor {
 public:
  void reconstruct_faces(const Mesh& mesh, const IdealGas& gas,
                         const StateField& states,
                         std::vector<Conservative>& qL_out,
                         std::vector<Conservative>& qR_out) override;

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
  std::vector<Primitive> prim_;
};

class MusclReconstructor final : public Reconstructor {
 public:
  explicit MusclReconstructor(std::unique_ptr<SlopeLimiter> limiter,
                              bool upwind_bound = false);

  void reconstruct_faces(const Mesh& mesh, const IdealGas& gas,
                         const StateField& states,
                         std::vector<Conservative>& qL_out,
                         std::vector<Conservative>& qR_out) override;

 private:
  struct GradStencil {
    std::vector<long long> cells;
    std::vector<std::array<double, 3>> offsets;
    std::array<double, 9> inv{};
    int rank = 0;
  };
  void ensure_cache(const Mesh& mesh);

  std::unique_ptr<SlopeLimiter> limiter_;
  bool upwind_bound_;
  const Mesh* cached_mesh_ = nullptr;
  long long cached_cells_ = -1;
  long long cached_int_faces_ = -1;
  std::vector<GradStencil> grad_stencils_;
  std::vector<Primitive> prim_;
  std::vector<double> cell_grad_;
  std::vector<double> phi_;
};

}  // namespace rans
