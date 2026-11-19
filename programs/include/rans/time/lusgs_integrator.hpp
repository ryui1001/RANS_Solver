#pragma once
// ============================================================================
// ① 役割 (Role):
//    LU-SGS（Lower-Upper Symmetric Gauss-Seidel）陰的時間進行部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::LusgsIntegrator : TimeIntegrator
//    - (D + L) D^{-1} (D + U) ΔQ = -R(Q^n), D_c = a_{n+1,c} + 1/2 Σ_{f∈c} ω λ_f
//    - 前進・後退スイープで解析的流束ヤコビアン積 A(Q)ΔQ·ΔS を評価
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §6.2, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.5 (式 4.71–4.78)
// ============================================================================
#include <array>
#include <vector>

#include "rans/time/time_integrator.hpp"

namespace rans {

class LusgsIntegrator final : public TimeIntegrator {
 public:
  explicit LusgsIntegrator(double omega = 1.0);

  double omega() const { return omega_; }

  StepStatus step(const Mesh& mesh, const IdealGas& gas,
                  ResidualEvaluator& eq, StateField& states,
                  ResidualWorkspace& ws) override;

 private:
  struct SweepEdge {
    long long neighbour = -1;
    long long face = -1;
    double area_vec[3]{};  // outward from current cell toward neighbour
  };

  void ensure_cache(const Mesh& mesh);

  double omega_;
  const Mesh* cached_mesh_ = nullptr;
  long long cached_cells_ = -1;
  long long cached_int_faces_ = -1;
  // スイープグラフは CSR（オフセット+連続データ）。追加順は従来の
  // vector<vector> 版と同一（内面昇順 → 周期ペア → 境界面）で、セル別の
  // 加算順が変わらないため結果はビット一致・ポインタ追従を除去。
  std::vector<std::size_t> lower_off_;
  std::vector<std::size_t> upper_off_;
  std::vector<std::size_t> faces_off_;
  std::vector<SweepEdge> lower_data_;
  std::vector<SweepEdge> upper_data_;
  std::vector<long long> faces_data_;

  std::vector<Primitive> prim_;
  std::vector<double> diag_;
  std::vector<Flux5> dq_star_;
  std::vector<Flux5> dq_;
  StateField candidate_;
};

}  // namespace rans
