#pragma once
// ============================================================================
// ① 役割 (Role):
//    非粘性数値流束評価の抽象 API（面一括評価）および物理流束・将来スキーム宣言。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::InviscidFlux: compute_faces() (Batch-Loop), evaluate_single()
//    - physical_inviscid_flux(): F(Q)·ΔS = (ρv_n, ρuv_n + pS_x, ..., (ρE+p)v_n)
//    - face_convective_spec_rad(): λ_inv = max(|v_L·n|+a_L, |v_R·n|+a_R) |ΔS|
//    - class rans::AusmFlux, class rans::ShusFlux (将来拡張枠)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §4.2, §5, §7.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2
// ============================================================================
#include <span>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/mesh/mesh.hpp"

namespace rans {

Flux5 physical_inviscid_flux(const Conservative& u, const Primitive& w,
                             const double area_vec[3]);

double face_convective_spec_rad(const Primitive& wL, const Primitive& wR,
                                const double normal[3], double area);

class InviscidFlux {
 public:
  virtual ~InviscidFlux() = default;

  // Batch-evaluates all interior + periodic faces in tight loops (zero per-face virtual dispatch).
  // wL/wR は Reconstructor が作り終えた面の基本状態量（qL/qR とは to_conservative/w 対）。
  // 流束側での to_primitive 再変換を省略する（docs/s5_perf_design.md §5 A4）。
  virtual void compute_faces(
      const Mesh& mesh, const IdealGas& gas,
      std::span<const Conservative> qL, std::span<const Conservative> qR,
      std::span<const Primitive> wL, std::span<const Primitive> wR,
      ResidualWorkspace& ws) const = 0;

  virtual Flux5 evaluate_single(
      const IdealGas& gas, const Conservative& qL, const Conservative& qR,
      const double n[3], double area, double* spec_rad_out = nullptr) const = 0;
};

// Future API placeholders (throw ErrCode::InvalidParameter if instantiated).
class AusmFlux final : public InviscidFlux {
 public:
  AusmFlux();
  void compute_faces(const Mesh& mesh, const IdealGas& gas,
                     std::span<const Conservative> qL,
                     std::span<const Conservative> qR,
                     std::span<const Primitive> wL,
                     std::span<const Primitive> wR,
                     ResidualWorkspace& ws) const override;
  Flux5 evaluate_single(const IdealGas& gas, const Conservative& qL,
                        const Conservative& qR, const double n[3],
                        double area, double* spec_rad_out = nullptr) const override;
};

class ShusFlux final : public InviscidFlux {
 public:
  ShusFlux();
  void compute_faces(const Mesh& mesh, const IdealGas& gas,
                     std::span<const Conservative> qL,
                     std::span<const Conservative> qR,
                     std::span<const Primitive> wL,
                     std::span<const Primitive> wR,
                     ResidualWorkspace& ws) const override;
  Flux5 evaluate_single(const IdealGas& gas, const Conservative& qL,
                        const Conservative& qR, const double n[3],
                        double area, double* spec_rad_out = nullptr) const override;
};

}  // namespace rans
