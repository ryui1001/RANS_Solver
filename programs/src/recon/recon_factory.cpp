// ============================================================================
// ① 役割 (Role):
//    メッシュ種別で既定の面再構成部品を選ぶ共有ヘルパの実装（ヘッダ参照）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - make_default_recon(mesh): structured → Upwind4Reconstructor /
//      !structured → MusclReconstructor(VenkatakrishnanLimiter k=1.0, κ=0.0)
//    - recon_auto_name(mesh): "upwind4" / "muscl2"
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/specs/2026-11-26-unstructured-mesh-support-design.md §7.3（案 A）
// ============================================================================
#include "rans/recon/recon_factory.hpp"

#include <utility>

#include "rans/recon/slope_limiter.hpp"

namespace rans {

std::unique_ptr<Reconstructor> make_default_recon(const Mesh& mesh) {
  if (mesh.topology().is_cartesian_regular) {
    return std::make_unique<Upwind4Reconstructor>();
  }
  return std::make_unique<MusclReconstructor>(std::make_unique<VenkatakrishnanLimiter>(1.0));
}

std::string recon_auto_name(const Mesh& mesh) {
  return mesh.topology().is_cartesian_regular ? "upwind4" : "muscl2";
}

}  // namespace rans
