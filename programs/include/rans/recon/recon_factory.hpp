#pragma once
// ============================================================================
// ① 役割 (Role):
//    メッシュ種別（Mesh::structured）で既定の面再構成部品を選ぶ共有ヘルパ。
//    ドライバ（flat_plate_main 等）と検証ツールが同じ既定選択を使うための唯一の入口。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - make_default_recon(mesh): structured → Upwind4Reconstructor /
//      !structured → MusclReconstructor(VenkatakrishnanLimiter k=1.0, κ=0.0)
//    - recon_auto_name(mesh): 上記選択の表示名 "upwind4" / "muscl2"（JSON・ログ用）
//    明示指定（--recon 等）はこのヘルパを通さず、呼び出し側のチェーンで扱う
//    （非構造 + upwind4 は Upwind4Reconstructor 側の fail-fast ガードで拒否）。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/specs/2026-11-26-unstructured-mesh-support-design.md §7.3（案 A）
// ============================================================================
#include <memory>
#include <string>

#include "rans/mesh/mesh.hpp"
#include "rans/recon/reconstructor.hpp"

namespace rans {

// 構造格子 → Upwind4Reconstructor（S3/S4/S5 の既定維持）、
// 非構造 → MusclReconstructor（LS 勾配 + 実幾何 r。非構造に安全な既定）。
std::unique_ptr<Reconstructor> make_default_recon(const Mesh& mesh);

// make_default_recon の選択に対応する表示名。
std::string recon_auto_name(const Mesh& mesh);

}  // namespace rans
