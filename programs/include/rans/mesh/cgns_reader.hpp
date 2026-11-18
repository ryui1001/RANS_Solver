#pragma once
// ============================================================================
// ① 役割 (Role):
//    CGNS/ADF 非構造格子ファイルを読込み、補償演算付き幾何計算を経て rans::Mesh へ変換する部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::CgnsMeshReader : MeshBuilder
//    - build(): S_f = 1/2 Σ (p_i-a)×(p_{i+1}-a), V = 1/3 Σ_f S_f·(p_{f0}-a) (TwoSum/TwoProd)
//      内面先行配列・境界パッチ構築・Mesh::validate()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §6.1, §7.1
//    - docs/refactoring_implementation_plan.md Task 1
// ============================================================================
#include <string>
#include <unordered_map>

#include "rans/mesh/mesh.hpp"

namespace rans {

class CgnsMeshReader : public MeshBuilder {
 public:
  explicit CgnsMeshReader(std::string path,
                          std::unordered_map<std::string, std::string> bc_map = {});
  Mesh build() const override;

 private:
  std::string path_;
  std::unordered_map<std::string, std::string> bc_map_;
};

}  // namespace rans
