#pragma once
// ============================================================================
// ① 役割 (Role):
//    空間残差・面スペクトル半径・陰解法対角寄与・境界流束を保持する作業領域。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::ResidualWorkspace
//    - l2_norm(): ||R||_2 = sqrt( sum_c ΔV_c ||R_c / ΔV_c||_2^2 )
//    - linf_norm(): max_c ||R_c / ΔV_c||_inf
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §6.2, §7.1
//    - docs/refactoring_implementation_plan.md Task 1
// ============================================================================
#include <vector>

#include "rans/core/state.hpp"

namespace rans {

struct Mesh;

struct ResidualWorkspace {
  std::vector<Flux5> residual;
  std::vector<Flux5> face_flux;
  std::vector<Flux5> face_flux_visc;
  std::vector<double> face_spec_rad;
  std::vector<double> cell_diag_add;
  std::vector<double> cell_dt;
  // 呼出間のみに保持するセル単位の作業領域（時間項の max/sum 集約など）。
  // clear() では消さない: 使う部品が使用直前に自分で埋める契約。
  std::vector<double> cell_scratch_a;
  std::vector<double> cell_scratch_b;
  Flux5 boundary_flux{};
  double wall_heat_flux = 0.0;
  double wall_work_flux = 0.0;

  void resize(long long n_cells, long long n_faces);
  void clear();

  // Task 6: 非粘性流束の 2-pass 集約（docs/s5_perf_design.md §6 / 計画書 Task 6）。
  // 流束カーネルは面単位で face_flux に書き、セル残差への加算はここで行う。
  // 集約順はセル c 昇順、c の面は従来と同一順（内面 face id 昇順 → 周期ペア）なので
  // スレッド数に依存せずビット一致する。周期面の寄与は face_a 側で 1 度だけ。
  void accumulate_interior_to_cells(const Mesh& mesh);

  // Task 7: 粘性流束の集約。符号規約だけ逆（owner -= fv / neighbour += fv）で、
  // 加算列は accumulate_interior_to_cells と同一（内面 face id 昇順 → 周期ペア出現順）。
  void accumulate_viscous_to_cells(const Mesh& mesh);

  double l2_norm(const Mesh& mesh) const;
  double linf_norm(const Mesh& mesh) const;

 private:
  // accumulate_interior_to_cells 用のセル別面一覧（CSR）。メッシュが変わったら再構築。
  // 各セルの列は従来コードの加算順と同一（内面 face id 昇順 → 周期ペア出現順）。
  struct AggCache {
    const Mesh* mesh = nullptr;
    long long int_faces = -1;
    long long periodic = -1;
    std::vector<std::size_t> offsets;
    std::vector<long long> faces;
    std::vector<signed char> sign;
    std::vector<int> rot_id;
    std::vector<double> rot_mats;
  };
  AggCache agg_;
  void ensure_agg_cache(const Mesh& mesh);
};

}  // namespace rans
