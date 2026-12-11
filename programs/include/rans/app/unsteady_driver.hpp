#pragma once
// ============================================================================
// ① 役割 (Role):
//    cgns_rans_main 用の非定常 URANS (Dual-Time Stepping BDF1/BDF2) ドライバ。
//    線形外挿予測子、時刻歴 CSV、プローブ時系列 CSV、時間平均/RMS 統計、
//    定期 VTU 出力、および BDF2 厳密リスタート保存/再開を一貫実行する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::app::UnsteadyDriverOpts
//    - run_gpu_unsteady(...)
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §5, §6.2
// ============================================================================
#include <array>
#include <string>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/cuda/cuda_coupled_nk.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/time/dual_time.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans::app {

struct UnsteadyDriverOpts {
  UnsteadyScheme scheme = UnsteadyScheme::Bdf2;
  double dt_phys = 1.0e-3;
  int nt = 100;
  int stats_start = 0;
  bool extrapolate_init = true;
  double aoa_deg = 0.0;
  int lift_axis = 1;
  double p_inf = 101325.0;
  double q_inf = 1.0;
  double s_ref = 1.0;
  std::string mesh_path;
  bool is_cgns = false;
  std::string turb_mode = "sa_neg";
  std::string history_csv;
  std::string probe_csv;
  std::string mean_vtu;
  std::string vtu_prefix;
  int vtu_every = 0;
  std::string load_restart;
  std::string save_restart;
  int restart_every = 0;
  std::string out_json;
  std::string save_solution;
  std::vector<std::array<double, 3>> probes;
};

int run_gpu_unsteady(const Mesh& mesh, const IdealGas& gas, const WallDistanceField& wf,
                     const std::vector<std::string>& wall_patches,
                     cuda::CudaCoupledNewtonKrylovSolver& solver, StateField& states,
                     TurbField& turb, const UnsteadyDriverOpts& uo);

}  // namespace rans::app
