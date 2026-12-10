#pragma once
// ============================================================================
// ① 役割 (Role):
//    平板境界層ドライバ用の解場ダンプ・壁則 CSV・SA 収支 CSV 出力ヘルパ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::app::FlatPlateFlowRef
//    - write_flat_plate_field_dump / write_sa_wall_law_csv /
//      write_sst_wall_law_csv / write_sa_balance_csv
// ③ 対応する設計書セクション (Design Reference):
//    - docs/redesign_traceability.md W4-04
// ============================================================================
#include <string>

#include "rans/bc/farfield_bc.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/io/field_dump.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans::app {

struct FlatPlateFlowRef {
  int nx = 32;
  int ny = 24;
  double p_inf = 0.0;
  double T_inf = 0.0;
  double rho_inf = 0.0;
  double U_inf = 0.0;
  double mu0 = 0.0;
  double nu_inf = 0.0;
  FreestreamState fs{};
};

void write_flat_plate_field_dump(const std::string& field_out, const FlatPlateFlowRef& ref,
                                 const Mesh& mesh, const IdealGas& gas,
                                 const StateField& states, const Solver& solver,
                                 const WallDistanceField* wall_override,
                                 const FieldDumpRun& run);

void write_sa_wall_law_csv(const std::string& wall_law_out, const FlatPlateFlowRef& ref,
                           const Mesh& mesh, const IdealGas& gas, const StateField& states,
                           const ViscousTerm* viscous, const TurbField& turb,
                           const WallDistanceField& wf);

void write_sst_wall_law_csv(const std::string& wall_law_out, const FlatPlateFlowRef& ref,
                            const Mesh& mesh, const IdealGas& gas, const StateField& states,
                            const ViscousTerm* viscous, const TurbField& turb,
                            const WallDistanceField& wf, double omega_floor);

void write_sa_balance_csv(const std::string& sa_balance_out, int sa_balance_steps,
                          const Mesh& mesh, const IdealGas& gas, const StateField& states,
                          const ViscousTerm* viscous, TurbField& turb,
                          const WallDistanceField& wf, ScalarTransport& transport);

}  // namespace rans::app
