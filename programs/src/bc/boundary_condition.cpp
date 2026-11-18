// ============================================================================
// ① 役割 (Role):
//    BoundarySet によるパッチ対境界条件のマッピング検証および一括ディスパッチ実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - BoundarySet::add(), validate_against_mesh()
//    - BoundarySet::apply_inviscid(), apply_viscous()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §7.1
//    - docs/refactoring_implementation_plan.md Review Focus #2, Task 2
// ============================================================================
#include "rans/bc/boundary_condition.hpp"

namespace rans {

void BoundarySet::add(std::string patch_name, std::unique_ptr<BoundaryCondition> bc) {
  if (patch_name.empty()) {
    throw SolverError(ErrCode::InvalidBc, "boundary patch name must not be empty");
  }
  if (!bc) {
    throw SolverError(ErrCode::InvalidBc, "null BoundaryCondition for patch", patch_name);
  }
  for (const Entry& e : entries_) {
    if (e.name == patch_name) {
      throw SolverError(ErrCode::InvalidBc, "duplicate BoundaryCondition for patch", patch_name);
    }
  }
  entries_.push_back(Entry{std::move(patch_name), std::move(bc)});
}

const BoundaryCondition* BoundarySet::find_bc(std::string_view name) const {
  for (const Entry& e : entries_) {
    if (e.name == name) return e.bc.get();
  }
  return nullptr;
}

void BoundarySet::validate_against_mesh(const Mesh& mesh) const {
  mesh.validate();
  for (const BoundaryPatch& p : mesh.patches) {
    if (!find_bc(p.name)) {
      throw SolverError(ErrCode::InvalidBc,
                        "mesh boundary patch has no bound BoundaryCondition", p.name);
    }
  }
  for (const Entry& e : entries_) {
    if (!mesh.find_patch(e.name)) {
      throw SolverError(ErrCode::InvalidBc,
                        "BoundarySet contains unknown patch not present in mesh", e.name);
    }
  }
}

void BoundarySet::apply_inviscid(const Mesh& mesh, const IdealGas& gas,
                                 const InviscidFlux& flux,
                                 std::span<const Primitive> prim,
                                 const StateField& states,
                                 ResidualWorkspace& ws) const {
  for (const BoundaryPatch& patch : mesh.patches) {
    const BoundaryCondition* bc = find_bc(patch.name);
    if (!bc) {
      throw SolverError(ErrCode::InvalidBc, "unbound boundary patch", patch.name);
    }
    bc->apply_inviscid(mesh, patch, gas, flux, prim, states, ws);
  }
}

void BoundarySet::apply_viscous(const Mesh& mesh, const IdealGas& gas,
                                std::span<const Primitive> prim,
                                std::span<const double> grad_u,
                                std::span<const double> grad_v,
                                std::span<const double> grad_w,
                                std::span<const double> grad_T,
                                std::span<const double> mu_eff,
                                std::span<const double> kappa_eff,
                                ResidualWorkspace& ws,
                                std::vector<WallMeasure>* wall_measures_out) const {
  for (const BoundaryPatch& patch : mesh.patches) {
    const BoundaryCondition* bc = find_bc(patch.name);
    if (!bc) {
      throw SolverError(ErrCode::InvalidBc, "unbound boundary patch", patch.name);
    }
    bc->apply_viscous(mesh, patch, gas, prim, grad_u, grad_v, grad_w, grad_T,
                      mu_eff, kappa_eff, ws, wall_measures_out);
  }
}

}  // namespace rans
