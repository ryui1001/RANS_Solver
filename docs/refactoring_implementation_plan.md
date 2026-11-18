# Modular RANS Solver Refactoring Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** S1〜S5 のハードコードされた検証一体型実装を解体し、立石（2015）博士論文 第4章に準拠した「部品組み立て型（モジュラー）CFD ソルバー」（`include/`, `src/`, `main/`, `tests/`, `tools/` の5分割構造）と4本の統合 Gate テストへ再構成する。

**Architecture:** `include/rans/` と `src/` を 1対1 対応（1ファイル 150〜450行目安、冒頭3項目コメント必須）の交換可能な部品群とし、面・セルのループは各部品の `.cpp` 内部で一括処理（Batch-Loop Polymorphism）することでループ内の `if` 分岐・仮想関数呼び出しをゼロにする。`main/` と `tests/` は部品を選択・配線する「工場」として実装し、プログラム実装テストは各 Step 1本の統合 Gate テスト（`tests/gates/`）に集約する。

**Tech Stack:** C++20, CMake (>= 3.20), CTest, CGNS 4.5.0 (static ADF), OpenMP (optional), Python 3 (`tools/` 可視化・検証スクリプト)

**Spec:** `docs/architecture_design.md`

## Global Constraints

- Directory layout under `programs/`: strictly 5 top-level directories (`include/rans/`, `src/`, `main/`, `tests/`, `tools/`).
- 1-to-1 file mapping: every `programs/include/rans/<module>/<name>.hpp` must have a matching `programs/src/<module>/<name>.cpp` (no header-only mega-implementations, no verification harnesses inside `src/`).
- File size limit: target 150–450 lines per file (hard ceiling ~500 lines); 1 responsibility per file.
- Mandatory file header comment on every `.hpp` and `.cpp`: ① Role (役割), ② Public API & Equations (主な公開クラス・実装する関数・数式), ③ Design Reference (対応する設計書セクション・立石博論節番号).
- Zero inner-loop branching: virtual dispatch and scheme selection happen once per step outside face/cell loops; interior face loops and boundary patch loops iterate over contiguous index arrays without per-element `if (scheme == ...)` or `if (bc == ...)` branches.
- Local commits only (`git push` is forbidden per `AGENTS.md`).

## Review Focus

1. **Non-positive or NaN thermodynamic states ($\rho \le 0$, $p \le 0$, $T \le 0$, NaN/Inf) passed to EOS, viscosity, or flux kernels:** Must throw `rans::SolverError` (`ErrCode::NonPositiveState` or `ErrCode::NonFiniteState`) without silent clipping or flooring; pinned in `s2_s3_euler_gate` and `s5_navier_gate`.
2. **Unassigned boundary faces or unknown patch names in `BoundarySet`:** `EquationSystem` initialization must reject meshes where any boundary face belongs to no patch or has no bound `BoundaryCondition` (`ErrCode::InvalidBc`); pinned in `s1_mesh_gate` and `s5_navier_gate`.
3. **Sutherland viscosity evaluated at non-positive temperature or invalid reference constants ($T_{\text{ref}} \le 0, S \le 0, \mu_{\text{ref}} \le 0$):** Constructor and cell batch evaluator must validate and throw `rans::SolverError` (`ErrCode::InvalidParameter`); pinned in `s5_navier_gate`.
4. **Adiabatic wall heat flux exactness:** `NoSlipWallBc` with `WallThermal::Adiabatic()` must enforce $Q_w = +0.0$ identically by flux construction (never via finite-difference of a ghost temperature that leaks float rounding); pinned in `s5_navier_gate`.
5. **Local time-stepping (立石 Eq. 4.80) vs. uniform time-stepping conservation accounting:** `SteadyLocalTimeTerm` sets cell-local $\Delta t_c = \min_{f \in c} (\mathrm{CFL} \cdot \Delta V_c / \lambda_{\text{inv},f})$ and marks `StepReport::local_time = true`, whereas `UniformTimeTerm` uses global $\Delta t = \min_c \Delta t_c$ and satisfies transient conservation balance to $< 10^{-12}$; pinned in `s5_navier_gate`.

---

### Task 1: Core Types (`core/`) & Unified Mesh Adapters (`mesh/`) with S1 Integration Gate

**Files:**
- Create: `programs/include/rans/core/state.hpp`
- Create: `programs/src/core/state.cpp`
- Create: `programs/include/rans/core/ideal_gas.hpp`
- Create: `programs/src/core/ideal_gas.cpp`
- Create: `programs/include/rans/core/workspace.hpp`
- Create: `programs/src/core/workspace.cpp`
- Create: `programs/include/rans/mesh/mesh.hpp`
- Create: `programs/src/mesh/mesh.cpp`
- Create: `programs/include/rans/mesh/cgns_reader.hpp`
- Create: `programs/src/mesh/cgns_reader.cpp`
- Create: `programs/include/rans/mesh/box_generator.hpp`
- Create: `programs/src/mesh/box_generator.cpp`
- Create: `programs/include/rans/mesh/flat_plate_generator.hpp`
- Create: `programs/src/mesh/flat_plate_generator.cpp`
- Modify: `programs/CMakeLists.txt`
- Test: `programs/tests/gates/s1_mesh_gate.cpp`

**Interfaces:**
- Consumes: CGNS library (`CGNS::cgns`) and existing `s1_mesh` geometry helpers during migration.
- Produces:
  ```cpp
  namespace rans {
  enum class ErrCode { InvalidGas, InvalidParameter, InvalidMesh, InvalidBc, CountMismatch, NonFiniteState, NonPositiveState, StepAbort };
  struct SolverError : std::runtime_error { ErrCode code; std::string context; };

  struct Conservative { double rho, rho_u, rho_v, rho_w, rho_E; };
  struct Primitive { double rho, u, v, w, p, T, a; };
  struct Flux5 { double mass, mx, my, mz, energy; };
  using StateField = std::vector<Conservative>;

  class IdealGas {
   public:
    IdealGas(double gamma, double R, double Pr = 0.72);
    double gamma() const; double R() const; double Pr() const;
    double cp() const; double cv() const;
    Primitive to_primitive(const Conservative& u) const;
    Conservative to_conservative(const Primitive& w) const;
  };

  struct ResidualWorkspace {
    std::vector<Flux5> residual;
    std::vector<double> face_spec_rad;
    std::vector<double> cell_diag_add;
    Flux5 boundary_flux{};
    void resize(long long n_cells, long long n_faces);
    void clear();
    double l2_norm(const struct Mesh& mesh) const;
  };

  struct FaceGeom {
    long long owner = -1;
    long long neighbour = -1; // >= 0 for interior, -1 for boundary
    double area_vec[3]{};     // ΔS = (Sx, Sy, Sz), owner-outward
    double normal[3]{};       // unit normal n
    double area = 0.0;        // |ΔS|
    double centroid[3]{};
    double d_owner = 0.0;     // normal projection distance (x_f - x_owner).n
    double d_neighbour = 0.0; // normal projection distance (x_neighbour - x_f).n
  };

  struct BoundaryPatch {
    std::string name;
    std::vector<long long> face_ids; // indices into Mesh::faces
  };

  struct PeriodicPair {
    long long face_a = -1, face_b = -1;
    long long cell_a = -1, cell_b = -1;
    double separation[3]{};
  };

  struct Mesh {
    long long n_cells = 0;
    long long n_interior_faces = 0; // faces[0 .. n_interior_faces-1]
    long long n_boundary_faces = 0; // faces[n_interior_faces .. end]
    std::vector<double> cell_volume;
    std::vector<double> cell_inv_volume;
    std::vector<double> cell_centroid; // 3 * n_cells
    std::vector<double> cell_h;
    std::vector<FaceGeom> faces;
    std::vector<BoundaryPatch> patches;
    std::vector<PeriodicPair> periodic_pairs;
    const BoundaryPatch* find_patch(std::string_view name) const;
    void validate() const; // checks positive volumes, face closure, patch coverage
  };

  class MeshBuilder { public: virtual ~MeshBuilder() = default; virtual Mesh build() const = 0; };
  class CgnsMeshReader : public MeshBuilder { public: explicit CgnsMeshReader(std::string path); Mesh build() const override; };
  struct BoxSpec {
    int nx = 1, ny = 1, nz = 1;
    double lx = 1.0, ly = 1.0, lz = 1.0;
    std::array<std::string, 6> patch_names{"xmin","xmax","ymin","ymax","zmin","zmax"};
    std::array<bool, 3> periodic_axes{false, false, false};
  };
  class BoxMeshGenerator : public MeshBuilder { public: explicit BoxMeshGenerator(BoxSpec spec); Mesh build() const override; };
  struct FlatPlateSpec {
    int nx = 64, ny = 48, nz = 1;
    double L = 0.3048, U = 39.5326, nu = 6.042817e-5, x_cluster = 0.0;
  };
  class FlatPlateGenerator : public MeshBuilder { public: explicit FlatPlateGenerator(FlatPlateSpec spec); Mesh build() const override; };
  } // namespace rans
  ```

- [ ] **Step 1: Write the failing S1 integration gate test (`programs/tests/gates/s1_mesh_gate.cpp`)**

```cpp
#include <cassert>
#include <cmath>
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/cgns_reader.hpp"
#include "rans/mesh/flat_plate_generator.hpp"

int main() {
  using namespace rans;
  // 1. IdealGas & State round-trip + invalid state rejection
  IdealGas gas(1.4, 287.05, 0.72);
  Primitive p0{1.2, 50.0, -10.0, 5.0, 101325.0, 101325.0 / (1.2 * 287.05), 0.0};
  Conservative u0 = gas.to_conservative(p0);
  Primitive p1 = gas.to_primitive(u0);
  assert(std::fabs(p1.p - p0.p) / p0.p < 1e-14);
  bool caught = false;
  try { (void)gas.to_primitive({-1.0, 0.0, 0.0, 0.0, 100.0}); }
  catch (const SolverError& e) { caught = (e.code == ErrCode::NonPositiveState); }
  assert(caught);

  // 2. BoxMeshGenerator -> Mesh validation, interior/boundary split, periodic pairing
  BoxSpec bspec{.nx = 8, .ny = 6, .nz = 2, .lx = 2.0, .ly = 1.5, .lz = 0.5};
  bspec.periodic_axes = {true, false, true};
  Mesh box = BoxMeshGenerator(bspec).build();
  box.validate();
  assert(box.n_cells == 8 * 6 * 2);
  assert(box.find_patch("ymin") != nullptr && box.find_patch("ymax") != nullptr);
  assert(box.periodic_pairs.size() == static_cast<std::size_t>(6 * 2 + 8 * 6));

  // 3. FlatPlateGenerator -> patches ("inflow", "outflow", "farfield", "symmetry", "plate")
  Mesh plate = FlatPlateGenerator({.nx = 64, .ny = 48, .nz = 1}).build();
  plate.validate();
  assert(plate.find_patch("plate") != nullptr && !plate.find_patch("plate")->face_ids.empty());
  assert(plate.find_patch("symmetry") != nullptr && !plate.find_patch("symmetry")->face_ids.empty());
  return 0;
}
```

- [ ] **Step 2: Run build/test to verify it fails**

Run: `cmake --build build --target s1_mesh_gate && ctest --test-dir build -R s1_mesh_gate --output-on-failure`
Expected: FAIL (headers and target `rans_core` / `s1_mesh_gate` do not exist yet).

- [ ] **Step 3: Implement `core/` and `mesh/` 1-to-1 `.hpp`/`.cpp` pairs and register `rans_solver_lib` + `s1_mesh_gate` in `programs/CMakeLists.txt`**

Include the mandatory 3-item header comment at the top of every `.hpp` and `.cpp`. Ensure `Mesh::validate()` checks strict volume positivity, per-cell surface area vector closure ($\|\sum_{f \in c} \pm \Delta \mathbf{S}_f\| \le 10^{-12} \sum |\Delta \mathbf{S}_f|$), interior faces preceding boundary faces, and complete boundary face coverage across `patches` + `periodic_pairs`.

- [ ] **Step 4: Run `s1_mesh_gate` to verify it passes**

Run: `cmake -S programs -B build && cmake --build build --target s1_mesh_gate && ctest --test-dir build -R s1_mesh_gate --output-on-failure`
Expected: PASS (`1/1 Test #...: s1_mesh_gate ... Passed`).

- [ ] **Step 5: Commit**

```bash
git add programs/include/rans/core programs/src/core programs/include/rans/mesh programs/src/mesh programs/tests/gates/s1_mesh_gate.cpp programs/CMakeLists.txt
git commit -m "feat(core,mesh): add unified rans::Mesh, core state/gas components, and s1_mesh_gate"
```

---

### Task 2: Inviscid Fluxes (`flux/`), Reconstruction/Limiters (`recon/`), Inviscid/Time/Source Terms (`terms/`), Boundary Conditions (`bc/`), SSP-RK2 (`time/`) & S2–S4 Integration Gates

**Files:**
- Create: `programs/include/rans/flux/inviscid_flux.hpp`
- Create: `programs/src/flux/inviscid_flux.cpp`
- Create: `programs/include/rans/flux/rusanov_flux.hpp`
- Create: `programs/src/flux/rusanov_flux.cpp`
- Create: `programs/include/rans/flux/roe_flux.hpp`
- Create: `programs/src/flux/roe_flux.cpp`
- Create: `programs/include/rans/recon/slope_limiter.hpp`
- Create: `programs/src/recon/slope_limiter.cpp`
- Create: `programs/include/rans/recon/reconstructor.hpp`
- Create: `programs/src/recon/reconstructor.cpp`
- Create: `programs/include/rans/bc/boundary_condition.hpp`
- Create: `programs/src/bc/boundary_condition.cpp`
- Create: `programs/include/rans/bc/wall_bc.hpp`
- Create: `programs/src/bc/wall_bc.cpp`
- Create: `programs/include/rans/bc/farfield_bc.hpp`
- Create: `programs/src/bc/farfield_bc.cpp`
- Create: `programs/include/rans/terms/inviscid_term.hpp`
- Create: `programs/src/terms/inviscid_term.cpp`
- Create: `programs/include/rans/terms/source_term.hpp`
- Create: `programs/src/terms/source_term.cpp`
- Create: `programs/include/rans/terms/time_term.hpp`
- Create: `programs/src/terms/time_term.cpp`
- Create: `programs/include/rans/time/time_integrator.hpp`
- Create: `programs/src/time/time_integrator.cpp`
- Create: `programs/include/rans/time/ssprk2_integrator.hpp`
- Create: `programs/src/time/ssprk2_integrator.cpp`
- Modify: `programs/CMakeLists.txt`
- Test: `programs/tests/gates/s2_s3_euler_gate.cpp`
- Test: `programs/tests/gates/s4_muscl_gate.cpp`

**Interfaces:**
- Consumes: `rans::Mesh`, `rans::IdealGas`, `rans::StateField`, `rans::ResidualWorkspace` from Task 1.
- Produces:
  ```cpp
  namespace rans {
  class InviscidFlux {
   public:
    virtual ~InviscidFlux() = default;
    // Batch-evaluates all interior + periodic faces in one inner loop (zero per-face virtual dispatch)
    virtual void compute_faces(
        const Mesh& mesh, const IdealGas& gas,
        std::span<const Conservative> qL, std::span<const Conservative> qR,
        ResidualWorkspace& ws) const = 0;
    virtual Flux5 evaluate_single(
        const IdealGas& gas, const Conservative& qL, const Conservative& qR,
        const double n[3], double area, double* spec_rad_out = nullptr) const = 0;
  };
  class RusanovFlux : public InviscidFlux { ... };
  class RoeFlux : public InviscidFlux { ... };
  // Future API placeholders (declared, throw InvalidParameter if instantiated before implementation):
  class AusmFlux : public InviscidFlux { ... };
  class ShusFlux : public InviscidFlux { ... };

  class SlopeLimiter {
   public:
    virtual ~SlopeLimiter() = default;
    virtual void compute_limiters(
        const Mesh& mesh, std::span<const Primitive> prim,
        std::span<const double> cell_grad, std::span<double> phi_out) const = 0;
  };
  class NoLimiter : public SlopeLimiter { ... };
  class VenkatakrishnanLimiter : public SlopeLimiter { public: explicit VenkatakrishnanLimiter(double k = 1.0); ... };
  // Future API placeholders:
  class MinmodLimiter : public SlopeLimiter { ... };
  class VanAlbadaLimiter : public SlopeLimiter { ... };

  class Reconstructor {
   public:
    virtual ~Reconstructor() = default;
    virtual void reconstruct_faces(
        const Mesh& mesh, const IdealGas& gas, const StateField& states,
        std::vector<Conservative>& qL_out, std::vector<Conservative>& qR_out) = 0;
  };
  class FirstOrderReconstructor : public Reconstructor { ... };
  class Upwind4Reconstructor : public Reconstructor { ... };
  class MusclReconstructor : public Reconstructor {
   public:
    explicit MusclReconstructor(std::unique_ptr<SlopeLimiter> limiter, bool upwind_bound = false);
  };

  class InviscidTerm {
   public:
    InviscidTerm(std::unique_ptr<Reconstructor> recon, std::unique_ptr<InviscidFlux> flux);
    void accumulate(const Mesh& mesh, const IdealGas& gas, const StateField& states, ResidualWorkspace& ws);
    const InviscidFlux& flux() const;
  };

  class TimeTerm {
   public:
    virtual ~TimeTerm() = default;
    virtual bool is_local_time() const = 0;
    virtual double accumulate_rhs_and_diag(
        const Mesh& mesh, const IdealGas& gas, const StateField& states,
        ResidualWorkspace& ws) const = 0;
  };
  // 立石 4.1.5節 式(4.80) 局所時間刻み法
  class SteadyLocalTimeTerm : public TimeTerm { public: explicit SteadyLocalTimeTerm(double cfl = 10.0); ... };
  class UniformTimeTerm : public TimeTerm { public: explicit UniformTimeTerm(double cfl, double fixed_dt = 0.0); ... };
  } // namespace rans
  ```

- [ ] **Step 1: Write the failing S2/S3 and S4 integration gate tests (`programs/tests/gates/s2_s3_euler_gate.cpp` and `programs/tests/gates/s4_muscl_gate.cpp`)**

```cpp
// s2_s3_euler_gate.cpp: verifies RusanovFlux + RoeFlux + Upwind4Reconstructor + SlipWallBc + SspRk2Integrator
// 1. Freestream preservation to machine zero (||R||_inf == 0.0)
// 2. Flux skew-symmetry F(qL, qR, n) == -F(qR, qL, -n)
// 3. Acoustic wave & Sod step advancement via SspRk2Integrator preserves total mass, momentum, energy to < 1e-13
```

```cpp
// s4_muscl_gate.cpp: verifies MusclReconstructor + VenkatakrishnanLimiter + RoeFlux + SspRk2Integrator
// 1. Linear profile reconstruction is exact on interior cells
// 2. Step jump with VenkatakrishnanLimiter(1.0) produces 0 new extrema (boundedness)
// 3. Smooth acoustic wave on N=32, 64 achieves observed L2 order p_obs >= 1.9
```

- [ ] **Step 2: Run build/test to verify they fail**

Run: `cmake --build build --target s2_s3_euler_gate s4_muscl_gate`
Expected: FAIL (missing headers/sources).

- [ ] **Step 3: Implement `flux/`, `recon/`, `bc/`, `terms/{inviscid,source,time}_term`, and `time/ssprk2_integrator` in 1-to-1 `.hpp`/`.cpp` files**

Extract the proven mathematical kernels from `s2_flux`, `s3_flux_kernel.hpp`, `s3_reconstruct.hpp`, `s3_residual.cpp`, and `s3_time.cpp` into the modular batch classes. Ensure `SteadyLocalTimeTerm` implements Tateishi Eq. (4.80) using `ws.face_spec_rad` and `mesh.cell_volume`.

- [ ] **Step 4: Run `s2_s3_euler_gate` and `s4_muscl_gate` to verify they pass**

Run: `cmake --build build --target s2_s3_euler_gate s4_muscl_gate && ctest --test-dir build -R "s2_s3_euler_gate|s4_muscl_gate" --output-on-failure`
Expected: PASS (both gates pass in < 5 seconds).

- [ ] **Step 5: Commit**

```bash
git add programs/include/rans/{flux,recon,bc,terms,time} programs/src/{flux,recon,bc,terms,time} programs/tests/gates/{s2_s3_euler_gate.cpp,s4_muscl_gate.cpp} programs/CMakeLists.txt
git commit -m "feat(flux,recon,bc,terms,time): modularize inviscid/MUSCL/BC/time components and add S2-S4 gates"
```

---

### Task 3: Viscosity/Turbulence Models (`model/`), Gradient (`grad/`), Viscous Term (`terms/`), LU-SGS (`time/`), Solver (`solver/`) & S5 Integration Gate

**Files:**
- Create: `programs/include/rans/model/molecular_viscosity.hpp`
- Create: `programs/src/model/molecular_viscosity.cpp`
- Create: `programs/include/rans/model/turbulence_model.hpp`
- Create: `programs/src/model/turbulence_model.cpp`
- Create: `programs/include/rans/grad/gradient_evaluator.hpp`
- Create: `programs/src/grad/gradient_evaluator.cpp`
- Create: `programs/include/rans/terms/viscous_term.hpp`
- Create: `programs/src/terms/viscous_term.cpp`
- Create: `programs/include/rans/time/lusgs_integrator.hpp`
- Create: `programs/src/time/lusgs_integrator.cpp`
- Create: `programs/include/rans/solver/equation_system.hpp`
- Create: `programs/src/solver/equation_system.cpp`
- Create: `programs/include/rans/solver/solver.hpp`
- Create: `programs/src/solver/solver.cpp`
- Modify: `programs/CMakeLists.txt`
- Test: `programs/tests/gates/s5_navier_gate.cpp`

**Interfaces:**
- Consumes: Task 1 & Task 2 interfaces.
- Produces:
  ```cpp
  namespace rans {
  class MolecularViscosity {
   public:
    virtual ~MolecularViscosity() = default;
    // Batch-evaluates cell viscosity mu[c] and thermal conductivity kappa[c] with zero inner-loop branches
    virtual void compute_cells(
        const IdealGas& gas, std::span<const Primitive> prim,
        std::span<double> mu_out, std::span<double> kappa_out) const = 0;
  };
  class ConstantViscosity : public MolecularViscosity {
   public:
    explicit ConstantViscosity(double mu0, double kappa_override = -1.0);
  };
  class SutherlandViscosity : public MolecularViscosity {
   public:
    SutherlandViscosity(double mu_ref = 1.716e-5, double T_ref = 273.15, double S = 110.4);
  };

  class TurbulenceModel {
   public:
    virtual ~TurbulenceModel() = default;
    virtual void compute_eddy_viscosity(
        const Mesh& mesh, const IdealGas& gas, std::span<const Primitive> prim,
        std::span<const double> grad_u, std::span<const double> mu_mol,
        std::span<double> mu_t_out, std::span<double> kappa_t_out) const = 0;
  };
  class LaminarModel : public TurbulenceModel { ... }; // sets mu_t = 0, kappa_t = 0

  class GradientEvaluator {
   public:
    virtual ~GradientEvaluator() = default;
    virtual void compute_gradients(
        const Mesh& mesh, std::span<const Primitive> prim,
        std::vector<double>& grad_u, std::vector<double>& grad_v,
        std::vector<double>& grad_w, std::vector<double>& grad_T) const = 0;
  };
  class LeastSquaresGradient : public GradientEvaluator { public: explicit LeastSquaresGradient(const Mesh& mesh); ... };

  class ViscousTerm {
   public:
    ViscousTerm(std::unique_ptr<GradientEvaluator> grad,
                std::unique_ptr<MolecularViscosity> mol_visc,
                std::unique_ptr<TurbulenceModel> turb_model);
    void accumulate(const Mesh& mesh, const IdealGas& gas, const StateField& states,
                    BoundarySet& bcs, ResidualWorkspace& ws);
  };

  class LusgsIntegrator : public TimeIntegrator {
   public:
    explicit LusgsIntegrator(double omega = 1.0);
    StepStatus step(const Mesh& mesh, const IdealGas& gas, EquationSystem& eq,
                    StateField& states, ResidualWorkspace& ws) override;
  };

  class Solver {
   public:
    Solver(const Mesh& mesh, const IdealGas& gas, EquationSystem eq,
           std::unique_ptr<TimeIntegrator> integrator);
    StepReport run(StateField& states, const StepControl& control);
  };
  } // namespace rans
  ```

- [ ] **Step 1: Write the failing S5 Navier-Stokes integration gate test (`programs/tests/gates/s5_navier_gate.cpp`)**

```cpp
// s5_navier_gate.cpp:
// 1. ConstantViscosity vs SutherlandViscosity batch evaluation & invalid parameter check
//    Verify Sutherland at T = 2 * T_ref matches mu_ref * 2^(1.5) * (T_ref + S) / (2*T_ref + S) to < 1e-15
// 2. Adiabatic NoSlipWallBc has exact Q_w == +0.0 and mass_flux == +0.0
// 3. Planar Couette flow with isothermal + adiabatic moving walls: exact quadratic temperature & shear stress tau_w = mu * U / H to < 1e-11
// 4. SteadySolver with LusgsIntegrator + SteadyLocalTimeTerm(cfl=8.0) on disturbed Couette/flat-plate mini-grid reduces residual monotonically
// 5. UniformTimeTerm + SspRk2Integrator satisfies closed-box viscous energy & momentum conservation to < 1e-12
```

- [ ] **Step 2: Run build/test to verify it fails**

Run: `cmake --build build --target s5_navier_gate`
Expected: FAIL (missing headers/sources).

- [ ] **Step 3: Implement `model/`, `grad/`, `terms/viscous_term`, `time/lusgs_integrator`, and `solver/` in 1-to-1 `.hpp`/`.cpp` files**

Implement `ConstantViscosity` and `SutherlandViscosity` in `molecular_viscosity.{hpp,cpp}`, `LeastSquaresGradient` in `gradient_evaluator.{hpp,cpp}`, viscous interior/boundary flux assembly in `viscous_term.{hpp,cpp}`, and `LusgsIntegrator` in `lusgs_integrator.{hpp,cpp}` consuming `SteadyLocalTimeTerm` (Tateishi Eq. 4.80) or `UniformTimeTerm`.

- [ ] **Step 4: Run all 4 integration gate tests to verify they pass**

Run: `cmake --build build --target s1_mesh_gate s2_s3_euler_gate s4_muscl_gate s5_navier_gate && ctest --test-dir build -L gate --output-on-failure`
Expected: PASS (`4/4` integration gates pass).

- [ ] **Step 5: Commit**

```bash
git add programs/include/rans/{model,grad,terms,time,solver} programs/src/{model,grad,terms,time,solver} programs/tests/gates/s5_navier_gate.cpp programs/CMakeLists.txt
git commit -m "feat(model,grad,viscous,lusgs,solver): add Constant/Sutherland viscosity, LUSGS with local dt, and s5_navier_gate"
```

---

### Task 4: Migrate Verification Cases (`tests/verification/`), Factory Main (`main/`), Visualization (`tools/`), and Clean Up Legacy Structure

**Files:**
- Create: `programs/main/flat_plate_main.cpp`
- Create: `programs/tests/verification/euler_verification.cpp`
- Create: `programs/tests/verification/navier_mms_verification.cpp`
- Create: `programs/tests/verification/blasius_verification.cpp`
- Create: `programs/tools/plot_verification.py`
- Modify: `programs/CMakeLists.txt`
- Delete: legacy `programs/tests/unit/*` and legacy verification sources inside `programs/src/` (`s3_verify.cpp`, `s3_identity.cpp`, `s5_verify.cpp`, `s5_blasius.cpp`, etc.) once the new targets replace them.

**Interfaces:**
- Consumes: All `rans::*` components from Tasks 1–3.
- Produces:
  - `flat_plate_main` executable in `programs/main/flat_plate_main.cpp` (factory assembly example supporting `--viscosity constant|sutherland`, `--flux roe|rusanov`, `--cfl`, `--steps`).
  - `euler_verification`, `navier_mms_verification`, `blasius_verification` executables in `programs/tests/verification/`.
  - `programs/tools/plot_verification.py` for plotting Blasius profiles / $C_f$ and MMS convergence from JSON outputs.

- [ ] **Step 1: Write the factory driver `programs/main/flat_plate_main.cpp` and verification drivers in `programs/tests/verification/`**

Assemble `FlatPlateGenerator`, `ConstantViscosity` / `SutherlandViscosity`, `LaminarModel`, `InviscidTerm`, `ViscousTerm`, `SteadyLocalTimeTerm`, and `LusgsIntegrator` in `flat_plate_main.cpp` and `blasius_verification.cpp`. Assemble `BoxMeshGenerator`, `AnalyticSourceTerm`, and `EquationSystem` in `navier_mms_verification.cpp`.

- [ ] **Step 2: Update `programs/CMakeLists.txt` to build `flat_plate_main`, the 4 `tests/gates/*` targets, and the 3 `tests/verification/*` targets, removing legacy `tests/unit/*` targets and `src/` verification files**

Verify that `programs/include/rans/` and `programs/src/` contain only 1-to-1 paired solver component files and zero verification harness files.

- [ ] **Step 3: Run full build, run all 4 Gate tests, and smoke-run `flat_plate_main` and `tests/verification/* --quick`**

Run:
```bash
cmake -S programs -B build
cmake --build build -j
ctest --test-dir build -L gate --output-on-failure
./build/flat_plate_main --steps 10
./build/blasius_verification --quick --out /tmp/blasius_quick.json
./build/navier_mms_verification --quick --out /tmp/mms_quick.json
```
Expected: All 4 gate tests PASS; `flat_plate_main` and quick verification runs exit 0 and emit valid JSON.

- [ ] **Step 4: Verify file organization rules (1-to-1 `.hpp`/`.cpp`, line counts, 3-item file headers)**

Run a quick check confirming every `.hpp` under `programs/include/rans/` has a matching `.cpp` under `programs/src/` and contains the 3 required header items (`① 役割`, `② 主な公開クラス`, `③ 対応する設計書`).

- [ ] **Step 5: Commit**

```bash
git add -A programs docs/architecture_design.md docs/refactoring_implementation_plan.md
git commit -m "refactor(rans): complete 5-directory modular solver restructuring and gate tests"
```
