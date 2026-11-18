# RANS_Solver システム構成・ファイル管理・テスト規約（設計決定記録）

> 本ドキュメントは、S1〜S5 のハードコード実装を解消し、立石（2015）博士論文 第4章の有限体積法定式化に整合する「部品組み立て型（モジュラー）CFDソルバー」へ再構成するための設計正本である。議論の進行に伴い随時更新する。

---

## 1. 基本思想：工場（Factory / Assembly）としてのソルバー

本ソルバーは、個別の検証問題（Blasius, MMS 等）や実機問題（翼列・タービン等）を解くロジックをソルバー内部にハードコードしない。
- **`include/` + `src/`** は、PCパーツ（GPU・CPU・メモリ）のように統一された API を持つ**交換可能な部品群（コンポーネント）**を提供する。
- **`main/`**（実問題解析）および **`tests/`**（検証・Gateテスト）は、それらの部品を選択・配線して1つの物理モデル／解析ケースを組み立てる**工場（ドライバ）**として機能する。

---

## 2. ファイル管理規約

`programs/` 配下を以下の **5つのトップディレクトリ** に整理する。

```text
programs/
├── include/          # 公開ヘッダ (.hpp) — src/ と 1対1対応
│   └── rans/
│       ├── mesh/     # 内部統一メッシュ表現 + 外部フォーマット変換アダプタ API
│       ├── core/     # 保存量 (Conservative), 原始変数/変換, 物性 (Gas), Field
│       ├── terms/    # 基礎方程式の各項 (Inviscid, Viscous, Source, Time)
│       ├── flux/     # リーマンソルバ部品 (Roe, Rusanov, 将来: AUSM, SHUS 等)
│       ├── recon/    # MUSCL再構成 + 制限関数部品 (Venkatakrishnan, Minmod, VanAlbada 等)
│       ├── bc/       # 境界条件部品 (SlipWall, NoSlipWall, Inflow, Outflow, Periodic 等)
│       ├── time/     # 時間進行・陰解法部品 (LUSGS, TCPGS/MFGS, ExplicitRK 等)
│       ├── model/    # 乱流モデル部品 (Laminar, 将来: SA, SST 等)
│       └── solver/   # 項と時間進行法を束ねる Solver / Pipeline
├── src/              # 実装 (.cpp) — include/ と 1対1対応（1ファイル 400〜500行目安）
├── main/             # 実問題の物理モデル組み立て・実行入口（翼列、円柱周り等）
├── tests/            # 検証プロジェクト（各Stepの統合Gateテスト、Blasius, MMS 等の検証解析）
└── tools/            # 解析結果の可視化・後処理用 Python スクリプト、Notebook 等
```

### コーディング・ファイル規約
1. **1対1対応**: `include/rans/<subdir>/<name>.hpp` と `src/<subdir>/<name>.cpp` を原則 1対1 に対応させる。
2. **1ファイル1責務・行数目安**: 1ファイルあたり **400〜500行以内** を目安とし、肥大化する場合は責務ごとに分割する。ファイル名は簡潔にし、中身と一致させる。
3. **ファイル冒頭ヘッダ規約**: すべての `.hpp` / `.cpp` の冒頭コメントに以下の3点を明記する：
   - **① 役割（Role）**: このファイルが担う単一の責務
   - **② 主な公開クラス・関数・数式（Public API & Equations）**: 実装するクラス／関数と対応する離散化式・数式
   - **③ 対応する設計書セクション（Design Reference）**: 本設計書または立石博論（第3章・第4章）・各Stage設計書の該当節

---

## 3. テスト規約

1. **「プログラム実装の正しさ」と「数値的達成目標（収束・ベンチマーク閾値）」の分離**
   - ソルバー部品が正しく連動・計算できるかの検証（プログラムテスト）と、長時間計算や格子収束による物理ベンチマーク達成度（数値目標）を切り分ける。
2. **統合 Gate テスト主軸（単体テスト肥大化の回避）**
   - 細かい単体テストを大量に常設して保守・検証コストを増大させることはしない。
   - 各 Step（S1〜S5等）の**全機能が連動して初めて PASS になる「1つの統合 Gate テスト」**を主軸として置く。
   - 統合 Gate テストが FAIL した場合にのみ、該当箇所を切り出して局所的に検証・修正する。
3. **検証用解析ケース（Blasius, MMS, Euler V1〜V7 等）の配置**
   - これまで `src/` 内にハードコードされていた `s5_blasius.cpp`, `s5_verify.cpp`, `s3_verify.cpp` 等の検証ケースはすべて **`tests/` 配下の検証プログラム**（部品を組み立てて実行するテストドライバ）へ移動する。

---

## 4. システム構造（立石博論 第4章との対応）

`obsidian_ryu` 内の立石敦 博士論文（2015年度）第4章「4.1 流体の数値解析法」の定式化に倣い、有限体積法の基礎方程式を以下の構造で部品化する：

$$
\Delta V_i \frac{\partial \hat{Q}_i}{\partial t} + R_{\text{inviscid}}(\hat{Q}) - R_{\text{viscous}}(\hat{Q}) - \Delta V_i \hat{S}_i(\hat{Q}) = 0
$$

```mermaid
flowchart TB
    subgraph Input["1. メッシュ入力・変換部品 (mesh/)"]
        CGNS["CGNS Reader (S1)"]
        BoxGen["構造格子/平板 Generator"]
        FutureMesh["将来: SU2 / Plot3D Reader"]
        InternalMesh["内部統一メッシュ (rans::Mesh)<br/>セル体積 ΔV, 面法線ベクトル ΔS, 接続, 境界パッチ"]
        CGNS --> InternalMesh
        BoxGen --> InternalMesh
        FutureMesh -.-> InternalMesh
    end

    subgraph State["2. 状態量・物性 (core/)"]
        Cons["保存量フィールド Q = (ρ, ρu, ρv, ρw, ρE, [ρν̃...])"]
        VarTrans["変数変換・EOS (Primitive ⇔ Conservative, Jacobian Γ)"]
        Cons <--> VarTrans
    end

    subgraph Equation["3. 基礎方程式の各項 (terms/) — 立石博論 4.1節"]
        direction TB
        InvTerm["非粘性流束項 (InviscidTerm)<br/>4.1.2節"]
        ViscTerm["粘性・拡散流束項 (ViscousTerm)<br/>4.1.3節"]
        SrcTerm["外力・生成項 (SourceTerm)<br/>MMS源項 / 将来: MRF遠心・コリオリ(S8)"]
        BCTerm["境界条件モジュール (BoundaryCondition)<br/>4.1.7節: Slip, NoSlip(断熱/等温), Inflow/Outflow, Periodic"]
    end

    subgraph Pluggable["4. 交換可能な計算スキーム部品 (flux/, recon/, model/)"]
        FluxAPI["数値流束 API (InviscidFlux)<br/>現在: Roe, Rusanov<br/>将来枠: AUSM, SHUS, SLAU"]
        ReconAPI["MUSCL補間 + 制限関数 API (SlopeLimiter)<br/>現在: Upwind4, Venkatakrishnan, None<br/>将来枠: Minmod, VanAlbada, Superbee"]
        GradAPI["空間勾配 API (Gradient)<br/>最小二乗法 / Green-Gauss"]
        MolViscAPI["分子粘性 API (MolecularViscosity)<br/>固定粘性 (Constant) / サザーランド則 (Sutherland)"]
        TurbAPI["乱流・渦粘性閉包 API (TurbulenceModel)<br/>現在: Laminar (S5)<br/>将来枠: SA (S6), k-ω SST 等 (4.1.6節)"]
    end

    FluxAPI --> InvTerm
    ReconAPI --> InvTerm
    GradAPI --> ViscTerm
    MolViscAPI --> ViscTerm
    TurbAPI --> ViscTerm
    TurbAPI --> SrcTerm

    subgraph TimeInt["5. 時間進行・陰解法部品 (time/) — 4.1.1 / 4.1.5節"]
        TimeAPI["時間進行 API (TimeIntegrator)<br/>・陰解法 (基本): LU-SGS (現在) / 将来枠: TCPGS(MFGS), 対角化ADI, Newton-GMRES<br/>・時間微分(時間項): 定常疑似時間 / Euler陰解法 / BDF2 / BDF3<br/>・陽解法: SSP-RK2"]
    end

    InternalMesh --> Equation
    State --> Equation
    BCTerm --> Equation
    Equation -->|"残差 R(Q) & 近似ヤコビアン情報"| TimeAPI
    TimeAPI -->|"ΔQ 更新"| Cons

    subgraph Factory["6. 組み立て工場 (main/ および tests/)"]
        MainApp["main/ : 実機・応用解析ドライバ"]
        TestApp["tests/ : 検証ドライバ (Blasius, MMS, 統合Gate)"]
    end

    Factory ==>|"部品を選択・配線"| Input
    Factory ==>|"部品を選択・配線"| Pluggable
    Factory ==>|"部品を選択・配線"| TimeInt
```

### 4.2 無駄な `if` 分岐を排除する「いいとこ取り」設計（Batch-Loop Polymorphism）

着脱可能な部品設計において、**面ループ・セルループの内側で毎回 `if (scheme == ...)` や仮想関数 `virtual eval_face(...)` を呼ぶ設計は採用しない**（分岐予測ミス・インライン展開阻害により計算負荷が増大するため）。

代わりに、**「部品の選択（仮想関数ディスパッチ）はループの外側（1ステップに1回）で行い、全セル・全面のループ自体は各部品の `.cpp` 内部で一気に回す」** バッチ処理型インターフェースを採用する。

```mermaid
sequenceDiagram
    participant Main as main / tests (工場)
    participant Solver as Solver / InviscidTerm
    participant Recon as VenkatakrishnanLimiter (.cpp)
    participant Flux as RoeFlux (.cpp)

    Note over Main,Flux: 【初期化時 (1回だけ)】部品オブジェクトを生成して配線
    Main->>Solver: set_limiter(make_unique<VenkatakrishnanLimiter>(K))
    Main->>Solver: set_inviscid_flux(make_unique<RoeFlux>())

    Note over Main,Flux: 【各タイムステップ (1ステップに1回だけ仮想呼び出し)】
    Solver->>Recon: reconstruct_all_faces(mesh, prim, grad, qL, qR)
    Note right of Recon: .cpp 内部で全内面ループを実行<br/>ループ内の if 分岐・仮想関数 = 0回<br/>(インライン展開 & OpenMP/SIMD最適化)
    Solver->>Flux: compute_all_faces(mesh, gas, qL, qR, residual, spec_rad)
    Note right of Flux: .cpp 内部で全内面ループを実行<br/>ループ内の if 分岐・仮想関数 = 0回<br/>(roe_kernel が完全インライン展開)
```

### 4.3 `main/`（工場）での組み立てコードの具体イメージ

```cpp
// main/flat_plate_blasius.cpp （または tests/s5/blasius_case.cpp）のイメージ
#include "rans/mesh/flat_plate_generator.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/model/constant_viscosity.hpp"
#include "rans/model/sutherland_viscosity.hpp"
#include "rans/model/laminar_model.hpp"
#include "rans/recon/muscl_reconstructor.hpp"
#include "rans/recon/venkatakrishnan_limiter.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/grad/least_squares_gradient.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/bc/boundary_set.hpp"
#include "rans/time/lusgs_integrator.hpp"
#include "rans/solver/steady_solver.hpp"

int main() {
  using namespace rans;

  // 1. メッシュ部品の選択（CGNS読込部品 or 平板生成部品 → 内部統一 Mesh へ変換）
  Mesh mesh = FlatPlateGenerator({.nx = 64, .ny = 48, .L = 0.3048, ...}).build();

  // 2. 物性・粘性モデル部品の選択（ConstantViscosity または SutherlandViscosity）
  IdealGas gas(/*gamma=*/1.4, /*R=*/287.05, /*Pr=*/0.72);
  auto mol_visc = std::make_unique<ConstantViscosity>(/*mu0=*/1.8e-5);
  // サザーランド則を使う場合:
  // auto mol_visc = std::make_unique<SutherlandViscosity>(/*mu_ref=*/1.716e-5, /*T_ref=*/273.15, /*S=*/110.4);
  auto turb_model = std::make_unique<LaminarModel>(); // S6以降で SpalartAllmarasModel 等に差替可能

  // 3. 空間離散化（基礎方程式の各項）の部品組み立て
  auto inviscid = std::make_unique<InviscidTerm>(
      std::make_unique<MusclReconstructor>(std::make_unique<VenkatakrishnanLimiter>(/*K=*/1.0)),
      std::make_unique<RoeFlux>() // RusanovFlux, 将来は ShusFlux 等に1行で差替可能
  );
  auto viscous = std::make_unique<ViscousTerm>(
      std::make_unique<LeastSquaresGradient>(mesh),
      std::move(mol_visc),
      std::move(turb_model)
  );

  // 4. 境界条件部品の配線
  BoundarySet bcs;
  bcs.add("inflow",   std::make_unique<SubsonicInflowBc>(inflow_state));
  bcs.add("outflow",  std::make_unique<SubsonicOutflowBc>(p_back));
  bcs.add("farfield", std::make_unique<FarfieldBc>(inflow_state));
  bcs.add("symmetry", std::make_unique<SlipWallBc>());
  bcs.add("plate",    std::make_unique<NoSlipWallBc>(WallThermal::Adiabatic()));

  // 5. 時間進行法（陰解法）部品の選択
  auto integrator = std::make_unique<LusgsIntegrator>(/*cfl=*/8.0);

  // 6. ソルバーへ配線して実行
  SteadySolver solver(mesh, gas, std::move(inviscid), std::move(viscous),
                      /*source=*/nullptr, std::move(bcs), std::move(integrator));

  FieldField Q = initialize_freestream(mesh, gas, inflow_state);
  SolveReport report = solver.run(Q, {.max_steps = 100000, .residual_tol = 1e-8});
  return 0;
}
```

---

## 5. 「今回の作業範囲」と「将来の方針（今回は枠組みのみ）」の切り分け

| カテゴリ | 今回の作業で実装・移行するもの（S1〜S5 リファクタリング） | 今後の拡張として API・枠組みのみ用意し今回は実装しないもの |
|---|---|---|
| **ディレクトリ・ファイル構造** | `include/rans/`, `src/`, `main/`, `tests/`, `tools/` の5分割構築、1ファイル400〜500行分割、冒頭ヘッダ3項目の付与 | — |
| **メッシュ管理 (`mesh/`)** | 内部統一メッシュ `rans::Mesh` の定義。既存 S1 CGNS リーダー変換部品と、直交箱・平板メッシュ生成部品を同じ `rans::Mesh` 出力に統一 | `.su2` リーダー（S9）、Plot3D リーダー（S7）、移動格子 GCL メトリック時間項（立石 4.1.1） |
| **保存量・変数変換 (`core/`)** | 5成分保存量 $Q=(\rho, \rho u, \rho v, \rho w, \rho E)$、原始変数 $q=(p, u, v, w, T)$ との相互変換、理想気体 EOS | 乱流スカラー追加時の可変長/拡張保存量対応（S6〜）、低マッハ前処理変換行列 $\Gamma$（立石 4.1.4） |
| **分子粘性モデル (`model/`)** | `MolecularViscosity` 抽象 API と、**固定粘性 (`ConstantViscosity`)** および **サザーランド則 (`SutherlandViscosity`)** の両方を実装 | 多成分気体や温度多項式粘性モデル |
| **非粘性流束部品 (`flux/`)** | `InviscidFlux` 抽象 API（配列一括処理）と、既存の **Roe**, **Rusanov**,（診断用 Central）の部品化 | **SHUS**, **Low-speed SHUS / SLAU**, **AUSM** 系の具体実装（クラス枠のみ用意可） |
| **MUSCL・制限関数 (`recon/`)** | `SlopeLimiter` 抽象 API（配列一括処理）と、既存の **1次風上**, **Upwind4**, **MUSCL2 + Venkatakrishnan / 制限なし** の部品化 | **Minmod**, **Van Albada**（立石 4.1.2 Eq.4.25）, **Superbee** 等の追加リミッタ実装 |
| **粘性流束・勾配 (`terms/`, `grad/`)** | `ViscousTerm` と最小二乗勾配・壁面法線勾配の部品化（`rans::Mesh` 上で動作） | 非直交歪み格子向け高次補正、乱流拡散項（S6〜） |
| **外力・生成項 (`terms/`)** | `SourceTerm` 抽象 API と、任意の関数/ラムダを与えられる汎用ソース部品（MMS 等で使用） | 回転座標系（MRF）遠心・コリオリ源項部品（S8）、乱流生成・消散項（S6） |
| **時間項・時間進行法 (`time/`)** | `TimeIntegrator` 抽象 API と、既存の **LU-SGS 陰解法**（定常疑似時間）および **SSP-RK2 陽解法** の部品化 | **TCPGS (MFGS)** 陰解法（立石 4.1.5）、非定常 Dual-Time Stepping（BDF2/BDF3）、ブロック陰解法 |
| **検証・テスト (`tests/`)** | Blasius (`blasius`), MMS (`mms`), Euler検証等を `src/` から剥がして `tests/` 側の組み立てプログラムに移行。S1〜S5 の統合 Gate テスト整備 | S5 の未達項目（Blasius `1e-8` 定常収束・A-04a 基準見直し）の数値チューニング（※リファクタ完了後に実施） |

---

## 6. コア部品のクラス設計詳細（Mermaid クラス図）

### 6.1 内部統一メッシュ (`rans::Mesh`) と境界パッチ構造

面や境界のループ内で `if (is_boundary)` や `if (bc_type == ...)` の分岐を一切発生させないため、内部メッシュ `rans::Mesh` は以下のデータレイアウトを持つ：
1. **内面（Interior Faces）と境界面（Boundary Faces）の分離格納**
2. **境界パッチ（`BoundaryPatch`）単位での面インデックス配列の保持**（各 `BoundaryCondition` 部品は担当パッチの面配列だけをループする）

```mermaid
classDiagram
    class MeshBuilder {
        <<interface>>
        +build() Mesh
    }
    class CgnsMeshReader {
        +CgnsMeshReader(path, bc_map)
        +build() Mesh
    }
    class BoxMeshGenerator {
        +BoxMeshGenerator(BoxSpec)
        +build() Mesh
    }
    class FlatPlateGenerator {
        +FlatPlateGenerator(FlatPlateSpec)
        +build() Mesh
    }

    class Mesh {
        +int64 n_cells
        +int64 n_interior_faces
        +int64 n_boundary_faces
        +vector~double~ cell_volume
        +vector~double~ cell_inv_volume
        +vector~Vec3~ cell_centroid
        +vector~double~ cell_h
        +vector~FaceGeom~ faces
        +vector~BoundaryPatch~ patches
        +vector~PeriodicPair~ periodic_pairs
    }

    class BoundaryPatch {
        +string name
        +vector~int64~ face_ids
    }

    MeshBuilder <|.. CgnsMeshReader
    MeshBuilder <|.. BoxMeshGenerator
    MeshBuilder <|.. FlatPlateGenerator
    MeshBuilder --> Mesh : creates
    Mesh *-- BoundaryPatch
```

### 6.2 基礎方程式の4項（立石博論 4.1節）と時間進行ソルバの連携

立石博論 4.1.1〜4.1.5節に基づき、基礎方程式を **①非粘性流束項、②粘性流束項、③外力・生成項、④時間項** の4つに分割する。
また、陰解法（LU-SGS や将来の TCPGS/MFGS）がどの項の組み合わせでもそのまま動作するよう、空間項は **「陽的残差 $\mathbf{R}_i$」** と **「陰解法用の面スペクトル半径 $\lambda_f$（または対角寄与 $D_i$）」** を `ResidualWorkspace` に蓄積する設計とする。

```mermaid
classDiagram
    class ResidualWorkspace {
        +vector~Flux5~ residual
        +vector~double~ face_spec_rad
        +vector~double~ cell_diag_add
        +clear()
    }

    class InviscidTerm {
        -unique_ptr~Reconstructor~ recon_
        -unique_ptr~InviscidFlux~ flux_
        +accumulate(Mesh, IdealGas, StateField, ResidualWorkspace)
    }

    class ViscousTerm {
        -unique_ptr~GradientEvaluator~ grad_
        -unique_ptr~MolecularViscosity~ mol_visc_
        -unique_ptr~TurbulenceModel~ turb_model_
        +accumulate(Mesh, IdealGas, StateField, ResidualWorkspace)
    }

    class SourceTerm {
        <<interface>>
        +accumulate(Mesh, IdealGas, StateField, ResidualWorkspace)
    }

    class TimeTerm {
        <<interface>>
        +accumulate_rhs_and_diag(Mesh, IdealGas, StateField_curr, StateField_old, ResidualWorkspace)
    }
    class SteadyLocalTimeTerm {
        +double cfl
        +accumulate_rhs_and_diag(...)
        %% 立石 4.1.5節 式(4.80) 局所時間刻み法: a_{n+1,c} = ΔV_c / Δt_c
    }
    class UniformTimeTerm {
        +double cfl_or_fixed_dt
        +accumulate_rhs_and_diag(...)
    }
    class Bdf2TimeTerm {
        <<future>>
        +accumulate_rhs_and_diag(...)
    }

    class TimeIntegrator {
        <<interface>>
        +step(Mesh, IdealGas, EquationSystem, StateField, StepControl) StepStatus
    }
    class LusgsIntegrator {
        +step(...) StepStatus
    }
    class SspRk2Integrator {
        +step(...) StepStatus
    }
    class TcpgsIntegrator {
        <<future: 立石 4.1.5>>
        +step(...) StepStatus
    }

    InviscidTerm --> ResidualWorkspace : R_inv, λ_inv
    ViscousTerm --> ResidualWorkspace : R_visc, λ_visc
    SourceTerm --> ResidualWorkspace : R_src, D_src
    TimeTerm <|-- SteadyLocalTimeTerm
    TimeTerm <|-- UniformTimeTerm
    TimeTerm <|-- Bdf2TimeTerm
    TimeTerm --> ResidualWorkspace : R_time, a_{n+1,c} = ΔV_c/Δt_c
    TimeIntegrator <|-- LusgsIntegrator
    TimeIntegrator <|-- SspRk2Integrator
    TimeIntegrator <|-- TcpgsIntegrator
    TimeIntegrator ..> ResidualWorkspace : uses R & diag to solve ΔQ
```

#### 立石博論 4.1.5節「局所時間刻み法」式(4.80) との対応
立石博論 4.1.1節 式(4.5) のメトリクス関係 $\frac{1}{J} = \Delta V_c,\; \frac{1}{J}\nabla \xi_i = \Delta \mathbf{S}_f$ を用いると、立石 4.1.5節 式(4.80) の局所時間刻み幅：

$$
\Delta t_c = \min_{i=1,2,3}\left(\frac{\mathrm{CFL}}{|V_i| + c\sqrt{\xi_{i,k}\xi_{i,k}}}\right) = \min_{f \in \text{faces}(c)} \left(\frac{\mathrm{CFL} \cdot \Delta V_c}{|\mathbf{v}_c \cdot \Delta \mathbf{S}_f| + c_c |\Delta \mathbf{S}_f|}\right) = \min_{f \in \text{faces}(c)} \left(\frac{\mathrm{CFL} \cdot \Delta V_c}{\lambda_{\text{inv},f}}\right)
$$

は、`Mesh` のセル体積 $\Delta V_c$・面積ベクトル $\Delta \mathbf{S}_f$（および `ResidualWorkspace` に計算済みの対流スペクトル半径 $\lambda_{\text{inv},f}$）だけから直接求まる。
これを `SteadyLocalTimeTerm` 部品が各セルの陰解法対角項 `cell_diag_add[c]`（式(4.71)・(4.77) の $a_{n+1}$）に $\Delta V_c / \Delta t_c$ として加算することで、LU-SGS でも将来の TCPGS でもまったく同じ仕組みで局所時間刻み法が動作する。

---

## 7. 具体的なファイル分割一覧（`include` / `src` 1対1対応・400〜500行目安）

これまで `src/s3_euler/s3_verify.cpp`（1,691行）や `src/s5_navier/s5_verify.cpp`（2,274行）、`src/s5_navier/s5_blasius.cpp`（2,354行）など `src/` に混在していた検証ケースコードをすべて `tests/` へ分離し、`include/rans/` と `src/` には **1ファイル1責務（200〜450行目安）・完全1対1対応** の部品のみを配置する。

### 7.1 `include/rans/` および `src/`（1対1ペア一覧）

| モジュール | ヘッダ (`include/rans/...`) | 実装 (`src/...`) | 単一の責務（目安行数） |
|---|---|---|---|
| **core** | `core/state.hpp` | `core/state.cpp` | 保存量 `Conservative` $\hat{Q}$・原始変数 `Primitive` $q$・相互変換と物理的許容性検査（~250行） |
| | `core/ideal_gas.hpp` | `core/ideal_gas.cpp` | 理想気体物性 `IdealGas` ($\gamma, R, c_p, c_v, \mathrm{Pr}$) と状態方程式（~150行） |
| | `core/workspace.hpp` | `core/workspace.cpp` | `ResidualWorkspace`（残差配列 $\mathbf{R}_i$、面スペクトル半径 $\lambda_f$、対角寄与 $D_i$）とノルム計算（~200行） |
| **mesh** | `mesh/mesh.hpp` | `mesh/mesh.cpp` | 内部統一メッシュ `rans::Mesh`（$\Delta V, \Delta \mathbf{S}$, 内面/境界面分離, `BoundaryPatch`, 隣接距離）と検査（~350行） |
| | `mesh/cgns_reader.hpp` | `mesh/cgns_reader.cpp` | CGNS メッシュ読込・幾何計算・`rans::Mesh` への変換アダプタ（~450行） |
| | `mesh/box_generator.hpp` | `mesh/box_generator.cpp` | 直交構造格子（Box）から `rans::Mesh` を生成する部品（~250行） |
| | `mesh/flat_plate_generator.hpp` | `mesh/flat_plate_generator.cpp` | 平板境界層用ストレッチ格子（NASA $\eta$ 分布含む）から `rans::Mesh` を生成する部品（~250行） |
| **model** | `model/molecular_viscosity.hpp` | `model/molecular_viscosity.cpp` | `MolecularViscosity` API ＋ `ConstantViscosity`（固定）＋ `SutherlandViscosity`（サザーランド則）（~200行） |
| | `model/turbulence_model.hpp` | `model/turbulence_model.cpp` | `TurbulenceModel` API ＋ `LaminarModel`（※S6で `spalart_allmaras.{hpp,cpp}` を追加）（~150行） |
| **recon** | `recon/slope_limiter.hpp` | `recon/slope_limiter.cpp` | `SlopeLimiter` API ＋ `NoLimiter`, `VenkatakrishnanLimiter`（※将来枠: `Minmod`, `VanAlbada`）（~250行） |
| | `recon/reconstructor.hpp` | `recon/reconstructor.cpp` | `Reconstructor` API ＋ `FirstOrder`, `Upwind4`, `MusclReconstructor`（面一括補間）（~400行） |
| **flux** | `flux/inviscid_flux.hpp` | `flux/inviscid_flux.cpp` | `InviscidFlux` API（面一括評価）＋ 共通スペクトル半径（※将来枠: `AusmFlux`, `ShusFlux` 宣言）（~150行） |
| | `flux/rusanov_flux.hpp` | `flux/rusanov_flux.cpp` | `RusanovFlux`（および診断用 `CentralFlux`）の面一括ループ実装（~250行） |
| | `flux/roe_flux.hpp` | `flux/roe_flux.cpp` | `RoeFlux`（Roe FDS + エントロピー修正）の面一括ループ実装（~300行） |
| **grad** | `grad/gradient_evaluator.hpp` | `grad/gradient_evaluator.cpp` | `GradientEvaluator` API ＋ `LeastSquaresGradient`（セル最小二乗勾配・壁面法線勾配）（~350行） |
| **bc** | `bc/boundary_condition.hpp` | `bc/boundary_condition.cpp` | `BoundaryCondition` API ＋ `BoundarySet`（パッチ別境界条件の管理・一括適用）（~200行） |
| | `bc/wall_bc.hpp` | `bc/wall_bc.cpp` | `SlipWallBc`, `NoSlipWallBc`（断熱・等温・移動壁、壁面応力・熱流束計測）（~350行） |
| | `bc/farfield_bc.hpp` | `bc/farfield_bc.cpp` | `SubsonicInflowBc`, `SubsonicOutflowBc`, `FarfieldBc`（リーマン不変量特性境界）（~300行） |
| **terms** | `terms/inviscid_term.hpp` | `terms/inviscid_term.cpp` | `InviscidTerm`（再構成＋非粘性流束の呼び出しと残差・$\lambda_{\text{inv}}$ 蓄積）（~250行） |
| | `terms/viscous_term.hpp` | `terms/viscous_term.cpp` | `ViscousTerm`（勾配＋粘性モデル＋粘性・熱拡散流束の計算と残差・$\lambda_{\text{visc}}$ 蓄積）（~350行） |
| | `terms/source_term.hpp` | `terms/source_term.cpp` | `SourceTerm` API ＋ `AnalyticSourceTerm`（※S8で `mrf_source_term.{hpp,cpp}` を追加）（~150行） |
| | `terms/time_term.hpp` | `terms/time_term.cpp` | `TimeTerm` API ＋ `SteadyLocalTimeTerm`（立石 式(4.80)）＋ `UniformTimeTerm`（~200行） |
| **time** | `time/time_integrator.hpp` | `time/time_integrator.cpp` | `TimeIntegrator` API ＋ `StepControl`, `StepReport`（~150行） |
| | `time/lusgs_integrator.hpp` | `time/lusgs_integrator.cpp` | `LusgsIntegrator`（LU-SGS 前進・後退スイープ陰解法 ※将来 `tcpgs_integrator` 追加可）（~400行） |
| | `time/ssprk2_integrator.hpp` | `time/ssprk2_integrator.cpp` | `SspRk2Integrator`（陽的 SSP-RK2 時間積分）（~250行） |
| **solver** | `solver/equation_system.hpp` | `solver/equation_system.cpp` | `EquationSystem`（4つの項＋境界条件を束ねて `ResidualWorkspace` を評価）（~250行） |
| | `solver/solver.hpp` | `solver/solver.cpp` | `Solver`（反復ループ制御、収束判定、保存則会計、進捗出力）（~300行） |

### 7.2 ファイル冒頭ヘッダテンプレート（全 `.hpp` / `.cpp` 共通規約）

```cpp
// ============================================================================
// ① 役割 (Role):
//    非粘性数値流束における Roe の近似リーマンソルバ (FDS) の面一括評価を行う部品。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::RoeFlux : InviscidFlux
//    - compute_faces(): F_{1/2} = 1/2 (F(Q_L) + F(Q_R) - |A_Roe| (Q_R - Q_L))
//      および対流スペクトル半径 λ_inv = |v_n| + c ΔS の一括計算
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, §6.2
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2 (非粘性項の評価)
// ============================================================================
```

---

## 8. `main/`, `tests/`, `tools/` の構成と統合 Gate テスト設計

「プログラム実装が正しく連動しているかのテスト（Gate）」と「長時間・多格子の数値目標検証（Verification）」を明確に分離する。

```mermaid
flowchart LR
    subgraph Tests["programs/tests/ の2層構造"]
        direction TB
        subgraph Gates["1. 統合 Gate テスト (tests/gates/) — 実装正しさの主軸"]
            G1["s1_mesh_gate.cpp<br/>CGNS読込・Box生成 → rans::Mesh<br/>体積閉合・境界パッチ・接続の一貫性"]
            G23["s2_s3_euler_gate.cpp<br/>EOS + Roe/Rusanov + BC + SSP-RK2<br/>一様流保持・保存則・対称性の連動検証"]
            G4["s4_muscl_gate.cpp<br/>MUSCL + Venkatakrishnan + Euler<br/>高次再構成・極値有界性の連動検証"]
            G5["s5_navier_gate.cpp<br/>Viscous(固定/Sutherland) + 勾配 + 壁面BC<br/>+ LU-SGS(局所時間刻み) の全機能連動検証"]
        end

        subgraph Verif["2. 数値目標・物理検証プロジェクト (tests/verification/)"]
            V_Euler["euler_verification.cpp<br/>(旧 s3_verify.cpp: V1〜V7 格子収束)"]
            V_Mms["navier_mms_verification.cpp<br/>(旧 s5_verify.cpp: MMS・Couette/Poiseuille)"]
            V_Blas["blasius_verification.cpp<br/>(旧 s5_blasius.cpp: Blasius 平板境界層)"]
        end
    end

    subgraph Main["programs/main/ — 実問題組み立て工場"]
        M1["flat_plate_main.cpp<br/>(層流平板解析の標準組み立てプログラム)"]
    end

    subgraph Tools["programs/tools/ — 可視化・後処理"]
        T1["plot_blasius.py / plot_convergence.py<br/>(結果JSON/CSVの可視化スクリプト)"]
    end
```

### テスト運用の原則
1. **統合 Gate テスト (`tests/gates/`) を唯一の常設プログラムテストとする**:
   - 各 Step（S1, S2+S3, S4, S5）につき **1つの統合 Gate テスト実行ファイル** を置く。
   - その Step のすべての部品を実際に工場形式で組み立てて動かし、**全機能が正しく連動したときのみ PASS** となる（数秒で実行完了）。
   - 従来の20個以上の細かい単体テスト群（`tests/unit/*`）は廃止・統合し、テスト保守コストを最小化する。
   - Gate テストが FAIL した場合は、失敗したチェック項目から該当部品だけを特定して局所デバッグ・修正を行う。
2. **数値検証プロジェクト (`tests/verification/`)**:
   - Blasius 境界層や MMS 格子収束など、数値的な到達目標（`1e-8` 定常収束や観測次数 $p_{\text{obs}}$）を測るハーネスは `src/` から完全に剥がし、`tests/verification/` 下の独立した検証プログラムとして配置する。



