# 非構造格子対応 v1（メッシュ種別フラグ・Upwind4 fail-fast・recon 既定化・MUSCL Gate）Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `Mesh::structured` フラグを正本として非構造メッシュを判定できるようにし、Upwind4 × 非構造を fail-fast（例外）化し、recon 未指定時の既定をメッシュ種別で選ぶヘルパを共通化し、非構造 HEXA_8 手組み格子で再構成部品の安全性を検査する Gate を通す。

**Architecture:** 設計書案 A（ビルダが真実を持つフラグ）でヒューリスティック検出を排除する。ガードは `Upwind4Reconstructor::reconstruct_faces` 入口の 1 回だけ（全経路・全ドライバに同じ保証、面・セルループ内分岐ゼロ方針を維持）。recon 既定選択は新設 `recon_factory` ヘルパに集約し、`flat_plate_main` と将来の非構造ドライバが同じ入口を使う。MUSCL（LS 勾配＋実幾何 r）は既存部品をそのまま非構造既定に昇格させ、Gate のみ新設する。

**Tech Stack:** C++20（`rans::`）、既存 `rans_solver_lib`、Gate は `int main` + `GATE_CHECK` 様式（`s6_scalar_recon_gate.cpp` に倣う）、CMake 明示列挙。

**Spec:** `docs/superpowers/specs/2026-11-26-unstructured-mesh-support-design.md`（承認済み。v1 = §7.1〜§7.4、Builder decisions = §10、進め方 = §11）。**v2（§7.5 Line-SGS 検出緩和）は本計画の対象外。`line_sgs_preconditioner.*` には一切触れない。**

## Global Constraints

- 構造格子の既定構成（S3/S4/S5 の受入・ビット一致）は不変。`flat_plate_main` の `--recon` 未指定は構造格子で従来どおり `upwind4`（JSON の `"recon"` フィールドも `"upwind4"` のまま）。
- 面・セルループ内に `if` 分岐を作らない（AGENTS §4）。ガードはメソッド入口 1 回のみ。
- AGENTS 規約: `.hpp`/`.cpp` 1対1・1 ファイル 400〜500 行以内・冒頭 3 項目ヘッダ（①役割 ②主な公開 API・数式 ③対応する設計書セクション）。
- `datasets/`・`results/` は Git 登録禁止（`git add -f` 禁止）。`results/S6/unstructured_recon.json` はディスク保存のみ。
- コミットメッセージ・コメントは自然な日本語（中国語混入なし）。
- 検証コマンド（全 Task 共通）: `bash programs/tools/scripts/build.sh` → `uvx --from cmake ctest --test-dir build --output-on-failure`（Task 1 で 16 → **17 件**、以降 17/17 を維持）→ `bash programs/tools/scripts/test_python.sh -q`。
- 失敗・skip を pass にしない。Gate を通さないまま次の Task へ進まない。

## Review Focus

1. **非構造 + Upwind4 の直接呼び出し**: ドライバを経由せず `Upwind4Reconstructor` を呼んでも `SolverError(InvalidParameter)` で中断し、face state が 1 つも書かれないこと（Task 2 で固定）。
2. **構造格子の既定無変更**: `--recon` 無しの `flat_plate_main` が upwind4 のまま（JSON の `"recon":"upwind4"`）、既存 ctest 16 件がビット一致で通ること（Task 3 で固定）。
3. **明示 `--recon upwind4` × 非構造**: ドライバが黙って MUSCL に切り替えず（明示チェーンは `mesh.structured` を参照しない）、reconstructor のガードで例外になること（Task 3 の配線方針 + Task 2 の `upwind4_rejects_unstructured` で固定）。
4. **非構造 MUSCL の face state 正値性**: 平行四辺形・曲がりのある手組み HEXA_8 でも全 5 成分 finite・`rho > 0`・`p > 0`（NaN・負値ゼロ）であること（Task 4 で固定）。
5. **均一流の不動点**: 非構造格子でも MUSCL（κ=0）の面値がセル値と一致すること（幾何ステンシルが均一流を壊さない証拠。Task 4 で固定）。

---

### Task 1: `Mesh::structured` フラグと Gate 骨格（設計 §7.1）

**Files:**
- Modify: `programs/include/rans/mesh/mesh.hpp`（`struct Mesh` の `periodic_pairs` の直後）
- Modify: `programs/src/mesh/unstructured_builder.cpp`（`build()` 末尾 `mesh.validate();` の直前）
- Create: `programs/tests/gates/s6_unstructured_recon_gate.cpp`
- Modify: `programs/CMakeLists.txt`（gate foreach `:104` に `s6_unstructured_recon_gate`）

**Interfaces:**
- Consumes: `BoxMeshGenerator(BoxSpec).build()`（`mesh/box_generator.hpp:34`）、`UnstructuredMeshBuilder`（`add_node/add_cell/add_patch_face/set_default_patch/build`、`mesh/unstructured_builder.hpp`）
- Produces:

```cpp
// mesh.hpp — struct Mesh に追加（既定 true。Box/FlatPlate 経由は未設定のまま true）
struct Mesh {
  // ...
  std::vector<PeriodicPair> periodic_pairs;
  // メッシュ種別。ビルダが真実を持って設定する（設計 §6.1 案 A。ヒューリスティック検出はしない）。
  // true = 構造格子（等間隔・行優先 id 前提の部品が使える）、false = 非構造。
  bool structured = true;
  // ...
};
```

- Gate 様式は `s6_scalar_recon_gate.cpp` に倣う（`check()`/`GATE_CHECK`/`report(name)`/`--json <path>`/末尾 `s6_unstructured_recon_gate: ALL PASS`/exit 0、`SolverError` catch で exit 1）。
- Gate 共通の格子 fixture ヘルパ（以降の Task で使う。`make_hex_grid` は z 厚 1 の HEXA_8 2D 相当格子。節点位置 `(i + shear*j + bend*j*j, j, k)`、`node(i,j,k) = i + (nx+1)*(j + (ny+1)*k)`、セル頂点順は `{n000,n100,n110,n010,n001,n101,n111,n011}`（`kHexLoops` の外向き winding と一致）、`set_default_patch("wall")` で全境界面を被覆）:

```cpp
rans::Mesh make_hex_grid(int nx, int ny, double shear, double bend);
// 直交 4×4 = make_hex_grid(4,4,0,0) / 平行四辺形 2×2 = (2,2,0.3,0) / 曲がった 3×3 = (3,3,0.2,0.1)
```

- [ ] **Step 1**: Gate を新規作成（この時点でビルド不可＝RED）。ケース:
  - `mesh_flag_structured_true`: `BoxMeshGenerator({.nx=3,.ny=3,.nz=1,...})` の `mesh.structured == true`
  - `mesh_flag_unstructured_false`: `make_hex_grid(2,2,0.0,0.0)` の `mesh.structured == false`
- [ ] **Step 2**: `bash programs/tools/scripts/build.sh` → 失敗確認（RED: `structured` メンバなし）
- [ ] **Step 3**: `mesh.hpp` へ `bool structured = true;` を追加し、`unstructured_builder.cpp` の `build()` 末尾（`mesh.validate();` 直前）に `mesh.structured = false;` を追加。`mesh.hpp` 冒頭の公開 API コメントへ 1 行追記
- [ ] **Step 4**: `bash programs/tools/scripts/build.sh && uvx --from cmake ctest --test-dir build --output-on-failure` → **17/17**（`s6_unstructured_recon_gate` 含む）
- [ ] **Step 5**: 混入走査 0 件を確認しコミット: `feat(mesh): Mesh に構造/非構造フラグを導入し UnstructuredMeshBuilder で false を明示`

### Task 2: Upwind4 fail-fast（設計 §7.2）

**Files:**
- Modify: `programs/src/recon/reconstructor.cpp`（`Upwind4Reconstructor::reconstruct_faces` 冒頭 `:149-166`）
- Modify: `programs/include/rans/recon/reconstructor.hpp`（`Upwind4Reconstructor` のコメントへ不変条件を追記）
- Modify: `programs/tests/gates/s6_unstructured_recon_gate.cpp`（ケース追加）

**Interfaces:**
- Consumes: `Mesh::structured`（Task 1）、`SolverError(ErrCode, message, context)`（`error.code` が public）、`rejects(action, ErrCode)` ヘルパ（`s6_scalar_recon_gate.cpp:57-64` 様式）
- Produces: `Upwind4Reconstructor::reconstruct_faces` の入口ガード（例外型 `SolverError` / `ErrCode::InvalidParameter`）。以降の Task・ドライバはこの例外のみを非構造拒否の正本として扱う。

- [ ] **Step 1**: Gate へケース追加（RED）。
  - `upwind4_rejects_unstructured`: `make_hex_grid(2,2,0.3,0)` + 一様状態（`rho=1.225, u=100, v=0, w=0, p=101325`）で `Upwind4Reconstructor recon; recon.reconstruct_faces(mesh, gas, states, prim, qL, qR, wL, wR);` → `rejects(..., ErrCode::InvalidParameter)` が true
  - `upwind4_structured_ok`: `BoxMeshGenerator` 4×4×1 + 同じ呼び出し → 例外なし・全内面の `wL/wR` が finite・`rho>0`・`p>0`（ガードが構造経路を壊していないことの回帰）
- [ ] **Step 2**: `bash programs/tools/scripts/build.sh && uvx --from cmake ctest --test-dir build --output-on-failure -R s6_unstructured_recon_gate` → 失敗確認（RED: 例外が飛ばず `upwind4_rejects_unstructured` が FAIL）
- [ ] **Step 3**: `reconstruct_faces` 冒頭（count-mismatch チェックより前・`ensure_cache` より前）にガードを追加:

```cpp
if (!mesh.structured) {
  throw SolverError(ErrCode::InvalidParameter,
                    "Upwind4 requires a structured mesh (4th-order Lagrange weights assume equispaced layout)",
                    "Upwind4Reconstructor");
}
```

- [ ] **Step 4**: `bash programs/tools/scripts/build.sh && uvx --from cmake ctest --test-dir build --output-on-failure` → **17/17**
- [ ] **Step 5**: 混入走査 0 件を確認しコミット: `feat(recon): Upwind4Reconstructor に非構造メッシュの fail-fast ガード`

### Task 3: recon 既定ヘルパと `flat_plate_main` 配線（設計 §7.3）

**Files:**
- Create: `programs/include/rans/recon/recon_factory.hpp`、`programs/src/recon/recon_factory.cpp`
- Modify: `programs/main/flat_plate_main.cpp`（`recon_mode` 既定 `:70`、`--recon` 選択 `:143-156`、`--help` 文言 `:107-114`）
- Modify: `programs/CMakeLists.txt`（lib ソース列 `src/recon/reconstructor.cpp` の直後）
- Modify: `programs/tests/gates/s6_unstructured_recon_gate.cpp`（ケース追加）

**Interfaces:**
- Consumes: `Mesh::structured`（Task 1）、`Upwind4Reconstructor` / `MusclReconstructor(std::unique_ptr<SlopeLimiter>, double kappa = 0.0, bool upwind_bound = false)`（`recon/reconstructor.hpp`）、`VenkatakrishnanLimiter(double k = 1.0)`
- Produces:

```cpp
// recon_factory.hpp — メッシュ種別で既定の再構成部品を選ぶ共有ヘルパ（設計 §7.3 案 A）
std::unique_ptr<Reconstructor> make_default_recon(const Mesh& mesh);
//   structured → Upwind4Reconstructor（S3/S4/S5 既定維持）
//   !structured → MusclReconstructor(VenkatakrishnanLimiter(1.0), kappa=0.0)
std::string recon_auto_name(const Mesh& mesh);  // 表示名 "upwind4" / "muscl2"（JSON・ログ用）
```

- [ ] **Step 1**: Gate へケース追加（RED）。
  - `default_recon_structured_upwind4`: `make_default_recon(box)` が `dynamic_cast<Upwind4Reconstructor*>(...) != nullptr` かつ `recon_auto_name(box) == "upwind4"`
  - `default_recon_unstructured_muscl`: `make_default_recon(make_hex_grid(2,2,0.3,0))` が `dynamic_cast<MusclReconstructor*>(...) != nullptr` かつ `recon_auto_name(...) == "muscl2"`
- [ ] **Step 2**: `bash programs/tools/scripts/build.sh` → 失敗確認（RED: ヘッダなし）
- [ ] **Step 3**: `recon_factory.hpp`/`.cpp` を実装（冒頭 3 項目ヘッダ・設計参照は本設計 §7.3）。`flat_plate_main` の配線を差し替え: `std::string recon_mode;`（空 = 自動）とし、選択部を「`recon_mode` 空 → `recon = make_default_recon(mesh); recon_mode = recon_auto_name(mesh);`／それ以外 → 既存の明示チェーン（`upwind4`/`muscl2`/`first`、不明値は従来どおり stderr + return 2）」に変更。`--help` へ「既定はメッシュ種別（構造=upwind4 / 非構造=muscl2）」を追記
- [ ] **Step 4**: `bash programs/tools/scripts/build.sh && uvx --from cmake ctest --test-dir build --output-on-failure` → **17/17**
- [ ] **Step 5**: 構造格子の既定無変更を実機確認: `./build/flat_plate_main --steps 5 --nx 8 --ny 6`（既定）が終了し、標準出力の `recon=upwind4` を確認。続けて `--recon muscl2 --steps 5` も起動することだけ確認
- [ ] **Step 6**: 混入走査 0 件を確認しコミット: `feat(recon): メッシュ種別で recon 既定を選ぶヘルパと flat_plate_main 配線`

### Task 4: 非構造 MUSCL Gate（設計 §7.4）

**Files:**
- Modify: `programs/tests/gates/s6_unstructured_recon_gate.cpp`（ケース追加）

**Interfaces:**
- Consumes: `make_hex_grid`（Task 1）、`FirstOrderReconstructor` / `MusclReconstructor` / `VenkatakrishnanLimiter`、`IdealGas::to_conservative` / `IdealGas::to_primitive_batch(states, prim_out)`（`core/ideal_gas.hpp:32-33`）
- Produces: なし（本 Task は Gate のみ。製品コードは変更しない。Gate が FAIL したら製品側を直す判断になり、その場合は設計 §10 の Builder decisions に従って修正し、この計画へ追記する）

- [ ] **Step 1**: 状態生成ヘルパを Gate へ追加。線形分布 `rho = 1.225 + 0.05*x`、`u = 100 + 5*x`、`v = w = 0`、`p = 101325 + 500*x`（セル重心 `x` から）を `to_conservative` した `StateField` と、`to_primitive_batch` の `prim` を返す
- [ ] **Step 2**: ケース追加（RED 想定なし＝既存 MUSCL で通るはずだが、まず走らせて実測を確認する）。検査関数 `run_recon_finite(recon, mesh, name)` を作り、全内面 `fi` について `qL/qR` の 5 成分（`rho, rho_u, rho_v, rho_w, rho_E`）finite、`wL/wR` finite かつ `rho > 0`・`p > 0`、加えて `mesh.cell_volume` 全正を確認して `report(name)`:
  - `first_order_unstructured_finite`: `make_hex_grid(4,4,0,0)` + FirstOrder
  - `muscl_ortho4x4_finite`: `make_hex_grid(4,4,0,0)` + MUSCL（`VenkatakrishnanLimiter(1.0)`、κ=0）
  - `muscl_sheared2x2_finite`: `make_hex_grid(2,2,0.3,0)` + MUSCL
  - `muscl_bent3x3_finite`: `make_hex_grid(3,3,0.2,0.1)` + MUSCL
  - `muscl_uniform_face_exact`: 一様状態（`rho=1.225,u=100,v=w=0,p=101325`）で `make_hex_grid(3,3,0.2,0.1)` + MUSCL → 全内面の `wL`/`wR` が隣接セルの `prim` と 1e-12 以内（均一流不動点）
- [ ] **Step 3**: `bash programs/tools/scripts/build.sh && uvx --from cmake ctest --test-dir build --output-on-failure -R s6_unstructured_recon_gate` → 全ケース PASS 確認（FAIL なら原因を `docs/s6_implementation.md` へ記録してから修正）
- [ ] **Step 4**: 全テスト `uvx --from cmake ctest --test-dir build --output-on-failure` → **17/17**
- [ ] **Step 5**: 混入走査 0 件を確認しコミット: `test(gates): 非構造 HEXA_8 で再構成部品を検査する s6_unstructured_recon_gate を追加`

### Task 5: 受入記録・文書・push（設計 §7.6）

**Files:**
- Modify: `STATUS.md`（非構造対応範囲の現在状態へ更新）
- Modify: `docs/s6_implementation.md`（v1 の実測結果・再現コマンドを追記）
- Create: `results/S6/unstructured_recon.json`（Gate の `--json` 出力。Git 登録しない）

**Interfaces:**
- Consumes: `s6_unstructured_recon_gate --json <path>`（Task 1〜4 の Gate）
- Produces: なし（記録のみ）

- [ ] **Step 1**: 受入記録生成: `./build/s6_unstructured_recon_gate --json results/S6/unstructured_recon.json` → exit 0 と JSON 内容を確認
- [ ] **Step 2**: 全検証: `bash programs/tools/scripts/build.sh` → `uvx --from cmake ctest --test-dir build --output-on-failure`（**17/17**）→ `bash programs/tools/scripts/test_python.sh -q`（既知失敗以外 PASS）
- [ ] **Step 3**: `STATUS.md` へ「非構造対応範囲（v1）: 読み込み・FirstOrder/MUSCL 再構成・Upwind4 fail-fast・recon 既定化。Line-SGS は現行の構造検出のまま（検出不能時は block_jacobi_fallback）。v2 は別承認」と記録（100〜150 行以内を維持）
- [ ] **Step 4**: `docs/s6_implementation.md` へ Gate ケース一覧・実測値・再現コマンドを追記
- [ ] **Step 5**: diff をレビューしコミット: `docs(s6): 非構造格子対応 v1 の受入記録と STATUS 更新` → `git push origin Inking`（`results/` を add していないことを `git status` で確認）

---

## 完了条件（v1 close の判定材料）

- ctest **17/17**（新規 `s6_unstructured_recon_gate` は 11 ケース以上 ALL PASS）
- 構造格子の既定構成は無変更（`flat_plate_main` 既定 = upwind4、既存 Gate ビット一致）
- 非構造 + Upwind4 は全経路で `SolverError(InvalidParameter)`（Gate で固定）
- `results/S6/unstructured_recon.json` 保存済み・Git 登録なし
- v2（Line-SGS 検出緩和）は着手しない（別承認）
