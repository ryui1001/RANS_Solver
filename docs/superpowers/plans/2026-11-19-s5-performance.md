# S5 計算高速化 実装計画

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** S1〜S5 のソルバで、受け入れ判定（pass）を一切動かさずに、残差評価・Newton step・定常収束の実時間を短縮する。

**Architecture:** 無価値な再計算の除去（状態量変換・勾配ステンシル・ヒープ確保）を先に行い、続いて面/セル一括ループを「面別・セル別の出力は並列、セルへの加算は固定順集約」という規約で OpenMP 並列化する（これによりスレッド数に依らずビット一致）。収束経路を変える部品（$Jv$ の接線線形化、GMRES 並列・リサイクル、スイープのカラーリング）は新ファイル＋既定 OFF で入れ、S5 確定後のみ既定化する。

**Tech Stack:** C++20、CMake（`find_package(OpenMP)`）、CTest、CGNS 4.5.0（static ADF）、Python 3（`programs/tools/` の計測後処理）

**Spec:** `docs/s5_perf_design.md`（数値等価性の契約は第 4 節、検証プロトコルは第 6 節、環境制約は第 7 節を正本とする）

## Global Constraints

- 削除操作をしない。`rm -rf` を使わない。`datasets/`・`build/CGNS-4.5.0`・`build/cgns-bld` は他ディレクトリへのシンボリックリンクであり、絶対に参加者・コピーしない。
- `datasets/` は読み取り専用。書き込み・ファイル追加をしない。
- `results/`・`datasets/` は Git 登録しない（`docs/`・`STATUS.md` は登録する）。
- `programs/` 配下は 5 ディレクトリ分離（`include/rans/`、`src/`、`main/`、`tests/`、`tools/`）。`include/rans/<module>/<name>.hpp` と `src/<module>/<name>.cpp` は 1 対 1。全 `.hpp`/`.cpp` の冒頭に「①役割 ②主な公開 API・数式 ③対応する設計書セクション」の 3 項目を書く。
- 部品選択（仮想呼び出し）はループ外（1 ステップ 1 回）。面・セルのループ内に `if` 分岐と仮想呼び出しを増やさない（Batch-Loop Polymorphism）。
- 1 ファイル 150〜450 行目安（上限 500 行）。
- 受け入れ基準（criteria）の値・必須条件を変更しない。テストを書き換えて合格させない。
- 計測は常に `taskset -c 18-23,42-47`（NUMA node3・6 物理コア）の下で行う。
- 各タスクの終わりに `ctest --test-dir build` が全件 pass であること、および前タスク時点の `residual_checksum` との相対差が `1e-12` 以内であることを確認する（超えるタスクは本計画で明示的に「許容差タスク」として指定する）。
- コミットは 1 タスク 1 回以上。`git push` は段階完了時でなくとも可（`AGENTS.md` 2026-11-19 改訂）。

## Review Focus

1. **非物理状態（$\rho \le 0$、$p \le 0$、NaN/Inf）が並列経路でも例外になること**: 並列化やバッファ使い回しの途中で `check_finite_flux` / `SolverError` の検証が省略され、クリップや無視に化けていないか（`s2_s3_euler_gate` と `s5_navier_gate` で固定済み。並列パスでも同じ入力で同じ `ErrCode` が出ることを追加確認）。
2. **周期面・境界面の寄与の二重計上／欠落**: 面加算を「面バッファ → セル固定順集約」に変えたとき、`periodic_pairs`（face_a/face_b の両方にスペクトル半径を書く）と境界パッチの寄与が 1 回だけ加算されているか。
3. **リミッタの近傍最大・最小がスレッド数に依らず同一**: `q_min/q_max` の近傍集合更新は共有出力への write-after-write になるため、並列化すると値が動く。固定順序が保たれていること（リミッタは面ループを逐次のままにし、セル単位の後処理だけを並列化する）。
4. **スペクトル半径の 0・非有限チェック**: `SteadyLocalTimeTerm` が `max_spec_c <= 0` / 非有限で `ErrCode::InvalidParameter` を出す挙動が並列 max でも壊れないこと。
5. **GMRES バッファ使い回しの残り値混入**: `V_`/`H_` を再利用した際、前回 solve の値が残っていると Arnoldi 直交化が静かに壊れる。各 solve 開始時に使用範囲が確実に 0 クリアされること。

---

### Task 1: 性能ベンチハーネスと基準記録

**Files:**
- Create: `programs/tests/verification/perf_bench.cpp`
- Modify: `programs/CMakeLists.txt`（`add_executable(perf_bench ...)` と `perf_bench_smoke` をラベル `perf` で登録）
- Create: `programs/tools/scripts/perf_run.py`
- Output（非登録）: `results/S5/perf/baseline.json`

**Interfaces:**
- Consumes: `rans::FlatPlateGenerator{.nx,.ny,.nz=1,.L,.U,.nu,.eta}`、`rans::verif::BlasiusCond` / `rans::verif::blasius_eta_nodes(int)` / `rans::verif::make_uniform_field`（`tests/verification/blasius_report.hpp`）、`rans::EquationSystem`、`rans::LusgsIntegrator`、`rans::NewtonKrylovIntegrator`、`rans::Solver`
- Produces: 実行形式 `build/perf_bench`
  ```
  perf_bench --mode residual|lusgs|newton --nx N --ny N --steps N --warm N
             --repeats N --recon muscl|upwind4 --flux roe|rusanov
             --gmres-max N --out PATH
  ```
  stdout と `--out` に JSON:
  ```json
  { "schema": "s5_perf_v1", "mode": "residual", "nx": 256, "ny": 96, "n_cells": 24576,
    "threads_env": 1, "ms_per_unit": 12.3, "median_ms": 12.3, "min_ms": 12.0, "max_ms": 13.0,
    "repeats": 5, "residual_l2": 1.2e-3,
    "residual_checksum": 4.5e-2, "state_checksum": 7.1e+1, "matvecs": 0 }
  ```
  `residual_checksum = Σ_c ΔV_c · |R_c/ΔV_c|_1`、`state_checksum = Σ_c (ρ + ρu + ρv + ρw + ρE)`（全タスクでこの定義を変えない）。

- [x] **Step 1: `perf_bench.cpp` を書く**（3 項目ヘッダコメント、`--mode residual` は同一状態のまま `EquationSystem::evaluate` を `--steps` 回呼ぶだけ。`lusgs`/`newton` は `Solver::run` の実時間 / step 数。`newton` は `--warm` の LU-SGS の後に Newton を回し、`NewtonKrylovConfig::gmres.max_iter` を `--gmres-max` で絞る。JSON には必ず上記チェックサムを含める）
- [x] **Step 2: ビルドして `--quick` 相当が動くことを確認**

Run: `cmake --build build -j && ./build/perf_bench --mode residual --nx 16 --ny 12 --steps 2`
Expected: `"schema": "s5_perf_v1"` を含む JSON が出力され、終了コード 0

- [x] **Step 3: `perf_run.py` を書く**（`taskset -c <cores>` で起動、起動前後に `/proc/stat` から割り当てコアの使用率を 1 秒サンプリング、結果 JSON に `cpu_affinity`、`load_core_pct_before/after`、`contaminated`（いずれか > 5% かつ自プロセス以外）を追加。`--bench-lock` 指定時は `results/S5/perf/.bench_lock` を取得・解放）
- [x] **Step 4: 基準（baseline）を記録する**

Run:
```bash
python3 programs/tools/scripts/perf_run.py --cores 18-23,42-47 --out results/S5/perf/baseline_residual_256x96.json -- --mode residual --nx 256 --ny 96 --steps 100 --repeats 5
python3 programs/tools/scripts/perf_run.py --cores 18-23,42-47 --out results/S5/perf/baseline_lusgs_128x64.json   -- --mode lusgs     --nx 128 --ny 64 --steps 300 --repeats 3
python3 programs/tools/scripts/perf_run.py --cores 18-23,42-47 --bench-lock --out results/S5/perf/baseline_newton_64x48.json -- --mode newton --nx 64 --ny 48 --warm 50 --steps 8 --gmres-max 120 --repeats 2
```
Expected: 各 JSON に `contaminated: false` と数値が入る（`contaminated: true` なら再実行）

- [x] **Step 5: ctest 全件 pass を確認してコミット**

```bash
ctest --test-dir build --output-on-failure
git add programs/tests/verification/perf_bench.cpp programs/CMakeLists.txt programs/tools/scripts/perf_run.py
git commit -m "perf: add pinned benchmark harness and measurement wrapper for S5 speed-up"
```

---

### Task 2: 呼出ごとのヒープ確保を定常バッファへ（ビット一致）

**Files:**
- Modify: `programs/include/rans/core/workspace.hpp`、`programs/src/core/workspace.cpp`
- Modify: `programs/src/terms/time_term.cpp`（`:36`、`:94`）
- Modify: `programs/include/rans/recon/slope_limiter.hpp`、`programs/src/recon/slope_limiter.cpp`（`:78-79`、`:116`）
- Modify: `programs/include/rans/time/gmres_solver.hpp`、`programs/src/time/gmres_solver.cpp`（`:63`、`:66`）
- Test: 既存 `s4_muscl_gate`、`s5_navier_gate`、`perf_bench` のチェックサム

**Interfaces:**
- Produces: `ResidualWorkspace` に追加
  ```cpp
  std::vector<double> cell_scratch_a;  // n_cells（呼出間で保持、clear() では消さない）
  std::vector<double> cell_scratch_b;  // n_cells
  ```
  `resize(n_cells, n_faces)` でサイズ確保。`clear()` は `residual`/`face_spec_rad`/`cell_diag_add`/`cell_dt` のみ 0 化し、scratch は触らない（呼び出し側が使用前に埋める）。
- Produces: `VenkatakrishnanLimiter` に `mutable std::vector<double> q_min_, q_max_, eps3_;`
- Produces: `GmresSolver` の `std::vector<std::vector<double>> V_` / `H_` を廃し、
  ```cpp
  std::vector<double> vbuf_;  // (m+1) * n を 1 本に平坦化
  std::vector<double> hbuf_;  // (m+1) * (m+1)
  double* v(int i);           // vbuf_.data() + i * n
  ```
  を追加。`vbuf_`/`hbuf_` は `size()` が不足する時だけ再確保し、確保後は**使用範囲を毎回 `std::fill` で 0 クリア**する（Review Focus #5）。

- [x] **Step 1: 変更前後のチェックサムを保存**（`perf_bench --mode residual --nx 64 --ny 48 --steps 20` を 2 回、`--out results/S5/perf/task2_before.json`）
- [x] **Step 2: 上記を実装**（`time_term.cpp` は `max_spec`→`ws.cell_scratch_a`、`sum_spec`→`ws.cell_scratch_b` に置換し、使用直前に `std::fill(..., 0.0)` する。`slope_limiter.cpp` はメンバ scratch に置換。`gmres_solver.cpp` は平坦バッファ化し、`V_[i][j]` → `v(i)[j]`）
- [x] **Step 3: 一致確認**

Run: `cmake --build build -j && ./build/perf_bench --mode residual --nx 64 --ny 48 --steps 20 --out results/S5/perf/task2_after.json`
Expected: `residual_checksum`、`state_checksum`、`residual_l2` が before と**完全一致**（このタスクはビット一致のはず。不一致なら原因を特定するまで進む）
- [x] **Step 4: `ctest --test-dir build` 全件 pass**
- [x] **Step 5: コミット** `perf: reuse workspace and Krylov buffers instead of per-call allocations`

---

### Task 3: 保存→基本状態量変換の一元化（ビット一致）

**Files:**
- Modify: `programs/include/rans/solver/equation_system.hpp`、`programs/src/solver/equation_system.cpp`
- Modify: `programs/include/rans/terms/inviscid_term.hpp`、`programs/src/terms/inviscid_term.cpp`
- Modify: `programs/include/rans/recon/reconstructor.hpp`、`programs/src/recon/reconstructor.cpp`
- Modify: `programs/include/rans/terms/viscous_term.hpp`、`programs/src/terms/viscous_term.cpp`

**Interfaces:**
- Consumes: `IdealGas::to_primitive_batch(const StateField&, std::vector<Primitive>&)`
- Produces: `Reconstructor` の仮想シグネチャを次に変更（全サブクラス追随）
  ```cpp
  virtual void reconstruct_faces(const Mesh& mesh, const IdealGas& gas,
                                 const StateField& states,
                                 std::span<const Primitive> prim,
                                 std::vector<Conservative>& qL_out,
                                 std::vector<Conservative>& qR_out) = 0;
  ```
  `InviscidTerm::accumulate(const Mesh&, const IdealGas&, const StateField&, std::span<const Primitive> prim, ResidualWorkspace&)`。
  `ViscousTerm::accumulate(const Mesh&, const IdealGas&, const StateField&, std::span<const Primitive> prim, BoundarySet&, ResidualWorkspace&)`。
  `EquationSystem::evaluate` が `prim_` を 1 回作り、`inviscid_` → `bcs_` → `viscous_` の順で同じ span を渡す。部品側のメンバ `prim_`（重複変換していたもの）は削除する。

- [x] **Step 1: 変更前チェックサム保存**（Task 2 と同じ手順で `task3_before.json`）
- [x] **Step 2: シグネチャ変更と重複変換の削除**（部品は `prim` を使うだけ。Gate テスト呼び出し側も追随させる）
- [x] **Step 3: 一致確認**（Expected: チェックサム完全一致。`to_primitive_batch` は 1 回だけ呼ばれる）
- [x] **Step 4: `ctest --test-dir build` 全件 pass**
- [x] **Step 5: コミット** `perf: convert cell primitives once per residual evaluation`

---

### Task 4: 面状態の基本状態量を使いまわす（**許容差タスク**）

**Files:**
- Modify: `programs/include/rans/recon/reconstructor.hpp`、`programs/src/recon/reconstructor.cpp`
- Modify: `programs/include/rans/flux/inviscid_flux.hpp`、`src/flux/roe_flux.cpp`、`src/flux/rusanov_flux.cpp`、`src/flux/inviscid_flux.cpp`
- Modify: `programs/include/rans/terms/inviscid_term.hpp`、`programs/src/terms/inviscid_term.cpp`

**Interfaces:**
- Produces: 再構成部品が面の保存量に加えて基本状態量も返す
  ```cpp
  virtual void reconstruct_faces(const Mesh& mesh, const IdealGas& gas,
                                 const StateField& states, std::span<const Primitive> prim,
                                 std::vector<Conservative>& qL_out, std::vector<Conservative>& qR_out,
                                 std::vector<Primitive>& wL_out, std::vector<Primitive>& wR_out) = 0;
  ```
  `InviscidFlux::compute_faces(const Mesh&, const IdealGas&, std::span<const Conservative> qL, std::span<const Conservative> qR, std::span<const Primitive> wL, std::span<const Primitive> wR, ResidualWorkspace&)`。
  Roe/Rusanov カーネルは `gas.to_primitive(...)` を呼ばず `wL[idx]` / `wR[idx]` を使う。`physical_inviscid_flux(L, wL, area_vec)` の引数は `(保存量, 基本状態量)` の組のまま。

- [x] **Step 1: 変更前チェックサム保存**（`task4_before.json`、`--mode residual --nx 64 --ny 48 --steps 20` と `--nx 128 --ny 64` の 2 条件）
- [x] **Step 2: 実装**（`finish_and_check` 済みの `Primitive` を保存する。FirstOrder は `prim[cell]` をそのまま入れる。境界面のスロットは 0 埋めとし、flux は内面と周期面だけ読む）
- [x] **Step 3: 許容差の確認**

Run: `./build/perf_bench ... --out results/S5/perf/task4_after.json`（before と同じ 2 条件）
Expected: 相対差 `<= 1e-12`（丸め順序の違いのみ）。Gate 4 本は pass。差が `1e-12` を超えたら、**保存量側の経路を変えない方向**で原因を特定する（基準側は変えない）
- [x] **Step 4: `ctest --test-dir build` 全件 pass、`docs/s5_implementation.md` に実測差を追記**
- [x] **Step 5: コミット** `perf: reuse face primitive states in inviscid flux kernels`

---

### Task 5: 勾配ステンシルの重複実装を解消（ビット一致）

**Files:**
- Create: `programs/include/rans/grad/ls_stencil.hpp`、`programs/src/grad/ls_stencil.cpp`
- Modify: `programs/include/rans/grad/gradient_evaluator.hpp`、`programs/src/grad/gradient_evaluator.cpp`
- Modify: `programs/src/recon/reconstructor.cpp`（`sym3_pseudoinverse`、`build_cell_adj`、`GradStencil` 構築を共通部品へ置き換え）

**Interfaces:**
- Produces:
  ```cpp
  namespace rans {
  struct LsStencil {           // セル単位の最小二乗ステンシル（幾何のみ）
    std::vector<long long> neighbours;
    std::vector<std::array<double, 3>> offsets;
    std::array<double, 9> inv;  // 対称 3x3 擬似逆行列
    int rank = 0;
  };
  int sym3_pseudoinverse(const double a[3][3], double inv[3][3]);  // 1 実装だけに残す
  std::vector<LsStencil> build_ls_stencils(const Mesh& mesh);      // 隣接走査 1 回
  }  // namespace rans
  ```
  `LeastSquaresGradient` は `stencils_` を `build_ls_stencils` の結果に置き換える。`MusclReconstructor::ensure_cache` も `grad_stencils_` を同型に置き換える。

- [x] **Step 1: 変更前チェックサム保存**（`task5_before.json`）
- [x] **Step 2: 共通部品を実装し、両者が参照するようにする**（`reconstructor.cpp` と `gradient_evaluator.cpp` から重複した Jacobi 法・隣接走査を削除。隣接の列挙順序は既存の `build_cell_adj`／`add_edge` と同一順になること — 順序が変わると丸め差が出る）
- [x] **Step 3: 一致確認**（Expected: チェックサム完全一致。不一致なら隣接順・オフセット定義の差を特定して揃える）
- [x] **Step 4: `ctest --test-dir build` 全件 pass。行数上限チェック（`wc -l` で 500 行超がないこと）**
- [x] **Step 5: コミット** `perf: share one least-squares stencil builder between limiter and viscous gradients`

---

### Task 6: 非粘性流束を 2-pass 化してスレッド数非依存で並列化（ビット一致）

**Files:**
- Create: `programs/include/rans/core/parallel_for.hpp`（ヘッダのみ可、ただし 1 対 1 規則に合わせ `src/core/parallel_for.cpp` に実装を置く）
- Modify: `programs/src/flux/roe_flux.cpp`、`programs/src/flux/rusanov_flux.cpp`
- Modify: `programs/include/rans/core/workspace.hpp`、`programs/src/core/workspace.cpp`
- Modify: `programs/CMakeLists.txt`（`find_package(OpenMP)` と `rans_solver_lib` へのリンク）

**Interfaces:**
- Produces:
  ```cpp
  namespace rans {
  int max_threads();                       // RANS_THREADS、未設定なら OMP_NUM_THREADS、無ければ 1
  void set_thread_env(int n_threads);      // perf_bench が起動時に呼ぶ
  void parallel_for(long long begin, long long end, const std::function<void(long long)>& body);
  }  // namespace rans
  ```
- Produces: `ResidualWorkspace` に `std::vector<Flux5> face_flux;`（`n_faces`。`clear()` で 0 化）と集約ヘルパ
  ```cpp
  void accumulate_interior_to_cells(const Mesh& mesh);  // c 昇順、c の面は face id 昇順で走査
  ```
- 流束カーネルは `ws.face_flux[idx]` に**書き**、`ws.residual` へは書かない。`accumulate_interior_to_cells()` は内面について `residual[owner] += face_flux[f]`、`residual[neighbour] -= face_flux[f]` を**セル外周の face id 昇順**で行う。周期対は同関数内で 1 度だけ加算する（Review Focus #2 のピンは `s5_navier_gate` の周期面テストに追加）。

- [x] **Step 1: `parallel_for` と `max_threads`/`set_thread_env` を実装**（OpenMP が無い構成でも `#pragma omp` なしの逐路で動くようにする）
- [x] **Step 2: Roe/Rusanov を 2-pass 化**（ループ内は `for (long long f = 0; f < mesh.n_interior_faces; ++f)` で `parallel_for` を使うだけ。ループ内に `if (scheme...)` 分岐を作らない）
- [x] **Step 3: スレッド数非依存の確認**

Run:
```bash
for t in 1 2 3 6 12; do RANS_THREADS=$t ./build/perf_bench --mode residual --nx 128 --ny 64 --steps 20 --out results/S5/perf/task6_t$t.json; done
```
Expected: 全 `task6_t*.json` の `residual_checksum` と `state_checksum` が**完全一致**
- [x] **Step 4: 速度の確認**（`task6_t1.json` vs `task6_t6.json` の `median_ms` を baseline と並べて `docs/s5_implementation.md` に表で記録。改善しなかったら OpenMP の schedule/chunk を変えて再計測し、それでも改善しなければ理由を記録して差し戻す）
- [x] **Step 5: Review Focus #1・#2 のピンを `s5_navier_gate` に追加**（`RANS_THREADS=6` でも非物理状態で `ErrCode::NonPositiveState` が出る／周期面の寄与が 1 度だけ）
- [x] **Step 6: `ctest --test-dir build` 全件 pass**
- [x] **Step 7: コミット** `perf: two-pass face flux assembly with thread-count independent reduction`

---

### Task 7: 粘性・勾配・リミッタ・時間項のループを並列化（ビット一致）

**Files:**
- Modify: `programs/src/terms/viscous_term.cpp`、`programs/src/grad/gradient_evaluator.cpp`、`programs/src/recon/slope_limiter.cpp`、`programs/src/terms/time_term.cpp`
- Modify: `programs/include/rans/core/workspace.hpp`（`face_flux_visc` 追加）

**Interfaces:**
- Produces: `ResidualWorkspace` に `std::vector<Flux5> face_flux_visc;`（`clear()` で 0 化）。粘性の内面ループは `face_flux_visc[idx]` と `face_spec_rad[idx] += ...` に書き、セルへの加算は新設の
  ```cpp
  void accumulate_viscous_to_cells(const Mesh& mesh);
  ```
  （Task 6 と同じ集約規約）で行う。スペクトル半径の加算は面ごとの単一代入なので並列で安全。
- `LeastSquaresGradient::compute_gradients` のセルループ、`SteadyLocalTimeTerm` の面→セル max 集約（**これは並列化しない**：セル別最大は owner 側で固定順にする必要があるため、面ループを x 方向・y 方向に分けず逐次のままにし、セル単位の $\Delta t$ 計算だけを `parallel_for` する）、`VenkatakrishnanLimiter` の `q_min/q_max` 近傍更新も**逐次のまま**（Review Focus #3）。

- [x] **Step 1: 変更前チェックサム保存**（`task7_before.json`）
- [x] **Step 2: 上記方針で並列化**（「出力がセル別・面別で一意なループだけ並列化する」規約を守る。迷ったら逐次を残す）
- [x] **Step 3: スレッド数非依存の確認**（Task 6 Step 3 と同じループを `--mode lusgs --nx 64 --ny 48 --steps 100` で実行し、`state_checksum` 一致）
- [x] **Step 4: 速度記録と ctest 全件 pass**
- [x] **Step 5: コミット** `perf: parallelize viscous, gradient and time-term batch loops with fixed-order reduction`

---

### Task 8: GMRES の線形代数を並列化する（**opt-in・収束経路が変わりうる**）

**Files:**
- Modify: `programs/include/rans/time/gmres_solver.hpp`、`programs/src/time/gmres_solver.cpp`
- Modify: `programs/include/rans/time/newton_krylov_integrator.hpp`（`NewtonKrylovConfig::gmres_parallel = false`）

**Interfaces:**
- Produces: `GmresConfig` に `bool parallel_reductions = false;`
- `dot` は固定順序ブロック部分和（スレッド数に依らず一定の順序）で実装するが、**直列の 1 本ループとは一致しない**ことを文書に明記する。

- [x] **Step 1: `--parallel-off` を既定で検証**（`parallel_reductions = false` のとき Task 7 時点とチェックサム完全一致）
- [x] **Step 2: 並列実装を opt-in で追加し、`newton` モードで速度・matvec 数・収束残差を before/after で記録**
- [x] **Step 3: 判定**（`perf_bench --mode newton` の `median_ms` 改善と、Gate pass・`blasius_verification --quick` pass を確認。収束 step 数が悪化したら既定 OFF のまま理由を `docs/s5_implementation.md` に記録して据え置く）
- [x] **Step 4: コミット** `perf: opt-in parallel GMRES reductions`

---

### Task 9: Line-SGS 前処理の y 列並列化（**opt-in**）

**Files:**
- Modify: `programs/include/rans/time/line_sgs_preconditioner.hpp`、`programs/src/time/line_sgs_preconditioner.cpp`
- Test: `s5_navier_gate` の Newton 部

**Interfaces:**
- Consumes: `LineSgsPreconditioner` の既存の構造検出（`cell±nx` が y 隣接）
- Produces: `apply` の壁法線列求解を `parallel_for`（列単位）で回す。x 方向の前後進 Gauss–Seidel は逐次のまま。`mutable` な `line_work_` / `line_rhs_scratch_` / `line_sol_scratch_` は**スレッド別 scratch** に置き換える（データ競合の除去）。

- [x] **Step 1: 既存の逐次経路で `line_sgs` 前処理の $P^{-1}y$ を 1 件保存（参照値）**
- [x] **Step 2: 列並列化を実装し、参照値と `1e-14` 相対以内に一致することを確認**
- [x] **Step 3: 速度記録・`ctest` 全件 pass・コミット** `perf: parallelize line-SGS preconditioner along wall-normal lines`

---

### Task 10: $J v$ を接線線形＋限定 FD に置き換える（**B 案・新ファイル・既定 OFF**）

> **2026-11-19 中止（ユーザー承認）**: Task 11 の部品別実測で前提が無効化された
> （1e-6 一致を保つ実装でも matvec の ~10–20% 節約見込み・end-to-end ~1.1×。当初
> 10〜30× 前提は逐次コード基準）。基準 1e-6 の緩和は収束経路を変えうるため人間の
> 判断対象として提出し、**中止が承認された**（コードは未実装のまま、Step 1〜5 は
> 不採用で閉じる）。根拠と数値は `docs/s5_implementation.md` 2026-11-19 Task 10 節。
> なお計画外の実測で Task 11（VK リミッタ並列・ビット一致 `fbbe03a`）と
> GMRES 並列ガード修正（`c9dea68`）をコミット済み: residual 256×96 1.426×・
> newton 128×96 既定 1.242×（opt-in GMRES 併用で追加 1.295×）。

**Files:**
- Create: `programs/include/rans/time/jacobian_vector_kernel.hpp`、`programs/src/time/jacobian_vector_kernel.cpp`
- Modify: `programs/include/rans/time/newton_krylov_integrator.hpp`（`enum class JvMode { FiniteDifference, HybridTangent }; JvMode jv_mode = JvMode::FiniteDifference;`）
- Modify: `programs/src/time/newton_krylov_integrator.cpp`（`eval_j_dir` を `JvMode` で切り替え、既定は現行）

**Interfaces:**
- Produces:
  ```cpp
  namespace rans {
  class JacobianVectorKernel {
   public:
    virtual ~JacobianVectorKernel() = default;
    virtual void prepare(const Mesh&, const IdealGas&, const StateField& base,
                         ResidualWorkspace&) = 0;   // 1 回/Newton step: 基底にのみ依存する係数を確定
    virtual void apply(const StateField& v, ResidualWorkspace& jv_out) const = 0;  // 1 回/GMRES 反復
  };
  std::unique_ptr<JacobianVectorKernel> make_hybrid_tangent_kernel(double fd_fraction_tol);
  }
  ```
  設計（`docs/s5_perf_design.md` §5 B1）: `prepare` で primitives・勾配・リミッタ係数・面係数を確定し、`apply` は $v$ に依存する項だけを進める。リミッタの `fmin`、特性境界、壁 3 セル再構成は FD に残す。

- [ ] **Step 1: 現行 FD との一致テストを `s5_navier_gate` に追加**（同一 `v` に対して `HybridTangent` の $Jv$ が FD の $Jv$ と相対 `1e-6` 以内 — 打切り誤差を許す範囲で。逸脱する面は FD 側へ寄せる）
- [ ] **Step 2: 実装**（`prepare` は 1 step 1 回、`apply` 内で再確保しない）
- [ ] **Step 3: `jv_mode = HybridTangent` で `perf_bench --mode newton` の ms/step と matvec 数を記録**
- [ ] **Step 4: 判定と記録**（既定 OFF を維持したまま、`docs/s5_implementation.md` に収束 step 数・残差履歴・ms/step の比較表を掲載。main の S5 確定後に既定化の是非を判断する）
- [ ] **Step 5: コミット** `perf: add opt-in hybrid tangent-linear Jv kernel for Newton-Krylov`

---

## 計画外追加の実測結果（2026-11-19・詳細は `docs/s5_implementation.md`）

- Task 11〜14（採用・push 済み）: VK リミッタ CSR 並列（`fbbe03a`）、GMRES 並列
  サイズガード（`c9dea68`）、LU-SGS スイープ CSR＋周期面判定 O(P+B) 化（`8f3aeb1`・
  lusgs 256×96 **1.87×**）、`kMinTasksPerThread` 4096→512（`ec53e8b`・小〜中メッシュ
  1.07〜1.39×）。
- Task 15 Roe 接線基底キャッシュ: ビット一致実装まで完了も ABBA で ±3% 未満＋
  小メッシュ −2% 退行を実測 → **却下・revert**（HEAD 復帰・再検証済み）。
- B3 波面 Line-SGS（opt-in）: レベル同期バリア ~1.3µs/レベル ≧ 1 レベル作業の実測で
  256×96 級まで 0.56〜0.73× → **実装せず却下**（1024×192 級のみ 2.40×、規模移行時
  に再評価）。
- Task 10（Jv 接線線形＋限定 FD）: 1e-6 基準変更を伴うため人間判断として提出、
  **中止承認**（2026-11-19）。**計画 49 項目すべて確定**（採用 13・却下/中止 3）。
