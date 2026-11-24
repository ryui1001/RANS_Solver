# 数値計算パイプライン高速化 実装計画

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans
> （Native 実行＝このセッションで実施）。This plan has been verified against the
> codebase on the `Inking` branch (8c95021, 2026-11-25).

**Goal:** 定常収束までの実時間を、数値解法（含むビット一致）を変えずに削減する。

**Architecture:** まず計測で内訳を特定し（残差評価 / 前処理 build+apply / GMRES 直交化 / 線探索）、
ビット一致のまま削れる処理から適用する。
`build.sh` が `-DCMAKE_BUILD_TYPE=Release` を渡さない（README のビルド手順と不一致）ため、
ビルド基盤の修正と baseline 計測から始める。余計な残差評価・余分な加算・直列ループを
消し、最後に両方のパイプラインを同じワークスペースから流す。

**Tech Stack:** C++20, OpenMP, CMake (Unix Makefiles), CTest, perf_bench.

**Spec:** 本計画は `docs/superpowers/plans/2026-11-19-s5-performance.md` との接続点として実装する。
既存の高速化契約（docs/s5_perf_design.md・STATUS.md）を守り、本計画は既存の Gate・受入判定を緩和しない。

## Global Constraints

- 各タスクは独立してビルド・検証し、実装→妥当性確認→コミットの順で行う。
- 「同じ解が同じ収束条件までに達するまでの実時間」を縮める。単体msだけを語らない。
- 既存テスト（ctest 16/16・test_python.sh の既知 3 件を除く 130 件）を緩和せず通す。
- ビット一致は一律必須ではないが、本計画の Phase A〜D は**まず同一ビット（または同一内訳）を保証**し、
  ビット一致は特殊条件（実験タスク）のみ例外的に緩む。
- `datasets/`・`results/`・元本PDFの Git 登録禁止。`build/` は Git 追跡外だが、Release の成果物は
  計測に使う。
- S6 の SA 連成平板（未収束）は本計画の範囲外。未収束のまま上限ステップに早く到達する結果を
  「収束までの高速化」と判定しない。

## 現行ベースライン（このツリー・Release ビルド・既定 6 スレッド）

| 対象 | 値 | 備考 |
|---|---:|---|
| 残差評価、256×96、upwind4+slau（本番既定） | **10.445 ms/回** | 256×96 = 24,576 cells, residual checksum = `16.399237997847962` |
| 残差評価、256×96、muscl_va+l2roe | 12.188 ms/回 | checksum = `16.399237998469719` |
| Newton、128×96、upwind4+slau | **2,595.8 ms/step** | 20 steps × 2, ratio = 0.7319, checksum = `92.54729756656388`, state = `1274334341.7395613` |
| Newton、128×96、upwind4+slau、l2roe | 2,580.5 ms/step | ratio = 0.7741, checksum = `98.29961406495886` |

（出典: `./build/perf_bench --mode residual|newton ...`、実測値は以下のコマンドを保存して再現する）

```bash
./build/perf_bench --mode residual --nx 256 --ny 96 --recon upwind4 --flux slau --steps 50 --repeats 3 --out baseline_residual_slau.json
./build/perf_bench --mode newton --nx 128 --ny 96 --recon upwind4 --flux slau --steps 20 --repeats 2 --out baseline_newton_slau.json
```

## Review Focus

1. **退化ステンシル（rank <= 0）**: 勾配ゼロ初期化の代わりに `resize` を使う場合でも、
   rank<=0 のセルの 3 成分は必ず 0.0 で書き込む（例外/経路の再現には必須）。
2. **GMRES の `r_ = b − matvec(ysol_)`**: 最後の matvec 結果を再利用する場合でも、
   真残差チェック自体は残し、Arnoldi 推定残差で代用しない（STATUS/spec どおり）。
3. **線探索の受理点 vs 破棄点**: 受理点の ws/prim を次ステップへ引き継げるのは「受理点が
   次のステップの初期状態と同一」な場合のみ。受理せず再試行する経路では再利用しない。
4. **失敗列フォールバック**: Line-SGS で列分解に失敗した列の `bdiag_inv_` はフォールバック用に
   計算を維持する（全列で逆行列を作らない）。非構造経路（`!structured_ok_`）は全セル逆行列を
   従来通り計算する。
5. **并列化のビット一致**: `parallel_for` 化できるのはセル/面/成分が互いに独立に書くループのみ。
   集約順が変わるもの（例: 非独立な min/max）は直列維持。

---

## Task 1: ビルド基盤の修正と baseline 計測を固定化

**Files:**
- Modify: `programs/tools/scripts/build.sh`
- Create (measurement artifact): `results/S5/accel_baseline.json`（Git 追跡外、記録のため）

**Interfaces:**
- Produces: Release ビルドの基準時間（ms/evaluate・ms/step）と checksum。

- [ ] **Step 1: build.sh に Release を明示する**

変更前:
```bash
uvx cmake -B "$BUILD_DIR" -S programs -G "Unix Makefiles" -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
```
変更後:
```bash
uvx cmake -B "$BUILD_DIR" -S programs -G "Unix Makefiles" -DCMAKE_BUILD_TYPE=Release -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
```

- [ ] **Step 2: クリーンな Release ビルドで baseline を2回再計測し、値を保存する**

Run:
```bash
uvx cmake -B build -S programs -G "Unix Makefiles" -DCMAKE_BUILD_TYPE=Release
uvx cmake --build build -j"$(nproc)"
./build/perf_bench --mode residual --nx 256 --ny 96 --recon upwind4 --flux slau --steps 50 --repeats 3 --out /tmp/opencode/baseline_residual_slau.json
./build/perf_bench --mode newton --nx 128 --ny 96 --recon upwind4 --flux slau --steps 20 --repeats 2 --out /tmp/opencode/baseline_newton_slau.json
```
Expected: 両者で checksum と ms が保存される。baseline の ms は計画の比較基準。

- [ ] **Step 3: ctest 16/16 を確認（baseline コミット時点の緑を固定）**

Run: `uvx --from cmake ctest --test-dir build --output-on-failure`
Expected: 100% tests passed out of 16

- [ ] **Step 4: Commit**

```bash
git add programs/tools/scripts/build.sh
git commit -m "build: make build.sh pass Release build type explicitly"
```

---

## Task 2: m5_inverse の一次パス化（P0・ビット一致）

**Files:**
- Modify: `programs/src/time/block_linalg.cpp:112-133`

**Interfaces:**
- Consumes: `m5_solve()` が行うピボット規則・失敗動作。
- Produces: `bool m5_inverse(const M5& a, M5& inv)` — 同一のピボット選択・行交換・消去順・
  後退代入を保ち、単一のガウス消去パスで逆行列を生成する。

- [ ] **Step 1: 対象を確認**

`m5_inverse` は現在 `m5_solve` を 5 回呼び、同じ行列に対し毎回ピボット選択と消去を繰り返す。
確認: `programs/include/rans/time/block_linalg.hpp` の宣言を変えない。

- [ ] **Step 2: 実装**

ピボット選択・行交換・前進消去・後退代入の抽出条件・評価順を、`m5_solve`（既存）と
**同一の演算列**で行う。具体的な参照点:
- ピボット: `for col = 0..4` で `piv` を `a[col,col]` と `a[r,col]`（r>col）の絶対値中最大から選ぶ
  （既存 `m5_solve` と同じ規則）。`best <= 0.0` は失敗。
- 行交換: `a` と `inv` の同一行を swap し `inv` も `rhs` 相当に保持する。
- 前進消去: `f = a[r,col]/d`、`f == 0.0` をスキップ、`for k = col..4` で消去、
  `inv[r,rhs] -= f * inv[col,rhs]`。
- 後退代入: `for i = 4..0`、`s = inv[i,rhs] - sum_{k=i+1..4} a[i,k]*inv[k,rhs]`、
  `inv[i,rhs] = s / a[i,i]`。

（これらは既存コードと同一演算なので結果はビット一致）

- [ ] **Step 3: ビルド＋計測**

Run:
```bash
uvx cmake --build build -j"$(nproc)"
./build/perf_bench --mode residual --nx 256 --ny 96 --recon upwind4 --flux slau --steps 50 --repeats 3 --out /tmp/opencode/after_m5inverse_residual.json
./build/perf_bench --mode newton --nx 128 --ny 96 --recon upwind4 --flux slau --steps 20 --repeats 2 --out /tmp/opencode/after_m5inverse_newton.json
```
Expected: residual checksum が baseline と一致（`16.399237997847962`）。

- [ ] **Step 4: Commit**

```bash
git add programs/src/time/block_linalg.cpp
git commit -m "perf: m5_inverse を1パス消去へ（同一ビット）"
```

---

## Task 3: Line-SGS で不要な bdiag_inv_ を作らない（P0・ビット一致）

**Files:**
- Modify: `programs/include/rans/time/newton_preconditioner.hpp`
- Modify: `programs/src/time/newton_preconditioner.cpp:172-175`（`build_block_diags` 署名の拡張）
- Modify: `programs/src/time/line_sgs_preconditioner.cpp`（`build()` の順序変更＋失敗列フォールバック）

**Interfaces:**
- Consumes: `LineSgsPreconditioner::ensure_line_cache()` が返す `structured_ok_`。
- Produces: `build_block_diags(mesh, gas, prim, ptc_diag, bool compute_inverse = true)`。
  成功列は `bdiag_inv_` を計算しない。失敗列のみフォールバック用に計算する。
  `LineSgsPreconditioner` の公開 API は変えない。

- [ ] **Step 1: テストを先に**

失敗列に対して従来通り `bdiag_inv_` フォールバックが効く（既存テスト）
`programs/tests/gates/s5_navier_gate.cpp` および `s6_sa_gate` が既存ベースで緑である
ことを基準に確認（変更前後とも pass 必須）。これは変更後の Gate 検証として実行する。

- [ ] **Step 2: 実装**

変更内容:
1. `build_block_diags` にデフォルト引数 `bool compute_inverse = true` を追加する。
   `false` のとき逆行列計算をスキップ（`m5_zero(bdiag_inv_[c])` 相当もしない。空配列でよい）。
2. `LineSgsPreconditioner::build()` の順序を
   `build_scalar_diags()` → `ensure_line_cache(mesh)` → `build_block_diags(..., structured_ok_ ? false : true)` →
   列並列 `build_col` の順序へ変更する。
3. `build_col` 内: `factor_block_tridiagonal` で失敗した列は、その列（`j = 0..ny_-1`、
   `c = i + nx_*j`）を `m5_inverse` で計算して `bdiag_inv_[c]` に設定（失敗時のフォールバックは
   `m5_zero(bdiag_inv_[c])` + 対角注入を `build_block_diags` と同一の動作にする）。
4. `!structured_ok_`（非構造）時は従来通り全セル `bdiag_inv_` を計算する。

- [ ] **Step 3: ビルド＋計測**

Run:
```bash
uvx cmake --build build -j"$(nproc)"
ctest --test-dir build --output-on-failure
./build/perf_bench --mode newton --nx 128 --ny 96 --recon upwind4 --flux slau --steps 20 --repeats 2 --out /tmp/opencode/after_linesgs_newton.json
```
Expected: newton checksum が baseline と一致。

- [ ] **Step 4: Commit**

```bash
git add programs/include/rans/time/newton_preconditioner.hpp programs/src/time/newton_preconditioner.cpp programs/src/time/line_sgs_preconditioner.cpp
git commit -m "perf: Line-SGS の成功列は bdiag_inv_ を作らない"
```

---

## Task 4: 残差パイプラインのビット一致改善（P1）

**Files:**
- Modify: `programs/src/grad/gradient_evaluator.cpp`（`assign` → `resize`）
- Modify: `programs/src/recon/reconstructor.cpp`（`cell_grad_` / `phi_` の `assign` → `resize`、Upwind4 周期面 `reconstruct_faces` を `parallel_for` 化）
- Modify: `programs/src/recon/slope_limiter.cpp`（Venkatakrishnan の `cbrt` キャッシュ化）
- Modify: `programs/src/terms/viscous_term.cpp`（mu_eff/kappa_eff のマージループ・境界面スペクトル半径ループを `parallel_for` 化）
- Modify: `programs/src/terms/source_term.cpp`（セルループを `parallel_for` 化）
- Modify: `programs/src/solver/equation_system.cpp`（`check_finite_flux` を最小インデックスのエラーに保存して `parallel_for` 化）

**Interfaces:**
- Consumes: `parallel_for()` とセル別書き込み（`parallel_for(0, nc, ...)`）。
- Produces: `eq.evaluate()` の直列部の消失（同じ出力）。

- [ ] **Step 1: 変更を 1 施策ずつ行い、各段階で checksum を検証**

各最適化は独立にコミットする。

- [ ] **Step 2A: gradient_evaluator.cpp の `assign` → `resize`**

変更点:
```cpp
grad_u.resize(3 * nc);  // 旧 grad_u.assign(3*nc, 0.0)
grad_v.resize(3 * nc);
grad_w.resize(3 * nc);
grad_T.resize(3 * nc);
```
退化ステンシル（rank <= 0）のセルは `parallel_for` 内で 4 成分を 0.0 に書く。
（`st.rank <= 0` のときは現行もスキップしているため、`resize` で作った未初期化領域は
  そのセルの3要素 + grad_T 3要素 を **明示的に 0.0 に代入** することが必須）

- [ ] **Step 2B: reconstructor.cpp（Muscl）の `cell_grad_` / `phi_` の assign → resize**

- [ ] **Step 2C: slope_limiter.cpp（Venkatakrishnan）の `eps3_` キャッシュ化**

`ensure_limiter_csr` が `true`（再計算が必要）を返した直後に `eps3_[c]` を 1 回だけ
`k_ * std::cbrt(mesh.cell_volume[c])` で計算して保持し、`parallel_for_heavy` 内から削除する。
丸め順を同一に保つため `kh * kh * kh` の式は変えない（変更はキャッシュの有無のみ）。

- [ ] **Step 2D: viscous_term.cpp / source_term.cpp / equation_system.cpp / Upwind4 周期面を `parallel_for` 化**

各領域はセル/面別書き込みで独立。`check_finite_flux` は最小インデックスの例外
として保存して後で投げる（例外メッセージの bit 同一 vs cell 順の決定的な最小を保つ）。

- [ ] **Step 3: ビルド＋計測**

Run:
```bash
uvx cmake --build build -j"$(nproc)"
./build/perf_bench --mode residual --nx 256 --ny 96 --recon upwind4 --flux slau --steps 50 --repeats 3 --out /tmp/opencode/after_residual_fixes_residual.json
```
Expected: checksum が baseline と同一。

- [ ] **Step 4: Commit（Step 2A–2D を1コミットにまとめる or 施策ごとに分割）**

```bash
git add programs/src/grad/gradient_evaluator.cpp programs/src/recon/reconstructor.cpp programs/src/recon/slope_limiter.cpp programs/src/terms/viscous_term.cpp programs/src/terms/source_term.cpp programs/src/solver/equation_system.cpp
git commit -m "perf: residual pipeline cleanup (resize, cbrt cache, parallel loops)"
```

---

## Task 5: Newton ステップの冗長な残差評価を削除（P1）

**Files:**
- Modify: `programs/include/rans/time/gmres_solver.hpp`（`solve` にオプショナルの capture out-param 追加）
- Modify: `programs/src/time/gmres_solver.cpp`（final matvec の出力を capture）
- Modify: `programs/src/time/newton_krylov_integrator.cpp`（capture 結果で `jdx_` を埋める＋線探索受理点の ws 引き継ぎ）

**Interfaces:**
- Consumes: `gmres_solver.hpp` の `solve()`。
- Produces: `jdx_` の算出に GMRES 内部の最終 matvec 出力を流用（フル再評価を1回削除）。
  線探索後、受理点の ws を次ステップ初期評価の代わりに再利用（フル再評価を1回削除）。

- [ ] **Step 1: GmresSolver::solve に capture out-param を追加**

```cpp
GmresResult solve(std::span<const double> b, std::vector<double>& x,
                  const LinearOp& matvec, const LinearOp& precond_apply,
                  const GmresConfig& cfg,
                  std::vector<double>* out_matvec_capture = nullptr);
```
変更点は最後の restart ループの `matvec(ysol_, r_)` 直後で capture するだけ:
```cpp
matvec(ysol_, r_);
if (out_matvec_capture != nullptr) *out_matvec_capture = r_;
```
（`r_ = b − matvec(ysol_)` の上書きより前に capture すること）

- [ ] **Step 2: newton_krylov_integrator.cpp の `jdx_` を capture 結果で構成**

GMRES 受信直後、`dx_ *= scale[k]` の次、従来の `eval_j_dir(dx_, jdx_)` の
代わりに、capture 済みのベクトルを `jdx_` へコピーする。**コピーが1回 (~600KB) 程度で
フル再評価 (~10ms) よりはるかに軽い**と確認する。`slope` / `lin_res` / `cos_slope` の
算出は従来のまま。

- [ ] **Step 3: 線探索受理点を next step へ引き継ぐ**

実装方針（ビット一致）:
- `step()` の冒頭で `skip_eval_next_step_ == true` のとき `ws` は再利用でき、その ws が
  受理点の残差評価を表している。次ステップ: `skip_eval_next_step_` を消費しつつ
  `eq.evaluate(mesh, gas, states, ws)` をスキップする。`gas.to_primitive_batch(states, prim_)` は
  従来通り（状態同一・コストは小さい）。
- 受理点の `ws` が `probe_ws_` なので `ws.swap(probe_ws_)` で受け渡す。
- `skip_eval_next_step_ == true` を設定するのは**受理して `states` を差し替えた直後の**
  経路のみ。`continue`（再試行・CD リトライ）の経路では再利用を禁止する。
- `cached_mesh_` / `states.size()` の変化時は `skip_eval_next_step_ = false` に戻す。

- [ ] **Step 4: ビルド＋計測**

Run:
```bash
uvx cmake --build build -j"$(nproc)"
ctest --test-dir build --output-on-failure
./build/perf_bench --mode newton --nx 128 --ny 96 --recon upwind4 --flux slau --steps 20 --repeats 2 --out /tmp/opencode/after_jfnk_newton.json
```
Expected: checksum が baseline と一致。ms/step が改善。

- [ ] **Step 5: Commit**

```bash
git add programs/include/rans/time/gmres_solver.hpp programs/src/time/gmres_solver.cpp programs/src/time/newton_krylov_integrator.cpp
git commit -m "perf: eliminate redundant residual evaluations in Newton-Krylov"
```

---

## Task 6: 直列ループの並列化（P1）

**Files:**
- Modify: `programs/src/time/newton_preconditioner.cpp`（`build_scalar_diags` の面ループ・セルループ・`apply_scaled`）
- Modify: `programs/src/time/newton_krylov_integrator.cpp`（`pack_residual`, `add_direction`, `add_ptc_diagonal`, `relative_system_residual`）

**Interfaces:**
- Consumes: `parallel_for()`。
- Produces: 各ループをセル独立の `parallel_for` 化。

- [ ] **Step 1: 実装**

- [ ] **Step 2: ビルド＋計測**

```bash
uvx cmake --build build -j"$(nproc)"
./build/perf_bench --mode newton --nx 128 --ny 96 --recon upwind4 --flux slau --steps 20 --repeats 2 --out /tmp/opencode/after_parallel_newton.json
```

- [ ] **Step 3: Commit**

```bash
git add programs/src/time/newton_preconditioner.cpp programs/src/time/newton_krylov_integrator.cpp
git commit -m "perf: parallelize serial loops in preconditioning and JFNK"
```

---

## Task 7: 測定ドライブ＋報告

**Files:**
- Create (measurement artifact): `results/S5/accel_report.md`（Git 追跡外記録）

- [ ] **Step 1: 最終計測（同一条件・3回実行・中央値とばらつき）**

Run:
```bash
for i in 1 2 3; do
  ./build/perf_bench --mode residual --nx 256 --ny 96 --recon upwind4 --flux slau --steps 50 --repeats 3 --out /tmp/opencode/final_residual.json
  ./build/perf_bench --mode newton --nx 128 --ny 96 --recon upwind4 --flux slau --steps 20 --repeats 2 --out /tmp/opencode/final_newton.json
done
```

- [ ] **Step 2: 報告形式（施策ごと）**

各施策について記録:
```
N 施策: 対象構成 / 変更前後 ms / Newton steps・GMRES matvec 総数 / checksum / 同じ収束条件までの実時間 / 品質検証結果
```

- [ ] **Step 3: 数値品質の最終確認**

```bash
./build/blasius_verification --quick        # 既存 quick 経路
```
（Blasius 全格子検証は時短のため quick を限定的に使う。詳細値は ctest（16/16）と
 `results/S5/acceptance.json` を併せて報告）

- [ ] **Step 4: コミット**

```bash
git add results/S5/accel_report.md
git commit -m "perf: numerical acceleration final report"
```

---

## Self-Review（実装着手時に再確認）

- [ ] Spec coverage: 各タスクに 1 段階のテスト（性能＋checksum 一致）を持つ。Gate はテストとして残る。
- [ ] ビット一致: 各施策の Expected が"checksum 一致"を要求する。
- [ ] Proportion: plan は ~150 行・code は Task 2/5 の実装のみ inline で示す。
- [ ] Review Focus: Task 4 の退化ステンシル 0 埋め・Task 5 の 2 つ目の点はチェック済み。
- [ ] 既存コードの衝突検出: `build_block_diags` を `bool compute_inverse = true` で拡張し
      他の caller（`ScalarJacobiPreconditioner`、テスト）はデフォルト true で動くこと。
