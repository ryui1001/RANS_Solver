# STATUS（最新状態サマリ）

> 過去の詳細ログ（2026-11-06〜11-16）は [docs/status_archive_20261116.md](docs/status_archive_20261116.md) に退避済み。

## 段階承認状況（正本）

| Stage | Status | 承認日 | 備考 |
|---|---|---|---|
| S1 | approved | 2026-11-08 | PASS |
| S2 | approved | 2026-11-09 | PASS |
| S3 | approved | 2026-11-11 | PASS（`c20759f`、Roe + Upwind4） |
| S4 | approved | 2026-11-16 | ACCEPTANCE PASS（23/23、`V5_nonlinear` / `upwind_bound=OFF`） |
| S5 | in_progress | — | **全必須基準 PASS（`s5_pass_claimable: True`, 0 failed）・人間の Stage close 承認待ち** |

### 承認・許可系統の運用ルール（2026-11-17 改訂）
- **人間の承認対象（3点のみ）**:
  1. 各Stageのcriteria初期設定
  2. criteria自体の途中変更・緩和
  3. Stageの最終完了（close）および次Stageへの移行宣言
- **AIの自律裁量**: criteriaを満たすための実装手段（計算手法の変更、高次化、当初計画外の機能追加、ソルバ/リミッタの切り替え等）は、**人間の事前承認なしで自律実行**する（理由・実測結果の丁寧な説明・記録は必須）。
- 前段階の SHA 固定および前段階の未達状態による後続段階の自動停止は廃止済み。
- 提案書 Markdown のバイト単位 SHA 凍結チェックおよび実装オプション固定は廃止済み。

---

## S4 の確定状態
- **判定**: **ACCEPTANCE PASS**（23/23 必須 ID 通過、`failed_required_ids = []`、`acceptance_ok = true`）。
- **構成**: `MUSCL2` + `VK-eps`（`K=1.0`）+ `upwind_bound = OFF`（本番既定も OFF 承認済み）。
- **A-02 参照**: S3 と分離した非線形等エントロピー単純波（`V5_nonlinear`、特性曲線 Newton 法）を使用（`p_obs_min = 1.9682 >= 1.9`）。

---

## S5 の現在状態（`in_progress` — 全必須項目 PASS、承認待ち）

### 実装・既定ソルバ
- **既定 Blasius 検証構成**: `L2Roe` + `Upwind4`（一様 $x$ 格子）+ `OutflowPressure` + `Riemann` + `Newton–Krylov GMRES + Line-SGS` + 格子連続法（`grid_seq=true`）+ `bc_max <= 5e-11` ポーリッシュ。
- **不成立・非採用とした代替案**:
  - `Roe` + `NoLimiter`（`64x48`）: `ratio=4.07e-5` で停滞・`cf_max=0.053`（低マッハ数散逸過大）。
  - `L2Roe` + `MUSCL(κ=1/3)` + `Venkatakrishnan` / `VanAlbada`（`kRt=1.0, fmin` 含む）: `64x48`（`cf_max=0.0369`）は収束しても `128x64` で line-search 停滞・abort（非滑らか制限関数と Newton 法の不整合）。
  - `L2Roe` + `MUSCL(κ=1/3)` + `NoLimiter`（一様格子、`mcut=0` / `0.3`）: 前縁特異点由来の $2\Delta x$ 振動が `x/L=0.1` に残り `p_obs_cf = -0.45`（`d1_cf < d2_cf`）。
  - `L2Roe` + `MUSCL` + `x_cluster=2.0`（`mcut=0` / `0.3`）: `p_obs_cf = 1.252` / `0.996`（`1.5` 未達）。

### 検証状況（最新確定値）
- **CTest**: `uvx --from cmake ctest --test-dir build --output-on-failure` — **7/7 PASS**（4 Gate + 3 verification quick）。
- **Blasius 3格子系列（`results/S5/blasius.json`）**:
  - `64x48`: `steps=109`, `ratio=8.18e-9`, `bc_max=4.66e-11`, `e_max_u=0.00477`, `e_max_cf=0.02131`
  - `128x64`: `steps=73`, `ratio=9.30e-11`, `bc_max=2.11e-11`, `e_max_u=0.00281`, `e_max_cf=0.01085`
  - `256x96`: `steps=100`, `ratio=2.33e-10`, `bc_max=1.54e-11`, `e_max_u=0.00303 <= 0.02`, `e_max_cf=0.00661 <= 0.03`
  - 格子収束次数: **`p_obs_u = 1.9641 >= 1.5`**, **`p_obs_cf = 1.8450 >= 1.5`**（`S5-C-06`・`S5-R-07` ともに **PASS**）。
- **S5 受入判定（`results/S5/acceptance.json`）**: `python3 programs/tests/s5/acceptance.py --root .` — **`all_required_pass: True`**, **`s5_pass_claimable: True`**, **`failures: none`**（exit 0）。
- **残課題**: 技術的未達項目なし。人間の Stage 5 close 承認待ち。

---

## 環境・運用制約
- S10 前で停止、GPPS は S1〜S9 工程から不可視、datasets 読取専用（`datasets/`・`results/` の Git 登録禁止、force push 禁止）、S1–S4 保護。開発途中でも検証済みコードの `git push` は許可（2026-11-19改訂）。

