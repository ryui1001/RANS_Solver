# STATUS（最新状態サマリ）

> 過去の詳細ログ（2026-11-06〜11-16）は [docs/status_archive_20261116.md](docs/status_archive_20261116.md) に退避済み。

## 段階承認状況（正本）

| Stage | Status | 承認日 | 備考 |
|---|---|---|---|
| S1 | approved | 2026-11-08 | PASS |
| S2 | approved | 2026-11-09 | PASS |
| S3 | approved | 2026-11-11 | PASS（`c20759f`、Roe + Upwind4） |
| S4 | approved | 2026-11-16 | ACCEPTANCE PASS（23/23、`V5_nonlinear` / `upwind_bound=OFF`） |
| S5 | in_progress | — | 許可系統整理済み・Blasius 収束と A-04a が残課題 |

### 承認・許可系統の運用ルール（2026-11-16 単純化）
- 前段階の SHA 固定および前段階の未達状態による後続段階の自動停止は廃止済み（`programs/tests/s3/acceptance.py`, `programs/tests/s5/acceptance.py`）。
- 提案書 Markdown のバイト単位 SHA 凍結チェック（`*_FROZEN_SHA256`, `CRITERIA_SHA256`）および実装オプション固定（`upwind_bound` 等）は廃止済み。
- 人間がチャットで「Sx 終了、Sy へ進め」と承認した場合、本表の該当行を更新し、ローカルコミットするだけで完了とする。

---

## S4 の確定状態
- **判定**: **ACCEPTANCE PASS**（23/23 必須 ID 通過、`failed_required_ids = []`、`acceptance_ok = true`）。
- **構成**: `MUSCL2` + `VK-eps`（`K=1.0`）+ `upwind_bound = OFF`（本番既定も OFF 承認済み）。
- **A-02 参照**: S3 と分離した非線形等エントロピー単純波（`V5_nonlinear`、特性曲線 Newton 法）を使用（`p_obs_min = 1.9682 >= 1.9`）。

---

## S4 ホットパス性能調査（`perf/s4-headroom`、未マージ・試験ブランチ）
- 目的: 等価なまま S4（MUSCL2 + VK-eps、`upwind_bound=OFF`）のホットパスを高速化する。
  合格条件は `s4-bench` の checksum 3 値（`17401812440039887604` / `17602710160185226089` /
  `7448963167973079309`）一致。閾値・基準・S1/S2 の tracked source は変更していない。
- 採用: 2パス面ループ並列（`S3_THREADS`、既定1）。パス1で各面流束を独立計算し、パス2で
  セルごとに直列と同一順（面 index 昇順 → periodic exchange 昇順）で加算する。CSR リンクで
  bitwise 一致を保証。スレッドコードは `s3_parallel.cpp`（`-fopenmp` はこのファイルのみ）に
  分離し、直列 TU は OpenMP 無しでビルドする。
- 実測 V6_128 中央値（8 rep 交互計測、最終バイナリ）: 25.74（基準）→ 25.69（1）/ 14.42（2）/
  8.25（4）/ 5.10（8） ms。V6_64 は 6.32 → 6.32 / 3.57 / 2.09 / 1.31 ms。**既定直列は
  退行なし**（0.998、別系列でも 1.000〜1.004）。4 スレッドで 3.1 倍、8 で 5.1 倍。
  1/2/4/8 スレッドすべて checksum 3 値が基準と一致。
- ゲート（最終ソース、`ctest -L s1..s4`）: 直列・`S3_THREADS=4` の両方で
  s1 14/14, s2 7/7, s3 10/10, s4 7/7 pass（skip 0）。
- 不採用（実測記録）: PGO +5.6%、limiter SLP +30%（GCC は FP 除算をベクトル化しない）、
  `-mavx2`/`-march=znver2`/`-funroll-loops` は悪化、`alignas(64)` と検証削減は
  S1/S2・S4-C-04 のため不可（効果も ±1% 未満）、勾配無効・limiter bypass は非等価。
- 詳細と全計測表: `docs/s4_implementation.md`「Attempt 4」。

---

## S5 の現在状態（`in_progress`）

### 実装・既定ソルバ
- 既定定常ソルバ: LU-SGS 疑似時間（`S5_STEADY_CFL=8`）。
- 不成立・非推奨の記録済み試行:
  - Newton–Krylov（`s5_newton.cpp`）: GMRES が零ベクトルを返し破綻（選択可だが非既定）。
  - line-implicit block SGS（`s5_steady.cpp`）: 点 LU-SGS と数値的に同等（`0.48215` vs `0.48229` @20k grid0）。
  - FAS 多重格子（`s5_blasius.cpp`, `S5_FAS`, default off）: 補正が壁法線運動量に集中し全変種が発散（未成立の opt-in 診断機能として残置）。

### 検証状況と残課題
- ベースライン（`results/S5/blasius.json`）: 100k steps、残差比 `0.0503 / 0.0520 / 0.0490`、`converged = false`（`incomplete_step_cap`）。
- 残っている fail 項目（`results/S5/acceptance.json`）:
  - `S5-C-06`（`b/c/d/e`）・`S5-R-07`: Blasius 定常収束未達（残差比 `~0.05` > `1e-8`）に起因。
  - `S5-A-04`（A-04a 熱流束格子収束）: 誤差が浮動小数点丸め床（`~1.7e-11`〜`8.4e-11`）に張り付き単調減少・次数が出ない。

---

## 環境・運用制約（不変）
- ローカルコミットのみ（`git push` 禁止、S10/GPPS 不可視、datasets 読取専用、Strata 停止/再起動禁止、S1–S4 保護）。

