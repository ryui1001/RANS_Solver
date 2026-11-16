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

### `STATUS.md` とアーカイブの記述ルール
- **`STATUS.md`（現在状態の正本・上書き運用）**:
  - 常に「現在の最新状態」だけを記載する（時系列の作業日記を末尾に追記し続けない）。
  - 完了・承認済みステージは正本テーブルと数行の確定要約のみを残し、過去の `BLOCKED` 経緯や試行錯誤の詳細は残さない。
  - 進行中ステージの最新ベースライン・不成立記録・残課題だけを簡潔に維持する（目安 100〜150 行以内）。
- **アーカイブ（`docs/status_archive_YYYYMMDD.md`・追記/保存専用）**:
  - 段階完了時や `STATUS.md` が肥大化した際、旧ログを改変・削除せず日付付きアーカイブへ退避する。
  - 経緯調査用の履歴であり、現在の承認状態・判定の根拠には使わない（正本は常に `STATUS.md`）。
