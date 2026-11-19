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

## S5 の現在状態（`in_progress`）

### 実装・既定ソルバ
- 既定定常ソルバ: LU-SGS 疑似時間（`S5_STEADY_CFL=8`）。
- 不成立・非推奨の記録済み試行:
  - Newton–Krylov（`s5_newton.cpp`）: 診断用・非既定。前処理の尺度修正後、小格子の1000 stepで残差比 `7.69e-7`（`1e-8` 未達）。
  - line-implicit block SGS（`s5_steady.cpp`）: 点 LU-SGS と数値的に同等（`0.48215` vs `0.48229` @20k grid0）。
  - FAS 多重格子（`s5_blasius.cpp`, `S5_FAS`, default off）: 補正が壁法線運動量に集中し全変種が発散（未成立の opt-in 診断機能として残置）。

- S4 の面流束・残差組立の並列化を導入済み。`S3_THREADS` 既定 1。S5 固有の粘性・熱伝導・Newton 計算は対象外。

### 計算高速化プログラム（2026-11-19・計画: `docs/superpowers/plans/2026-11-19-s5-performance.md`）
- Task 1〜9 完了（既定ビット一致または opt-in）。追加実装: VK リミッタのセル別 CSR
  並列化（`fbbe03a`・ビット一致）、GMRES 並列経路のサイズガード（`c9dea68`・opt-in 修正）、
  LU-SGS スイープ CSR 化＋周期面判定 O(B×P)→O(P+B) 修正（ビット一致。再構築 1 回
  約 0.6 秒→ほぼゼロ、lusgs 256×96 ベンチ median **1.87×**・128×96 1.29×）、
  `parallel_for` 減スレッド閾値 4096→512（ビット一致。lusgs 64×48 **1.39×**・
  residual 48×36 1.17× 等の小〜中メッシュ改善・大メッシュ中立）。
- 実測累積（node3・ABBA paired median・`results/S5/perf/`）:
  - `residual` 256×96: 元基準比 **約 2.17×**（Task 7 時点 1.519× × Task 11 1.426×。既定＝ビット一致）。
  - `newton` 128×96: 既定 **1.24×**（ビット一致）／`RANS_GMRES_PARALLEL=1` 併用 **約 1.6×**
    （dot 丸め順が直列と違うため opt-in 維持・収束経路は軽微に変化しうる）。
- **Task 10（B 案: Jv 接線線形＋限定 FD）は 2026-11-19 のユーザー承認により中止確定**。
  測ったコストモデルでは FD matvec=1 評価 7.64ms のうち接線化で本当に省けるのは
  limiter 相当 ~8% にとどまり、1e-6 一致基準を満たす実装（面毎 FD Jacobian + 連鎖律）でも
  end-to-end 約 1.1× の見込み。基準緩和案は収束経路を変えうるため人間判断として提出し、
  中止（未実装のまま不採用）が承認された。これで高速化プログラム 49 項目すべて確定
  （詳細: `docs/s5_implementation.md` 2026-11-19 Task 10 節）。
- **却下（実測済み・未実装/撤去済み）**: B3 波面 Line-SGS はレベル同期バリア
  ~1.3µs/レベル ≧ 1 レベル作業（0.8〜1.1µs）で 256×96 級まで 0.56〜0.73×、
  1024×192 級のみ 2.40×（マイクロベンチ実測・実装せず）。Roe 接線基底の面
  キャッシュ（Task 15）はビット一致まで実装したが ±3% 未満＋小メッシュ −2%
  退行で revert（sqrt/div は FMA 別ポートで律速せず、48B/面ストリーム追加が
  相殺）。既定枠の残热点 Roe 2.13ms・recon 2.71ms はスループット律速で
  flop 削減系は不感と判明。次の収益候補は Task 10 判断または 1024×192 級での
  B3 再評価。

### 検証状況と残課題
- 正式記録のベースライン（`results/S5/blasius.json`）: 100k steps、残差比 `0.0503 / 0.0520 / 0.0490`、`converged = false`（`incomplete_step_cap`）。
- 20物理コアの隔離診断: 64×48、warm 200 + Newton 1000 step、実時間 438.34 秒、収束せず。S5全体の正式判定や results は更新していない。詳細は `docs/s5_implementation.md`。
- 残っている fail 項目（`results/S5/acceptance.json`）:
  - `S5-C-06`（`b/c/d/e`）・`S5-R-07`: Blasius 定常収束未達（残差比 `~0.05` > `1e-8`）に起因。
  - `S5-A-04`（A-04a 熱流束格子収束）: 誤差が浮動小数点丸め床（`~1.7e-11`〜`8.4e-11`）に張り付き単調減少・次数が出ない。

---

## 環境・運用制約
- S10 前で停止、GPPS は S1〜S9 工程から不可視、datasets 読取専用（`datasets/`・`results/` の Git 登録禁止、force push 禁止）、S1–S4 保護。開発途中でも検証済みコードの `git push` は許可（2026-11-19改訂）。

