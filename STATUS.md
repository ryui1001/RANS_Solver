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

- S4 の面流束・残差組立に加え、優先度2-CのS5演算（勾配、粘性/境界flux、定常更新、Newton kernel/vector）をS5専用OpenMP TUで並列化。既定は`S3_THREADS=1`のまま。face集計は旧順序、Newton reductionsとNewton/large-grid sweepはserial。small structured gridのsteady tile sweepのみ依存DAGを守って実行。明示thread requestがS5のaffinity/physical/quota/preference capを超えた場合、S3は変更せず新規S5並列領域をserialにする。
- 2026-11-17 phase 2 の4-thread診断: CPU 36–39（同一NUMA node）、各3回のtotal CLI medianはLU-SGS grid0/1/2で baseline→candidate `0.7167→0.5159 / 1.7173→1.2166 / 5.1481→4.2276 s`。Newton grid2 modes 1/2/5/6は`3.2759→3.0242 / 3.6848→3.4738 / 4.5843→3.5761 / 3.6771→3.2737 s`。ID46のmode5 serial/parallel ablationは記録上 total median `4.3804→3.5750 s`、3 pair exactnessをscoped rereviewが独立確認。ただしserial source snapshot/diff/hashがなく、dispatch-only変更はauthor-reportedで独立監査不能（残存binary/run/hash: `results/S5/phase2/integration-20261117/fixwave/mode5-line-ablation-t4-r3-provenance/`）。mode6はblock-JacobiでID46の根拠にしない。診断でありformal acceptanceではない。詳細・21 ID処置は`docs/s5_implementation.md`。
- request8のfix-wave再計測（grid2 LU-SGS 400 steps、b51 baseline対candidate、各3回）: 4-CPU maskのtotal median `5.7924→5.9418 s`、8-CPU cross-node mask `4.8883→5.0454 s`。candidateはS5側serial fallbackで、従来の39.67 s severe regressionを再現せず。残る小幅差はspeedup主張せず、JSON/work exact。S1–S4および`S3_THREADS` sizingは変更なし。
- Synthetic大格子診断（32,768/131,072/524,288 cells×3回×b51/candidate×1/4 thread）は36/36 numeric digest/output exact、5 steps、abort/timeoutなし。修正版reportとsummaryで9つのsize/repeat四変種組が一致。candidate自身の1→4はresidual 1.31–1.61×、steady_solve wall/5 quotient 1.33–1.35×（初期 residual/normを含む）。b51の既存1→4効果と区別すると、b51 t4→candidate t4はresidual 0.886–0.981（遅い）、steady_solve quotient 1.100–1.164、setup込みharness total 0.973–0.991（1–3%遅い）。524k t4 first-residual 0.305→0.531 s、steady_wallは約0.18 s短縮、total +0.126 s。各内訳の原因は分離せず、setupだけに帰属しない。Synthetic periodic Rusanov/Upwind4、not-Blasius/not-criteria。計時定義・host load/NUMA/swap confoundは`docs/s5_implementation.md`。
- 判断: phase-2 priority-2-C 21 IDのperformance phaseを完了。残るpriority-2非C 32件とpriority-3 16件は未着手であり、今回のphase-2範囲外。新しいoptimization roundは開始せず、default-oneを維持。4-thread結果は計測済み条件に限り、steady wallには有利だがresidual/totalには一様な利得なし。21 ID候補を大格子全般で万能高速化と扱わない。外部ユーザーprocessには介入しない。S5 acceptance未合格・Stage closeではない。

### 検証状況と残課題
- Fix-wave後のOpenMP/no-OpenMP focused suiteは各4/4、CLI comparatorは各11/11 exact。OpenMP Newton grid2 modes0–6とrequest8の両maskでもexact。最終unfiltered full CTestはskipなし55/55 PASS（647.07 s）。S3/S4/S5の保護JSON 8件をbackupからbyte復元しSHA-256一致を確認（[`evidence`](results/S5/phase2/integration-20261117/)、[fix-wave logs/manifests](results/S5/phase2/integration-20261117/fixwave/)）。NASA参照未共有で正式S5 acceptance未合格、criteria/baseline不変。large-grid summary/36 case JSONは[`large-mesh evidence`](results/S5/phase2/large-mesh/)。phase-2 performance phaseは完了したがS5 Stage closeではない。残り32 non-C + 16 priority-3は未着手。
- 正式記録のベースライン（`results/S5/blasius.json`）: 100k steps、残差比 `0.0503 / 0.0520 / 0.0490`、`converged = false`（`incomplete_step_cap`）。
- 20物理コアの隔離診断: 64×48、warm 200 + Newton 1000 step、実時間 438.34 秒、収束せず。S5全体の正式判定や results は更新していない。詳細は `docs/s5_implementation.md`。
- 残っている fail 項目（`results/S5/acceptance.json`）:
  - `S5-C-06`（`b/c/d/e`）・`S5-R-07`: Blasius 定常収束未達（残差比 `~0.05` > `1e-8`）に起因。
  - `S5-A-04`（A-04a 熱流束格子収束）: 誤差が浮動小数点丸め床（`~1.7e-11`〜`8.4e-11`）に張り付き単調減少・次数が出ない。

---

## 環境・運用制約（不変）
- ローカルコミットのみ（`git push` 禁止、S10/GPPS 不可視、datasets 読取専用、Strata 停止/再起動禁止、S1–S4 保護）。
