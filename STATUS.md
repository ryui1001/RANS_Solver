# STATUS（最新状態サマリ）

> 過去の詳細ログ（2026-11-06〜11-16）は [docs/status_archive_20261116.md](docs/status_archive_20261116.md) に退避済み。

## 段階承認状況（正本）

| Stage | Status | 承認日 | 備考 |
|---|---|---|---|
| S1 | approved | 2026-11-08 | PASS |
| S2 | approved | 2026-11-09 | PASS |
| S3 | approved | 2026-11-11 | PASS（`c20759f`、Roe + Upwind4） |
| S4 | approved | 2026-11-16 | ACCEPTANCE PASS（23/23、`V5_nonlinear` / `upwind_bound=OFF`） |
| S5 | in_progress | — | **全必須基準 PASS（`s5_pass_claimable: True`, 0 failed）・`s5-dev` 高速化統合完了・S5.5 前処理強化完了（採用不成立＝既定維持）・人間の Stage close 承認待ち** |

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

## S5 の現在状態（`in_progress` — 全必須項目 PASS、`s5-dev` 高速化統合済み、承認待ち）

### 実装・既定ソルバ
- **既定 Blasius 検証構成**: `SlauFlux` + `Upwind4`（一様 $x$ 格子）+ `OutflowPressure` + `Riemann` + `Newton–Krylov GMRES + Line-SGS` + 格子連続法（`grid_seq=true`）+ `bc_max <= 5e-11` ポーリッシュ。（流束既定は 2026-11-20 人間決定で L2Roe から変更・従来既定は `--flux l2roe` で選択可）
- **並列既定**: `max_threads()` 既定は `min(アフィニティ内物理コア数, 6)`（2026-11-20 変更・過剰並列対策。`RANS_THREADS`/`OMP_NUM_THREADS` の明示指定が優先。集約はスレッド数非依存で数値不変）。
- **GMRES 既定 restart 120**（2026-11-21 スキャン採用・`GmresConfig`。事前宣言基準「3 格子合計収束 wall が 360 比 +15% 以内の最小 restart」の充足は 360/240/160/120 で最小 120。80 は 64×48 が 300 steps 内未収束）。新既定の本番受入は **①〜④ 全格子 PASS**（3 格子合計 wall 1679.5 s = 360 基準比 −22.6%・④ ×0.53/×0.77/×0.83 へ裕度拡大・e_max_cf は 360 受入とビット一致＝収束解不変）。② bc_max は低 restart で単調悪化するため polish を「bc 再評価つき最大 3 回×60 steps・tol 係数 0.1」へ強化して達成（基準 5e-11・発動条件 >5e-11 は不変・②達成済み実行には無作用）。効果: GMRES 基底 =(m+1)×5cell×8B が 14.4→4.8 kB/cell・600 万 cells 換算 ~118 GB（破綻）→ ~64 GB。実測表は `docs/s5_implementation.md` の 2026-11-21 restart スキャン節。
- **S5.5 前処理強化（2026-11-21 完了・判定「不成立＝現既定維持」）**：観測強化（`matvecs_max_step`・EW eta 分布・`precond_apply_s`・前処理実効値 JSON 記録・数値不変をフルラダー再実行でビット一致確認）と前処理部品の拡充を実施。実測結論: ①既存ノブ（omega/diag_mult/low_mach）に matvec/step の伸びなし（256×96 で 117〜120・消化率 1.01 不変・omega>1.0 は Newton line search 発散・1.0 が両方向局所最適）②nsweeps 2/3 は matvec/step を下げず apply 占比 17→53% のみ（品質頭打ち・誤差源はヤコビアン忠実度側）③RedBlackGS（列並列・既定 sym のまま `--scheme rb` 選択可）は実時間 s/dec −11% だが step あたり品質は xgs が上。**採用候補 rb+lm0+nsweeps2+restart80 のフル受入で C1/C3 不成立**（64×48 が 300 steps 内未収束・ratio 3.01e-05・全 step で matvec 予算枯れ 81/80。C4 cf 一致・C2 wall 1008.9 s は未収束打ち切りのため無効）。既定は restart 120・SymmetricLineGS・low_mach on・nsweeps 1 のまま。restart 80 の成立には前処理の消化率 1.01 打破（P4 ヤコビアン忠実度・解析的 J·v）が前提。表・機序・再現コマンドは `docs/s5_5_preconditioning.md`、機械判定は `programs/tools/judge_s55.py`。新規 CLI: `--scheme sym|rb`・`--nsweeps`・`--omega`・`--diag-mult`・`--low-mach`（既定＝現行・rb は 1/6 スレッドビット一致確認済み）。
- **数値流束部品棚**: `RoeFlux` / `LowMachRoeFlux`（=L2Roe・**従来の本番既定**・`--flux l2roe` で選択可・参考基準 JSON は l2roe 実行のまま）/ `RusanovFlux` / `CentralFlux`（診断）/ `AusmFlux`（AUSM⁺ᵘᵖ・Liou 2006・2026-11-20 追加・`--flux ausm`。Gate 全 PASS・perf は L2Roe 同等だが、Blasius 本番構成（M=0.100）では既定係数で全格子 Newton 中止（機序=圧力連成項 Mp∝Kp/f_a・Kp=1/16 で 64×48 は回避と実測）。**本番既定には不採用（2026-11-20 人間決定）。「選択可能部品として維持」であり `--flux ausm` で利用可・決定時点の既定は l2roe 維持（本日後続の既定切替は下記 SlauFlux 項参照）**。`docs/s5_implementation.md`）/ `ShusFlux`（立石博士論文 Eq.4.12-4.19・2026-11-20 追加・`--flux shus`。Gate 全 PASS。採用テストは ①②④ 全格子合格だが **③ が 128×64（cf 1.81% > 上限 1.58%）・256×96（1.41% > 上限 1.16%）で未達 → 不合格**）/ `SlauFlux`（SU2 ausm_slau kernel 準拠・Δp 散逸項係数は 2026-11-21 B案人間承認で**開発者系 χ/2aF（½ 内側）**へ切替済み（コミット `cbf189d`。旧 spec 採用の ½ 外側 χ/aF は散逸係数 2 倍の既知変種で、開発者公開文献（Kitamura-Shima JCP 245 (2013) Eq.2.3i・ECCOMAS CFD 2010 Eq.4c・CiCP 10(1) 2011 Eq.2.9c）と SU2 v8.6.0 `ausm_slau.cpp` L760 のいずれとも不一致、½ 外側形は第 3 者 arXiv:2502.02570 Eq.3.4 とのみ一致。原文 AIAA J 49(8) 2011 は有料未取得。spec・kernel・Gate 期待値・コメント同時更新）。2026-11-20 追加・`--flux slau`。Gate 全 PASS（SLAU 列は B案係数で再転記済み・静止接触 m=−0.401514 は旧値 −0.803028 の厳密半減）。**採用テストを新係数で再実行し ①〜④ 全格子合格（2026-11-21・HEAD `cbf189d`）**（cf 2.27/1.10/0.71%・bc_max ≤ 2.38e-11（占有 48%）・ratio ≤ 9.70e-9（占有 97%）・wall ≤ 1.5× l2roe（最大 ×1.39）・既定形状（`--flux` なし）は 3 格子の全収束量が `--flux slau` とビット一致）。裕度小: SHUS 64×48 `ratio=9.24e-9`（上限 1e-8 の 92%）・SLAU 64×48 `ratio=9.70e-9`（97%）は再実行で境界を割る可能性が残る（bc_max は旧 4.29e-11=86% から裕度拡大）。**2026-11-20 人間決定により本番既定を SlauFlux へ変更**（`blasius_verification` 既定 `flux_mode=slau`・根拠は採用テスト ①〜④ 全格子合格。l2roe は選択可能部品へ降格。SHUS は③不合格のまま選択可能部品として棚維持で人間確認済み）。`docs/s5_implementation.md` の 2026-11-20 ShusFlux/SlauFlux 節）。AUSM の既定係数は `AusmParams{Kp=1/4, Ku=3/4, sigma=1, M_coaf=1e-2}`（コンストラクタ注入可）。
- **不成立・非採用とした代替案**:
  - `Roe` + `NoLimiter`（`64x48`）: `ratio=4.07e-5` で停滞・`cf_max=0.053`（低マッハ数散逸過大）。
  - `L2Roe` + `MUSCL(κ=1/3)` + `Venkatakrishnan` / `VanAlbada`（`kRt=1.0, fmin` 含む）: `64x48`（`cf_max=0.0369`）は収束しても `128x64` で line-search 停滞・abort（非滑らか制限関数と Newton 法の不整合）。
  - `L2Roe` + `MUSCL(κ=1/3)` + `NoLimiter`（一様格子、`mcut=0` / `0.3`）: 前縁特異点由来の $2\Delta x$ 振動が `x/L=0.1` に残り `p_obs_cf = -0.45`（`d1_cf < d2_cf`）。
  - `L2Roe` + `MUSCL` + `x_cluster=2.0`（`mcut=0` / `0.3`）: `p_obs_cf = 1.252` / `0.996`（`1.5` 未達）。

### 計算高速化統合（`s5-dev` マージ＋新規部品への横展開完了・2026-11-19）
- **`s5-dev` 統合内容**: Task 1〜9 完了（GMRES 並列・Line-SGS 列並列は main 統合後に既定 ON へ転換、下記 Batch 1 参照）、VK リミッタのセル別 CSR 並列化、LU-SGS スイープ CSR 化＋周期面判定 $O(P+B)$ 化、`parallel_for` 閾値 `4096→512`（採用 13 / 却下 3〔Task 10・Task 15・B3〕 / 中止 1〔Task 10〕）。
- **マージ後の高速化 (2026-11-19, bit-match コントラクト終了; 数値 PASS は Gate の相対許容誤差により保証)**: バッチ1では GMRES 並列リダクションと Line-SGS 列並列をデフォルトの ON に切り替え (`RANS_GMRES_PARALLEL=0` / `RANS_LINE_PARALLEL=0` で無効化; Newton 128×96 で **1.369×** を計測)。バッチ2では flux/recon/viscous の評価ごとの周期ペアループ5つを並列化 (Newton 128×96 プロダクションパス `l2roe+muscl_va` がさらに **1.130×**, 1208 → 1070 ms/step; lusgs 128×96 **1.179×**)。バッチ3では GMRES `vbuf_` 基底バッファのソルブごとのゼロ埋めを削除 (**1.013×**; 読み取りの前には常に current-call 書き込みが行われる)。
- **新規部品への同等高速化適用**:
  - `LowMachRoeFlux`: `compute_faces_impl<bool LowMach>` テンプレートにより `wL/wR` 再利用＋2-pass `parallel_for`＋例外退避＋固定順集約を適用（ループ内分岐ゼロ）。
  - `VanAlbadaLimiter`: `VenkatakrishnanLimiter` と `LimiterCsrCache`／`ensure_limiter_csr`／`gather_neighbour_minmax` を共有し、メッシュ毎 CSR 構築（非周期境界面除外）・固定チャンク `g_min/g_max` 並列還元・メンバ作業領域再利用（毎ステップ確保ゼロ）・ビット一致を達成。
- **並列・ビット一致実測（`perf_bench`、RANS_THREADS=1 vs 6）**:
  - `residual 256×96`: `upwind4+l2roe` `18.90 → 13.55 ms`（**1.39×**）、`muscl_va+l2roe` `31.14 → 15.53 ms`（**2.01×**）、`muscl+roe` `26.45 → 14.32 ms`（**1.85×**）— 全件 checksum/L2 完全一致。
  - `lusgs 128×64 (30 steps)`: `muscl_va+l2roe` `13.15 → 7.74 ms`（**1.70×**）— `residual_checksum`/`state_checksum` 17 桁完全一致。

### 検証状況（統合後・最新確定値）
- **CTest**: `uvx --from cmake ctest --test-dir build --output-on-failure` — **8/8 PASS**（Gate 4 + verification 3 + `perf_bench_smoke`）。
- **Blasius 3格子系列（`results/S5/blasius.json`）**:
  - `64x48`: `steps=110`, `ratio=7.866e-9`, `bc_max=2.347e-11`, `e_max_u=0.004771`, `e_max_cf=0.021305`, `wall=381.9s`（統合前 `393.6s`）
  - `128x64`: `steps=72`, `ratio=1.055e-10`, `bc_max=2.134e-11`, `e_max_u=0.002808`, `e_max_cf=0.010846`, `wall=951.6s`（統合前 `879.2s`）
  - `256x96`: `steps=101`, `ratio=2.263e-10`, `bc_max=1.834e-11`, `e_max_u=0.003032`, `e_max_cf=0.006613`, `wall=3374.8s`（統合前 `3769.5s`）
  - 格子収束次数: **`p_obs_u = 1.9641 >= 1.5`**, **`p_obs_cf = 1.8450 >= 1.5`**（`S5-C-06`・`S5-R-07` ともに **PASS**）。
- **S5 受入判定（`results/S5/acceptance.json`）**: `python3 programs/tests/s5/acceptance.py --root .` — **`all_required_pass: True`**, **`s5_pass_claimable: True`**, **`failures: none`**（exit 0）。
- **残課題**: S5 自体の技術的未達項目なし。S5.5 前処理強化は完了（採用基準 C1/C3 不成立→既定維持・機序記録済み）。人間の判断待ち: (i) Stage 5 close 承認、(ii) restart 80 挑戦へ次段（P4 ヤコビアン忠実度・解析的 J·v）へ進むかの可否。

---

## 環境・運用制約
- S10 前で停止、GPPS は S1〜S9 工程から不可視、datasets 読取専用（`datasets/`・`results/` の Git 登録禁止、force push 禁止）、S1–S4 保護。開発途中でも検証済みコードの `git push` は許可（2026-11-19改訂）。
