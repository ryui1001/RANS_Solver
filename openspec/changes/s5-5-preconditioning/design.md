# Design

## 背景と現状（実測で確定している事実）

- 前処理は `LineSgsPreconditioner`（壁法線 5×5 Block-Thomas 直接法＋主流 x 対称 Line-GS 前後進 1 スイープ）。Newton 1 step ごとに build、GMRES へは右前処理で注入（`newton_krylov_integrator.cpp` の `papply`）。`PrecondOptions{omega=1.0, diag_mult=1.0, low_mach=true, lm_mcut=0.05}` は実装済みだが**感度未測定**で CLI 配線もない。
- matvec 予算消化率の実測（2026-11-21 restart スキャン・`results/S5/perf/restart_sweep/accept_r*.json`）: r360 で 330/360・r120 で 120/120・r80 で 81/80。**どの設定でも GMRES が毎 step 予算を使い切っており、前処理の寄与はほぼゼロ**。これが step 単価（r120・256×96 で 3.5 s ≒ matvec 120×残差評価 2 回分）と restart 下限（80 で 64×48 が 1.8e-6 で停滞）の共通原因。
- 基準線（C2 の分母）: 現既定（restart 120・強化 polish・6 スレッド）の 3 格子合計 wall 1679.5 s・e_max_cf 2.2685/1.1001/0.7102%（`results/S5/shus_slau/blasius_slau_r120_pol2.json`）。

## P1: 観測強化＋既存ノブの感度スキャン（新規数値なし）

1. **観測**: 受入 JSON と perf_bench JSON へ次を追加（数値不変・集約経路は触らない）
   - `matvecs_max_step`（run 中最大）— 既存 `last_gmres_matvecs` を max tracking に拡張
   - EW eta の分布要約（min/median/max）— `eisenstat_walker_eta` の呼出値を累計
2. **配線**: `--omega`・`--diag-mult`・`--low-mach 0/1` を `blasius_verification` と `perf_bench` に追加（`PrecondOptions` へ流すだけ）。`LineSgsPreconditioner` の構築時引数化は既存
3. **スキャン**: 256×96 単独格子・格子連続シード再現は重いので perf_bench の warm 起動（LUSGS 50 steps）で近似し、`omega {1.0,1.2,1.4} × low_mach {on,off} × diag_mult {1.0,1.1}` の 12 点で matvec/step・step 時間を測定。**指標は matvec/step 単価換算の収束速度（ratio 低下率/秒）**。勝者が 1.0 系なら P2 へ（ノブに伸びなしという情報自体を記録）

## P2: 主流スイープ数 `nsweeps`

- `PrecondOptions` に `int nsweeps = 1`（既定 1＝現行動作・ビット一致）。apply の x 方向 GS を `nsweeps` 回繰り返す
- 期待: 品質↑と apply コスト↑のトレードオフ。P1 と同一 probe で `nsweeps {1,2,3}` を測り、**net（秒/デケード）で勝る値**を記録。3 でも matvec/step が 60% 以下にならないなら前処理品質の頭打ちと判定し、P3 の価値が上がる

## P3: 主流方向 赤黒 Gauss-Seidel（TCPGS-RBGS 系）

- x 方向ラインを赤/黒に 2 色塗り分け、同色は**列が独立**（apply を並列化可能・現行逐次 x-sweep の対極）。色内は y 方向 Block-Thomas、色間に 1 回の前後進スイープ相当の結合を残す（立石論文 §4.1.5 の TCPGS 構造）
- `PrecondOptions` に `enum StreamScheme { SymmetricLineGS, RedBlackGS }`（既定は実測で確定・切り替え可能）
- 品質は x-sweep より弱くなり得るため `nsweeps {1,2}` と組み合わせで探る。**副次効果**: 列独立化により `set_parallel_columns` が streamwise でも効き、既定 6 スレッド上限の再スキャン（残課題）へ接続する
- 実装は新ファイルではなく `line_sgs_preconditioner.cpp` の scheme 分岐（build で色を決定し apply で選択）。ループ内分岐ゼロ原則に従い scheme は呼び出し外での関数選択で実装

## 判定プロトコル（基準は事前宣言済み・動かない）

1. probe（256×96 単独・perf_bench または単独格子受入）で matvec/step と収束速度の地図 → 上位 2 構成のみフルラダー（36 分/点）へ
2. 勝者構成で restart ラダー再演 {80, 60, 40}。**C3: 採用 restart ≤ 80**（80 で 64×48 が 300 steps 内収束必須）
3. 最終候補のみフル受入 3 格子で **C1（①〜④全格子 PASS・人間承認値）／C2（合計 wall ≤ 1344 s = 1680×0.8）／C4（e_max_cf が基準線と一致）**を判定。全充足時のみ `GmresConfig`/`PrecondOptions` 既定変更＋受入再実行＋docs/STATUS/PR 記録
4. 記録: `results/S5/precond/`（JSON・ログ）＋ `docs/s5_5_preconditioning.md`（手法・感度表・不成立構成の機序）

## リスクと退路

- **① の 64×48 裕度 97%** が最大の急所。前処理で Newton 経路が変わり 1e-8 を割る可能性がある → 割れたら「実行した≠合格」として人間へ報告。既定（r120・現前処理）は git に保持済みで即復帰可
- probe（perf_bench warm 起動）と本番（格子連続）の系差 → probe は**順位付け専用**。採用判定は常に本番モード受入のみ
- 計算時間: probe 12〜18 点×5〜15 分＋フルラダー 2〜4 点×36 分＋ラダー再演 3 点。マシン占有 1 日強
- 対象外（別変更で判断）: 解析的 J·v・ILU・粗格子補正・MPI・非基底メモリ削減
