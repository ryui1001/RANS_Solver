# Tasks

## 1. P1 観測強化とノブ配線

- [x] 1.1 NewtonKrylovIntegrator に matvec ステップ別 max（run 中最大）と EW eta 分布（min/median/online 集計）の観測を追加（数値不変・begin_run でリセット）
- [x] 1.2 受入 JSON（blasius_report）と perf_bench JSON へ `matvecs_max_step`・eta 要約・前処理設定実効値（omega/diag_mult/low_mach/nsweeps/scheme）を記録
- [x] 1.3 `blasius_verification` と `perf_bench` へ `--omega`・`--diag-mult`・`--low-mach 0/1` を追加（`PrecondOptions` へ配線・既定は現行値のまま不変）
- [x] 1.4 ビルド＋ctest 8/8・既定実行が現行受入（`blasius_slau_r120_pol2.json`）と全収束量ビット一致のこと（観測のみで数値不変の検証）

## 2. P1 感度スキャン（256×96 probe・順位付け専用）

- [x] 2.1 スキャンドライバ作成（perf_bench --mode newton --warm 50・6 スレッド・`results/S5/precond/` へ JSON 集積）
- [x] 2.2 `omega {1.0,1.2,1.4} × low_mach {on,off} × diag_mult {1.0,1.1}` 12 点を走行し、matvec/step・step 時間・ratio 低下率/秒の表を `docs/s5_5_preconditioning.md` に記録
- [x] 2.3 上位構成（matvec/step 低下が有意な点）を決定。全て無有意なら「ノブに伸びなし」を記録して確定（次段の材料）

## 3. P2 主流スイープ数 nsweeps

- [x] 3.1 `PrecondOptions.nsweeps`（既定 1＝現行動作・ビット一致）を実装し、apply の x 方向 GS を反復化。JSON へ記録
- [x] 3.2 ctest 8/8・既定実行のビット一致確認
- [x] 3.3 probe で `nsweeps {1,2,3}`（P1 勝者ノブとの交差 4 点程度）を走行し、秒/デケードで優位な値を記録。品質頭打ちならその事実を記録

## 4. P3 赤黒 Gauss-Seidel（TCPGS-RBGS 系）

- [x] 4.1 `StreamScheme {SymmetricLineGS, RedBlackGS}` を追加。build で x ラインの色を確定し、apply を色単位求解（同色列独立）へ。選択はループ外の関数選択で実装（ループ内分岐ゼロ）。既定は SymmetricLineGS（現行）のまま
- [x] 4.2 非構造格子フォールバック（Block Jacobi）不変の確認・Gate 8/8
- [x] 4.3 probe で RedBlackGS × `nsweeps {1,2}` を走行。x-sweep 構成との比較表を記録
- [x] 4.4 上位 2 構成で本番モード 256×96 単独受入を走行（probe 系差の確認）し、フルラダー候補を確定

## 5. 採用判定と既定化

- [x] 5.1 勝者構成で restart ラダー {80, 60, 40} を本番受入で再演（C3 判定: 80 で 64×48 が 300 steps 内収束）→ 80 実行で 64×48 が 300 steps 未収束（ratio 3.01e-05）・C3 不成立を確定。restart 低減は step あたり線形予算を単調に減らすため 60/40 は不実行（機序記録）
- [x] 5.2 最終候補でフル受入 3 格子を走行し、C1（①〜④全格子 PASS）／C2（合計 wall ≤ 1344 s）／C4（e_max_cf 一致）を機械判定（判定スクリプトと JSON を `results/S5/precond/` に保存）→ C1 不成立（①②全格子 FAIL）。C2 1008.9 s は未収束打ち切り wall のため無効。C4 全格子一致。判定: `programs/tools/judge_s55.py`＋`accept_rb_lm0_nsw2_r80_judge.json`
- [x] 5.3 全充足時のみ: 既定（`GmresConfig.restart`・`PrecondOptions`・scheme）を確定値へ変更し、既定形状のまま受入を再実行して①〜④再確認。不充足時は現既定維持と不成立機序の記録で終了（基準は動かさない）→ **不充足のため既定維持**（restart 120・SymmetricLineGS・low_mach on・nsweeps 1）。不成立機序を `docs/s5_5_preconditioning.md` 採用判定節に記録。rb/nsweeps は選択可能部品として維持

## 6. 記録と統合

- [x] 6.1 `docs/s5_5_preconditioning.md` 完成（感度表・不成立構成の機序・採用表・再現コマンド）
- [x] 6.2 STATUS.md へ既定ソルバ項の更新（restart・前処理方式・matvec/step 実測）
- [x] 6.3 コミット（分割可・検証コマンドと結果をメッセージに明記）・push・PR または Stage 記録への反映 → コミット 6 本（dea79e0/cbe0acd/ae8163c/3fbe8f2/182d0f2/bb2a43b）push 済み。PR #5 へ S5.5 節を追記・タイトル反映（2026-11-21）
- [x] 6.4 余力があれば RedBlackGS 採用時限定で RANS_THREADS {6,12,24} 簡易スキャン（列並列化の実効確認）を記録 → **条件不成立のため不実行**（RedBlackGS は 5.3 で不採用・既定は SymmetricLineGS のまま）。決定論（スレッド数非依存・ビット一致）は Task 4.1 で 1/6 スレッド実測済み
