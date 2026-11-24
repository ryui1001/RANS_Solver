# Proposal

## Why

既定 GMRES restart を 360→120 に下げてからも（コミット `6f9bd20`）、Newton 1 step あたりの GMRES matvec 数が予算の 92〜100% に張り付いており、収束の重みはほぼ 100% Krylov の長さが担っている（前処理 Line-SGS がほとんど利いていない実測証拠: r360 で 330/360・r120 で 120/120・r80 で 81/80 matvec/step）。このままでは 600 万セル級（新既定でも ~64 GB・step 単価が高い）が実用にならない。前処理の質を上げれば matvec/step と step 単価が同時に下がり、restart 80 以下でも収束してメモリも 55 GB 以下へ下げられる。

## What Changes

- 線形解の観測強化: GMRES matvec 数のステップ別分布・Eisenstat–Walker eta・前処理 apply 時間を JSON へ追加（数値不変）
- 既存前処理ノブ（`omega`・`diag_mult`・`low_mach`）の CLI/env 配線と感度スキャン（P1）
- 主流方向 Line-GS のスイープ数オプション `nsweeps`（既定 1・現行動作維持）の追加と実測（P2）
- 主流方向の赤黒 Gauss-Seidel（TCPGS-RBGS・立石論文 §4.1.5 系）導入（P3）。既存 x-sweep とは選択式で併存させ、既定は実測で決定
- 勝者構成での restart ラダー再演（{80,60,40}）と、基準 C1〜C4 達成時の既定変更（restart・前処理設定）
- 解析的 J·v（matvec の摂動差分 2 回→1 回）は本変更では**実装しない**。P1〜P3 完了後の matvec/step 実測を見て別変更として起工するか判断する

## Capabilities

### New Capabilities
- `newton-preconditioning`: Newton–Krylov 線形部分問題的前処理部品の要求 — Line-SGS（壁法線 Block-Thomas＋主流 Line-GS/TCPGS）の品質・設定ノブ・選択既定と、前処理が利いていることを測る観測（matvec/step）の定義

### Modified Capabilities
（なし — 受入基準①〜④・格子・流束の要求は変更しない）

## Impact

- コード: `programs/{include,src}/time/line_sgs_preconditioner.*`・`newton_preconditioner.hpp`（PrecondOptions 拡張）・`newton_krylov_integrator.*`（観測）・`programs/tests/verification/perf_bench.cpp` と `blasius_verification.cpp`（CLI・記録）
- 数値: 前処理設定の変更は Newton 経路を変える（ビット一致契約は既に解除済み・tol 判定）。受入①〜④（人間承認値）で合否判定する。最大の急所は ① ratio の 64×48 裕度（現 97%）
- 記録: `results/S5/precond/`（新設）・`docs/s5_5_preconditioning.md`（実験議事録）・STATUS.md
- 判定基準 C1〜C4（2026-11-21 人間承認・チャット）: C1 受入①〜④全格子 PASS（基準値不変）／C2 3 格子合計 wall ≤ 1680 s × 0.8／C3 採用 restart ≤ 80／C4 収束解 e_max_cf の一致（2.2685/1.1001/0.7102%・restart 非依存性の維持）
