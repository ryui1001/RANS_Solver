# Proposal: autonomous-loop-core

## Why

Phase 2 の検証ハーネス・隔離・資源制限・基準保護は実測済みだが、自律ループ自体は
`loop_stop_demo.py`(デモ)と会話内 OpenCode の手作業運用に留まる。人間レビューを
例外時だけに縮小し、「実装→検証→判定→次タスク」を人間なしで回すには、段階・依存・
ゲート・停止・復旧・再開を機械的に扱う共通機構(オーケストレーター)が必要。
並行して、全段階のロードマップ(段階別ゲート付き)と、人間が一括レビューできる
数値基準案の束を、実データ根拠で用意する。

## What Changes

- `programs/tools/autonomy/` にループオーケストレーター(loopctl)を実装する(TDD)。
  段階レジストリ(S1〜S10・依存関係)、状態機械(pass/fail/skip/blocked/awaiting_human
  区別)、連続失敗・同一失敗・進展なし・時間/反復上限での停止、子プロセスグループ込み
  停止、Git 復旧(last verified commit への restore+内容一致+テスト一致)、中断後の
  再開と重複実行防止、実行コマンド・結果・判断根拠の保存を実測テストで固定する。
- OpenSpec を仕様・タスクの正本とする同期機構: tasks.md(正本)→ prd.json(ralph 供給)
  エクスポートと、ゲート検証合格後のみチェック確定。ralph の `passes` は候補状態。
- 段階ロードマップ `docs/roadmap.md` + `programs/tools/autonomy/stages.toml`(機械読取)。
  各段階に 実装機能/根拠文献ID/必要データと準備状況/テスト種別/比較量/合格条件/
  次への条件/失敗時方針 を対応づける。不足データは依存ブロックとして明示。
- criteria 一括レビュー資料(`docs/criteria_review.md`)と各ベンチマーク draft 充実:
  TMR bump3d は disk 上の force_convergence/GCI 実測から導出案、SPLEEN/Aachen/GPPS は
  受領済みデータの範囲で比較量と根拠を起案、LS89 は不確かさ表不在でブロック継続。
- Aachen: 原本は変更せず、ゾーン実在マーカー(BLADE1/BLADE3 のみ等)での作業用設定
  方針を確定・記録(物理に不明な点は不明と記録)。
- `docs/autonomy_workflow.md` を例外時のみ人間運用へ改訂(各タスク人間の承認は標準手順
  から外す。承認境界は維持)。

## Boundaries(この変更でやらないこと)

- ソルバー本体(C++ 数値コード)は作らない。段階ゲートの実測はソルバー実装フェーズ。
- `ralph-tui run` は実行しない。ループ本体の実行(本格運転)も人間の開始許可待ち。
- Strata の再起動・設定変更なし。GPU モデル追加なし。git push・外部公開なし。
- criteria を AI が approved にしない。draft のまま提出し、承認は人間。
- 実データの Git 追跡化・制限付きデータ(GPPS/ETH)の扱い変更は行わない。

## Impact

- Affected specs: loop-orchestrator, stage-roadmap, criteria-package(新規)、
  validation-harness / criteria-protection / autonomous-sandbox(既存 main specs 参照)
- Affected code: programs/tools/autonomy/(新規)、programs/tests/verification/loop_*.py(新規)、
  programs/tests/criteria/(draft 追加・充実・コミット分離)、docs/roadmap.md、
  docs/autonomy_workflow.md、docs/criteria_review.md、datasets/benchmarks/su2_aachen/README.md、
  STATUS.md
