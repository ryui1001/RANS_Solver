# Proposal: phase2-prep-completion

## Why

Phase 2 の環境・準備成果物は完成したはずだが、人間レビュー(docs/setup/phase2_completion_procedure.md 2026-11-03)で
検証基盤と記載に未修正の欠陥が見つかった: 全体判定が checks を含まない、終了コード2の一律skip化、
古いビルド成果の誤用、承認メタデータなしの approved 文字列、隔離・資源制限の実測証拠なし、
文献・ベンチマーク記載の不整合。自律開発ループ開始前にこれを実データで補正し、
残る外部依存(契約・認証・管理者操作)を人間へ明確に引き渡す。

## What Changes

- 検証ランナー(validation_runner.py)の全体判定を steps+checks 両方に修正し、失敗伝播・
  タイムアウト・異常終了の回帰テストを追加する(TDD)。
- 基準ファイルの保護を強化する: 承認はハッシュ・承認者・日付・根拠と紐づけ、approved 文字列だけでは
  承認済みとしない。基準変更検査を通常検証手順へ接続し、コミット差分も検査する。
- bwrap と ulimit 系で書き込み隔離・CPU/時刻/RAM/並列数制限を実測し、ログを残す。
  停止条件(タイムアウト・連続失敗・進展なし)を模擬処理で検証する。
- C++20 スモークをプロジェクト内へ移し、CMake/CTest/clang-format/clang-tidy/Git復旧の証拠を残す。
- 文献13本の書誌確認と主題対応表、5ベンチマーク README・CHECKSUMS の再整理、GPPS 受領チェックリスト。
- AGENTS.md・autonomy_workflow.md・criteria README・スキル群の重複/矛盾を統一し、readiness_report を
  15項目で再作成する。

## Boundaries(この変更でやらないこと)

- ソルバー本体(C++ 数値コード)は作らない。スモークは準備用最小テストのみ。
- Strata(http://127.0.0.1:8080)を再起動・変更しない。GPU モデルを追加起動しない。
- `ralph-tui run` は実行しない(診断のみ)。git push・リモート作成・外部公開をしない。
- 基準の数値閾値は根拠が揃うまで draft のまま。AI が自分で approved にしない。

## Impact

- Affected specs: validation-harness, criteria-protection, autonomous-sandbox, reference-catalog
- Affected code: programs/tools/scripts/validation_runner.py, programs/tools/scripts/check_criteria_change.sh, programs/tests/verification/(テスト),
  programs/tests/criteria/, docs/setup/*, docs/*, .opencode/skills/*, datasets/benchmarks/*/README.md, datasets/knowledge/README.md
