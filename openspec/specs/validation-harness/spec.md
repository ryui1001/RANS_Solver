# validation-harness Specification

## Purpose
TBD - created by archiving change phase2-prep-completion. Update Purpose after archive.

## Requirements

### Requirement: 全体判定は steps と checks の両方を含む
validation_runner.py の overall 判定は、パイプライン steps(build/format/tidy/pytest 等)と
criteria checks の両方の結果から計算しなければならない。いずれかが fail なら overall は fail とする。

#### Scenario: criteria 検査が失敗すれば overall も fail
- WHEN 全 steps が pass でも criteria lint が fail
- THEN overall は fail であり pass や pass_with_skips を返さない

### Requirement: 終了コードの意味を区別する
外部ツールの終了コード 2 は「対象なし(該当ファイルなし)」と「実行エラー」で扱いを変え、
一律に skip へ丸めない。判別できないエラーは fail として扱う。

#### Scenario: ビルド不能を skip にしない
- WHEN build.sh が CMakeLists.txt 不在以外で失敗する
- THEN step は fail となり、古いビルドディレクトリの CTest 結果を成功証拠に使わない

### Requirement: 生の証拠を保存する
各 step・check の生の出力・終了コード・タイムアウト理由は JSON/CSV/Markdown で
results/validation/<run_id>/ に保存し、skip は理由つきで独立表示する。

#### Scenario: タイムアウトは失敗
- WHEN step 実行が設定タイムアウトを超える
- THEN step は fail と記録され、タイムアウト理由が保存され、成功を返さない

### Requirement: 回帰テストで失敗伝播を証明する
基準検査 FAIL・TOML 構文エラー・承認欠落・未承認変更・外部ツール異常終了・タイムアウトで
成功(overall=pass 系)を返さないことを pytest の回帰テストで証明する。

#### Scenario: 壊した入力で必ず失敗
- WHEN 意図的に壊した criteria/設定を渡す
- THEN ランナーは 0 以外の終了コードとし、正常な準備用テストは成功する
