# criteria-protection Specification

## Purpose
TBD - created by archiving change phase2-prep-completion. Update Purpose after archive.

## Requirements

### Requirement: 承認は原本メタデータと対応づける
基準 TOML の承認は `[approval]` の承認者・承認日・根拠文献 ID・対象ファイルの内容ハッシュと
対応づけなければならない。`status = "approved"` という文字列だけでは承認済みとしない。
AI は承認記録を自分で承認済みへ変更できない(自己承認禁止)。

#### Scenario: approved でも承認メタデータが欠けていれば判定に使わない
- WHEN status=approved だが承認者・ハッシュ・根拠のいずれかが欠ける
- THEN ランナーはその基準を fail または skip(理由つき)とし、合格判定へ使わない

### Requirement: 基準変更検査を通常検証へ接続する
check_criteria_change.sh を run_validation.sh の step として実行し、未コミット変更だけでなく
レビュー対象コミットの差分(hi)も検査する。diff 取得コマンド自体の失敗は「変更なし」にせず fail とする。

#### Scenario: 差分取得失敗を握りつぶさない
- WHEN git diff が失敗する
- THEN 変更検査は fail と記録される

### Requirement: 保護は強制力の位置に置く
AI が基準ファイルと承認記録の両方を自由に編集できる配置を「強制的な保護」とは呼ばない。
承認原本を AI 編集不可の領域(人間管理の領域・読み取り専用マウント等)へ移す設計案を用意し、
実際の外部配置は人間(H4)の判断へ委ねる。移設前は保護を「参考上の注意」と明記する。

#### Scenario: 外部配置前は保護の限界を報告する
- WHEN 承認原本がまだリポジトリ内にあり AI が編集可能な状態
- THEN readiness 該当行は強制保護の実証を PASS せず、残課題と移行案を記載する
