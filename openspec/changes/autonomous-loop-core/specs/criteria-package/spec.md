# criteria-package — spec delta

## ADDED Requirements

### Requirement: 段階別数値基準案を実データ根拠で一括レビュー可能にする
各ベンチマーク(TMR bump3d / LS89 / SPLEEN C1 / Aachen / GPPS)と数値検証(MMS・精度・
保存則)について、理論・参照解・測定不確かさ・格子収束性に紐づく基準案を起案し、人間が
まとめてレビューできる一覧(比較量・導出過程・根拠 ID・未確定点)を 1 箇所に置く。
verification(参照数値解比較)と validation(実験比較)を区別する。根拠のない閾値を書かない。

#### Scenario: 導出根拠のない不確かさは埋めない
- WHEN LS89 の測定不確かさ表が未入手
- THEN LS89 は比較量のみ起案し、閾値は空のまま blocked 理由を記録する

#### Scenario: disk 上の収束表から導出案を作る
- WHEN TMR bump3d の force_convergence(格子系列・Cd・GCI)が disk に存在する
- THEN その実測数値と導出手順だけから基準案を起こし、文献未入手を理由に起案を止めない

### Requirement: 基準は draft のまま提出し AI が承認しない
AI は draft(閾値・根拠)を起こして人間へ差し出し、approved 化・content_sha256 の
[approval] 記入は人間のみが行う。基準変更と実装変更は分離コミット(既存規則継続)。

#### Scenario: 一括レビュー表が人間の判断入力を待つ
- WHEN 全基準案が作成される
- THEN レビュー表の承認欄は空で、AI が埋めていないことが diff から確認できる
