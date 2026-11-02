# validation/criteria/ — 検証合格基準(保護領域)

このフォルダのファイルは**開発コードと同じコミットで変更しない**。
緩和には人間の承認が必要で、承認日・承認者・根拠を各ファイルの
`[approval]` に記録する(AGENTS.md 準拠)。
機械検査: `scripts/check_criteria_change.sh`

## 必須キー

| キー | 意味 |
|---|---|
| `schema_version` | 現在 1 |
| `status` | `draft`(人間承認前・合否判定に使わない)/ `approved` |
| `dataset` | 対象ベンチマーク(datasets/README.md の ID と対応) |

## 閾値の定め方(未承認の暫定値を書かないための手順)

1. 参照データ側の不確かさを一次文献から抽出(例: TMR なら測定力計精度、
   SPLEEN なら測定不確かさ報告書)
2. 計算側感受性(网格収束・格式オーダー)を見積もる文献根拠を添付
   (knowledge/README.md の文献 ID で参照)
3. 上記 2 つから導いた値のみ記載し、`[approval].basis` に両根拠を書く
4. 人間が承認 → `status = "approved"`、承認日・承認者を記録

導出前の暫定値は `[draft_notes]` に参考値として置いてもよいが、
`status = "draft"` の間はその基準で合否を主張しない。
