# tests/criteria/ — 検証合格基準(保護領域)

このフォルダのファイルは**開発コードと同じコミットで変更しない**。
緩和には人間の承認が必要で、承認日・承認者・根拠を各ファイルの
`[approval]` に記録する(AGENTS.md 準拠)。
機械検査: `tools/scripts/check_criteria_change.sh`

## 必須キー

| キー | 意味 |
|---|---|
| `schema_version` | 現在 1 |
| `status` | `draft`(人間承認前・合否判定に使わない)/ `approved` |
| `dataset` | 対象ベンチマーク(datasets/benchmarks/README.md の ID と対応) |

## 閾値の定め方(未承認の暫定値を書かないための手順)

1. 参照データ側の不確かさを一次文献から抽出(例: TMR なら測定力計精度、
   SPLEEN なら測定不確かさ報告書)
2. 計算側感受性(格子収束・格式オーダー)を見積もる文献根拠を添付
   (datasets/knowledge/README.md の文献 ID で参照)
3. 上記 2 つから導いた値のみ記載し、`[approval].basis` に両根拠を書く
4. 人間が承認 → `status = "approved"`、`[approval]` に `approved_by`(人間)、
   `approved_utc`、`basis`、`content_sha256` を記入する。
   `content_sha256` は「`content_sha256` 行を除いたファイル本文」の sha256
   (次で生成): `python3 -c "import re,hashlib,pathlib; t=pathlib.Path('tests/criteria/<file>.toml').read_text(); print(hashlib.sha256(re.sub(r'(?m)^content_sha256 = .*(\n)?','',t).encode()).hexdigest())"` を内容確定後に実行し、その値を `content_sha256` 行として追記
5. `tools/scripts/run_validation.sh` の criteria 検査がハッシュ照合を pass と判定して
   初めて「承認済み基準」として扱われる(`approved` という文字列だけでは承認済みにならない)

導出前の暫定値は `[draft_notes]` に参考値として置いてもよいが、
`status = "draft"` の間はその基準で合否を主張しない。

## 保護の限界と強化設計(H4 依頼済み)

現状、AI エージェントもこのフォルダ(基準と承認レコード両方)を書ける。
これは**運用上の約束であり、強制される保護ではない**。強制保護の設計は:

1. 承認原本をリポジトリ外(人間のみの管理領域・読取専用マウント)に置き、
   リポジトリ側はそれを content_sha256 で参照するだけにする
2. 検証ハーネスは原本側のみを承認照合の根拠にする

外部への配置・権限設計は人間作業(H)依頼済み。缓解(緩和)・閾値の確定自体は
人間の承認が必須のまま(draft 間は skip 扱い)。

## 2026-11-03の配置変更

基準TOMLの内容・承認対象ハッシュは変更していない。TOML内の旧参照パスdatasets/ls89/とdatasets/nasa_tmr/は、それぞれdatasets/benchmarks/ls89/とdatasets/benchmarks/nasa_tmr/に読み替える。書誌・物理内容の修正は今回の配置変更と分離してレビューする。

文献フォルダはdatasets/knowledge/へ移動した。承認対象TOML内の旧knowledge/参照も同パスへ読み替える。基準値・承認対象本文は変更していない。

2026-11-03: 基準フォルダをvalidation/criteria/からtests/criteria/へ移動した。TOML本文・承認ハッシュは移動前後で不変。旧resultsログのパスは当時の配置を示す。
