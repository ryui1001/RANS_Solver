## 現行の自律実装環境（2026-11-07）

単一のOpenCode＋既存Strataを、実ツールも含めて隔離して使います。
Ralph・loopctl・人間鍵は使用しません。原本ではなく専用コピーで作業します。

```bash
programs/tools/scripts/local_session.sh verify
```

詳細と証拠: [環境手順](../local_llm/rans_autonomy/README.md)。
実装運転は新しい対象・開始指示を受けてから。以下は復旧時点の構成説明です。

# RANS_Solver

3次元圧縮性RANSソルバーの自律開発プロジェクト。現在は環境準備段階で、ソルバー本体は未実装。

## ディレクトリ構成

| パス | 内容 | Git |
|---|---|---|
| programs/ | ソルバー源码一式(src/ main/ tests/ tools/ third_party/ CMakeLists.txt) | 追跡 |
| AGENTS.md | エージェントルール(原則) | 追跡 |
| .opencode/ | OpenCodeスキルとコマンド | 追跡 |
| openspec/ | 仕様・タスクの正本 | 追跡 |
| STATUS.md | 状態台帳(受領/未読/人間待ちの単一の情報源) | 不入り |
| datasets/ | ベンチマーク原本・論文PDF・台帳(生データ改変禁止) | 不入り |
| docs/ | 実装計画・レポート・規約・数式資料 | 不入り |
| results/ | 計算・検証ログと生成結果 | 不入り |
| build/ | 再生成できるビルド成果物 | 不入り |
| .superpowers/ | superpowers 側作業台帳 | 不入り |

benchmarks はユーザー指定の綴り。原本は改変せず。GPPS/ETH の実データは特に Git 追跡絶対不可(人間指示)。

## 開発前に読むもの

1. AGENTS.md(原則)と STATUS.md(今の状態)
2. docs/conventions/(規約)と docs/autonomy_workflow.md(運用手順)
3. 対象ベンチマークの datasets/benchmarks/<id>/README.md(不変の事実)

古い報告(docs/setup/配下)の判定は作成時点のもの。フォルダ整理は環境構築の完了や実装開始の承認を意味しない。Strataの変更、ソルバー実装、ralph-tui runは行わない。

## 実行方法

```bash
programs/tools/scripts/build.sh
programs/tools/scripts/test_python.sh -q
programs/tools/scripts/run_validation.sh
```

Python処理はprograms/tools/processing/、Python検証はprograms/tests/verification/、C++公開ヘッダはprograms/src/include/に置く。
