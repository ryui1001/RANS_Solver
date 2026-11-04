# RANS_Solver

3次元圧縮性RANSソルバーの自律開発プロジェクト。現在は環境準備段階で、ソルバー本体は未実装。

## ディレクトリ構成

| パス | 内容 |
|---|---|
| datasets/benchmarks/ | 外部から取得したベンチマーク・形状・メッシュ・実験値・設定と出典台帳 |
| datasets/knowledge/ | 論文PDF、要約、数値手法と文献の対応表 |
| docs/ | 実装計画・レポート・開発記録・規約 |
| docs/setup/ | 既存setup/から移動した環境構築計画・報告 |
| src/ | ソルバー本体のC++実装 |
| main/ | ケース別の入力読取り・境界条件設定・解析・出力の実行プログラム |
| src/include/rans/ | ソルバーの公開C++ヘッダ |
| tests/ | C++単体・回帰テスト、環境確認用smoke |
| tests/verification/ | Pythonによる数値検証・ハーネステスト |
| tools/processing/ | Pythonのデータ処理 |
| tools/scripts/ | ビルド・品質検査・隔離・検証の実行スクリプト |
| tests/criteria/ | 合否基準・承認情報（結果スキーマはdocs/validation-schema.md） |
| openspec/ | 仕様・タスクの正本 |
| .opencode/ | OpenCodeスキルとコマンド |
| third_party/ | 外部依存のライセンス記録 |
| results/ | 計算・検証ログと生成結果（Git対象外） |
| build/ | 再生成できるビルド成果物（Git対象外） |

benchmarksはユーザー指定の綴り。原本は改変せず、大容量データ・制限付きデータをGitへ登録しない。

## 開発前に読むもの

1. AGENTS.mdとdocs/conventions/
2. docs/setup/readiness_report.mdとdocs/setup/human_actions_required.md
3. docs/setup/phase2_completion_procedure.md

古い報告の判定は作成時点のもの。フォルダ整理は環境構築の完了や実装開始の承認を意味しない。Strataの変更、ソルバー実装、ralph-tui runは行わない。

## 統合後の実行方法

```bash
tools/scripts/build.sh
tools/scripts/test_python.sh -q
tools/scripts/run_validation.sh
```

Python処理はtools/processing/、Python検証はtests/verification/、C++公開ヘッダはsrc/include/に置く。
