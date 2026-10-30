# RANS_Solver

3次元圧縮性 RANS 求解器の開発プロジェクト。

- **ソルバー本体**: C++
- **検証・データ処理**: Python
- **開発方式**: AIエージェント(OpenCode + ローカルLLM)による自律開発。人間は承認と境界管理を担当する。

## 現在の状態

環境準備フェーズ(2026-10-31)。ソルバー本体はまだ実装しない。

## ディレクトリ構成

| パス | 内容 |
|---|---|
| `docs/conventions/` | コーディング規約・テスト規約・Git規約・ライセンス方針 |
| `docs/specs/` | 設計仕様・要件(詳細は `openspec/` と連携) |
| `docs/devlog/` | 作業日誌(年月/日付単位) |
| `docs/environment-setup.md` | 開発環境の現状と管理者承認待ちコマンド |
| `include/rans/` | C++ ヘッダー |
| `src/rans/` | C++ ソース |
| `tests/unit/` `tests/regression/` | 単体テスト・回帰テスト |
| `py/verification/` | Python 検証スクリプト |
| `py/processing/` | Python データ処理 |
| `benchmarks/` | ベンチマークデータ・参照解 |
| `literature/` | 文献・参考資料 |
| `third_party/` | 外部依存(ライセンス記録必須) |
| `openspec/` | OpenSpec 仕様管理 |

## 開発を始める前に

1. `AGENTS.md` と `docs/conventions/` を読む
2. `docs/environment-setup.md` で環境の制約(C++コンパイラ未導入等)を確認する
