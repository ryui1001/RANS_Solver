# 環境検証報告 (environment_report)

更新: 2026-11-02 (Phase 2)。すべて**一般ユーザー権限で検証済み**。
検証方法の詳細は `docs/environment-setup.md`、手順書は同ファイルと
`tools/scripts/` を参照。

## ツールチェーン実測一覧 (2026-11-02)

| 項目 | 版 | 取得経路 | 状態 |
|---|---|---|---|
| g++ | 15.2.0 (Ubuntu 15.2.0-16ubuntu1) | システム | PASS(C++20 スモークビルド可) |
| gfortran | 15.2.0 | システム | PASS |
| make | 4.4.1 | システム | PASS |
| OpenMPI (mpicxx/mpirun) | システム | システム | PASS(ソルバー並列用の下準備・未使用) |
| git | 2.53.0 | システム | PASS |
| pdftotext (poppler) | システム | システム | PASS(文献索引生成に使用) |
| bubblewrap | 0.11.1 | システム | PASS(サンドボックス実行可) |
| cmake | 4.2.0 | `uvx cmake` | PASS(Configure ビルド・CTest 実演済) |
| ninja | — | `uvx --from cmake ninja` 経由 | PASS |
| ctest | — | `uvx --from cmake ctest` | PASS |
| clang-format | 23.1.3 | `uvx clang-format` | PASS |
| clang-tidy | 23.x | `uvx clang-tidy` | PASS |
| ruff | 0.17.3 | `uvx ruff` | PASS |
| Python (.venv) | 3.12.15 | `uv venv .venv` | PASS |
| venv パッケージ | numpy/pytest/pandas/openpyxl | uv | PASS(import 実証済) |
| opencode | v2.2.3 | ~/.local/bin | PASS(本会話の実行体) |
| openspec | 1.15.0 | ~/.local/bin | PASS(`openspec/` 初期化済) |
| bun | 1.4.4 | ~/.bun + ~/.local/bin | PASS |
| ralph-tui | 0.12.0 | ~/.local/bin | PASS(`doctor --agent opencode` HEALTHY・2026-11-02 再確認) |
| Strata LLM | qwen3.8-flash-next-q8 @127.0.0.1:8080 | 常駐(別管理) | 起動中確認のみ (/v1/models 200)。**起動・停止・多重起動禁止**を AGENTS.md に明記 |

## 制約と回避(実測に基づく)

- `pip` は直接ブロックされている → **uv + venv** で回避(検証済)
- cmake/ninja/clang 系は PATH に無い → **uvx** で実行(`uvx cmake` /
  `uvx --from cmake ctest` の形。`uvx ctest` は失敗するので注意)
- システム pip への install 不可・sudo 不要(Phase 1–2 で sudo 使用ゼロ)
- ralph-tui の既定エージェントは `claude`(未導入)。使うときは必ず
  `--agent opencode` を明示(既定設定の変更は人間の承認事項)
- 外部公開操作(git push・リモート作成)は未実施・承認待ち

## スモーク検証の再実行手順

```bash
tools/scripts/run_validation.sh          # build+ctest+pytest+基準lint を一括、results/ に証跡
tools/scripts/test_python.sh -q          # pytest のみ
uvx clang-format --version         # 整形ツール生存確認
~/.local/bin/ralph-tui doctor --agent opencode   # Ralph 疎通(実行はしない)
```
