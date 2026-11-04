# インストール報告 (installation_report)

更新: 2026-11-02。**sudo・システム全体への変更は Phase 1–2 で一切不使用**。
すべてユーザー空間(~/.local、~/.bun、プロジェクト内)に導入した。

## 導入物一覧と削除方法

| 導入物 | 版 | 位置 | 導入方法 | 削除(ロールバック) |
|---|---|---|---|---|
| OpenCode CLI | v2.2.3 | `~/.local/bin/opencode` | 公式インストーラ(Phase 1) | バイナリ削除 |
| OpenSpec CLI | 1.15.0 | `~/.local/bin/openspec` | npm バージョン指定インストール(Phase 1) | `npm uninstall -g` 相当 |
| Bun | 1.4.4 | `~/.bun/`(+`~/.local/bin/bun`) | 公式 install.sh(Phase 1) | `rm -rf ~/.bun` |
| ralph-tui | 0.12.0 | `~/.local/bin/ralph-tui` | bun パッケージとして(Phase 1) | ファイル削除 |
| uv | システム導入済み | — | (導入済み・再導入なし) | — |
| プロジェクト venv | Python 3.12.15 + numpy/pytest/pandas/openpyxl | `.venv/` | `uv venv .venv && uv pip install`(Phase 2) | `rm -rf .venv` |
| cmake/ninja/ctest/clang-format/clang-tidy/ruff | 各種 | 実行時ダウンロード(`uvx`)・キャッシュは `~/.cache/uv` | uvx(常設導入なし) | `uv cache clean` |
| Superpowers スキル 17 本 | — | OpenCode 管理領域 | Phase 1 | OpenCode 設定から除去 |

リポジトリ内の生成物:`openspec/`、`.opencode/skills/`(openspec init と
自前 CFD スキル)。Git 管理下なので `git revert` で戻せる。

## 未導入(意図的)

- clang コンパイラ一式 → clang-format/tidy は uvx で足りるため不要
- scipy 等の変更中 — 必要になった時点で venv に追加(AGENTS.md の
  third_party 手順は Python 依存には不要、venv 完結のため)
- RAG/ベクタ DB → 文献検索は `datasets/knowledge/README.md` 索引方式で確定(Phase 2 要件)

## 注意

- OpenCode の設定ファイル(ユーザー側)は上書きしていない。
  プロジェクト設定は `.opencode/` と `AGENTS.md` のみ。
- ralph-tui の**実行**(`ralph-tui run`)は未実施。doctor のみ。
