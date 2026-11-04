# RANS_Solver プロジェクト エージェントルール

このリポジトリで作業する AI エージェント向けのルール。
グローバルルール(`~/.config/opencode/AGENTS.md`)に加えて適用される。

## 権限と自動化の境界

- **許可される自律作業**: リポジトリ内のファイル作成・編集、ビルド・テスト実行、
  ローカル Git コミット、Python パッケージの venv 内への導入、`uvx` によるツール利用。
- **人間の承認が必須**:
  - sudo / 特権昇格(グローバルルール参照)
  - `git push`・リモート作成・GitHub 等への公開
  - リポジトリ外のファイル変更(設定ファイル等)
  - 大量削除、履歴の書き換え(rebase / force push)
- 承認が必要なコマンドは実行せず、`docs/environment-setup.md` の
  「承認待ちコマンド」に対象・理由・影響と合わせて記録する。

## 開発ワークフロー

1. **仕様先行**: 新しい機能は OpenSpec(`openspec/`)に仕様を起こしてから実装する。
2. **Superpowers フロー**: 実装前は brainstorming → writing-plans、
   実装は TDD、完了前の検証(verification-before-completion)を原則とする。
3. **小さくコミット**: 1コミット1論理変更。メッセージは英語の命令形
   (`Add density limiter to BC` 形式)。日本語詳細は本文に書いてよい。
4. **作業日誌**: 作業の区切りごとに `docs/devlog/YYYY-MM/YYYY-MM-DD.md` へ追記する。
   内容は: 実施したこと / 検証結果(コマンドと結果) / 次点・懸念。

## コードの原則

- C++: `docs/conventions/cpp-style.md` に従う(C++17以降、clang-format/clang-tidy 必須)。
- Python: `docs/conventions/python-style.md` に従う(ruff / pytest)。
- 物理の数値実装は必ず `docs/specs/` の数式・参照文献と対応づける。
  コード内のコメント・docstring に参照(IDまたは文献名)を書く。
- 検証なしに「正しい」と主張しない:  manufactured solution・既存ソルバーとの
  比較・収率検査など、再現可能な根拠を `tests/verification/` に残す。
- `third_party/` を増やす時は必ず `docs/conventions/third-party-licenses.md` の
  手順に従い、ライセンス記録を追加する。

## データ・文献の扱い(Phase 2 で追加)

- `datasets/benchmarks/*/README.md` がベンチマークの台帳。生データ(zip/tar.gz/p3d/pdf など)は
  改変せず、Git に入れない(`.gitignore` 済み・`datasets/CHECKSUMS.sha256` で照合)。
  復元は各 README の出典 URL から。
- 検証合格基準は `tests/criteria/` に置き、**開発コードと同じコミットで
  変更しない。基準の緩和には人間の承認が必要**(根拠を criteria 内に明記)。
- 文献は `datasets/knowledge/README.md` の索引が正。物理実装はその文献 ID(001 等)か
  文献名をコメントに書くこと。ペイウォール文献は索引の「人間入手待ち」表を確認。

## 環境の既知の制約

- C++ コンパイラ g++ 15.2.0 / gfortran / OpenMPI は導入済み(2026-11-02 検証)。
  clang 系は uvx のみ。詳細は `docs/environment-setup.md`。
- cmake / ninja / clang-format / clang-tidy は `uvx` で利用可能
  (`uvx clang-format --version` 等)。ctest は `uvx --from cmake ctest` を使う。
- ローカルLLM(Strata, http://127.0.0.1:8080)を再起動・多重起動しない。
  GPU メモリは既にほぼ使用中(~45GB×2)。

## スーパーパワーズ/ツール対応

- 会話内開発: OpenCode + Superpowers skills(brainstorming, TDD, debugging 等)
- ループ開発(認定制): Ralph TUI(`ralph-tui`)。有効化する際は人間が明示的に指示する。
- 仕様管理: OpenSpec CLI(`openspec`)。`openspec/specs` が正、`docs/specs/` は補完資料。

## ディレクトリの責務（2026-11-03整理）

- 外部ベンチマーク原本と台帳は `datasets/benchmarks/`、論文PDF・要約・参照対応は `datasets/knowledge/`。
- 実装計画・実装レポート・環境構築記録は `docs/`。旧 `setup/` は `docs/setup/`。
- `src/` はソルバー本体、`src/include/rans/` は公開ヘッダ、`main/` はケース別の入力・境界条件・解析・出力の実行入口。
- 環境確認用コードは `tests/smoke/`。ソルバー実装と混在させない。
- 計算・前処理の生成物は `results/`、再生成可能なビルドは `build/`。
- チェックサム照合はリポジトリルートで `sha256sum -c datasets/CHECKSUMS.sha256`。
