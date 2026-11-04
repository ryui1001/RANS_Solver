# RANS_Solver エージェントルール（原則のみ）

グローバルルール(~/.config/opencode/AGENTS.md)に加えて適用。
作業開始時に必ずリポジトリ直下 **STATUS.md**（状態台帳・単一の情報源）を読むこと。
Git 追跡は programs/・AGENTS.md・.opencode/・openspec/・ルートの README/.gitignore のみ。
datasets/ docs/ results/ は Git 不入りで disk 上にだけ存在する。詳細手順は skills と docs/ を按需読む。

## 権限
- 自律作業: リポジトリ内の編集、ビルド・テスト実行、ローカル Git コミット、venv への導入、uvx 利用
- 人間承認必須: sudo/特権昇格、git push・公開、リポジトリ外変更、大量削除・履歴書換え(rebase/force push)、
  検証合格基準(criteria)の確定・緩和、ralph-tui の有効化
- 承認が必要なコマンドは実行せず、docs/environment-setup.md の「承認待ちコマンド」に対象・理由・影響を記録する

## 作業フロー
- 新しい機能は仕様先行(openspec/)。brainstorming→writing-plans→TDD→検証の superpowers フロー
- programs/ の変更: フルパイプライン(programs/tools/scripts/run_validation.sh)を完走させてからコミット。
  1コミット1論理変更、タイトルは英語命令形、本文に日本語詳細と検証コマンド・結果を書く
  （コミットログが経過記録の唯一の媒体。devlog は廃止済み）
- Git 不入りの変更(datasets/ docs/ STATUS.md): ビルドもテストもパイプラインも回さない。
  コミットも生成しない。状態が変わったら STATUS.md の該当行だけを更新する
- skip を pass と報告しない。検証なしに「正しい」と主張しない(証跡は results/ に自動保存)

## 物理とデータ
- 物理の数値実装は docs/specs/ の数式・文献と対応づける(コードコメントに文献 ID。索引: datasets/knowledge/README.md)
- 生データは改変しない。生データ・論文 PDF は Git 追跡絶対不可(特に GPPS/ETH)。照合: sha256sum -c datasets/CHECKSUMS.sha256
- criteria(programs/tests/criteria/)は開発コードと同じコミットで変更しない。緩和は人間承認+根拠明記

## 環境
- g++ 15.2.0/gfortran/OpenMPI 常設。cmake・ninja・clang-format・clang-tidy・ctest は uvx 経由
- ローカルLLM(Strata, http://127.0.0.1:8080)の再起動・多重起動禁止。詳細: docs/environment-setup.md
