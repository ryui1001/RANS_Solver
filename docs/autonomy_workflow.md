# 自律開発ワークフロー(Ralph TUI × OpenSpec × OpenCode)

ソルバー実装フェーズで、人間レビューを要所にはさみながら自律的に
開発ループを回すための運用文書。**Ralph の実行(`ralph-tui run`)は
人間の明示許可があるまで禁止**(AGENTS.md)。許可前は doctor と
本文書の手順確認に留める。

## 2 階層のループ

| ループ | 実行主体 | 単位 | 人間の関与 |
|---|---|---|---|
| 仕様ループ | OpenSpec CLI + 会話内 OpenCode | 変更(Change)1 つ | **提案承認が必須** |
| 実装ループ | Ralph TUI(認定制)または会話内 | OpenSpec タスク 1 項目 | 開始許可・レビュー |

## 仕様ループ(OpenSpec)

1. `openspec new change <id>` で仕様起こし(proposal / specs / design / tasks)
2. 人間が承認するまで実装しない(承認 = tasks.md の構造まで含む)
3. 物理の数値は `docs/specs/` の数式と `datasets/knowledge/README.md` の文献 ID を
   tasks の各項目に対応づける
4. 実装完了 → `openspec archive` で `openspec/specs/` に反映

## 実装ループ(1 タスクの生命輪)

```
tasks.md の未チェック項目を 1 つ選ぶ
  → 実装(TDD: 失敗するテストを先に)
  → programs/tools/scripts/run_validation.sh が fail を出さないことを確認
  → tasks.md のチェックを入れ、開発コードと分離したコミットへ
  → docs/devlog/ に追記(実施・検証コマンドと結果・次点)
  → 次のタスク(同じ変更の範囲内でのみ連続可)
```

停止条件(いずれかでループを止め人間に報告):
- 同一タスクで 3 回連続テスト失敗
- `programs/tests/criteria/` や `datasets/` 生データの変更が必要になった
  (基準緩和は人間承認事項)
- 担当タスク外のファイル変更が必要になった(スコープ拡大)
- Strata の起動・多重起動・設定変更が必要になった(禁止事項)

## Ralph TUI の運用(許可が取れてから)

- 設定: agent `opencode` / model `strata/qwen3.8-flash-next-q8`
  (検証済み doctor OK、Phase 1)。Strata は起動済みをそのまま使う
- タスク供給: `openspec/changes/<id>/tasks.md` のチェックボックスを
  プロンプトで参照させる。新規タスクの作り出しは禁止
- 実行ディレクトリは必ずプロジェクトルート(`AGENTS.md` が効くため)
- 1 エントリーの上限を小さく刻む(タスク 1〜2 個/エントリー)。
  各エントリー後に人間が `git log`・`run_validation.sh` 結果をレビュー
- Ralph のプロンプトにも criteria 保護(check_criteria_change.sh)と
  push 禁止を明記する

## 安全策の一覧(実装済みのもの)

| 策 | 実体 |
|---|---|
| 基準の密かな緩和防止 | `programs/tools/scripts/check_criteria_change.sh` + criteria draft→skip 規則 |
| 検証の捏造防止 | results/validation/<run_id>/ にログ・JSON を自動保存。skip を pass と区別(docs/validation-schema.md) |
| 未検証の PASS 主張防止 | readiness 報告は PASS/FAIL/PENDING のみ、skip≠PASS |
| 環境の多重起動防止 | AGENTS.md に Strata 起動禁止を明記 |
| 作業追跡 | docs/devlog/ + .superpowers/sdd/phase2/progress.md(台帳) |

## Mock タスク実演(2026-11-02・会話内 OpenCode)

実装ループ 1 輪を ralph なしで実演した。タスク:「収束履歴 CSV から
最終値と低下係数を返す処理関数 + pytest」。

| 輪の要素 | 実演内容 |
|---|---|
| 実装 | `programs/tools/processing/convergence.py`(残差履歴 CSV→対数低下桁数。型ヒント・NumPy docstring 規約準拠) |
| テスト | `programs/tests/verification/test_convergence.py`(決定的・tmp_path 使用・例外系含む 4 件) |
| 検証 | `programs/tools/scripts/test_python.sh -q` → 7 passed(既存 CHECKSUMS 検査含む) |
| コミット | 1 論理変更 1 コミット(英語命令形) |
| 副産物 | pytest rootdir が `programs/tools/pyproject.toml` で `py/` になることを確認。`programs/tests/conftest.py` で `from processing.x import y` 形式のインポート規約を固定(`py` はライブラリ名と衝突するため使用不可) |

教訓: タスク記述が「関数 1 つ + テスト」粒度だと 1 輪が短く、
Ralph の 1 エントリーに収まりよい。実装フェーズの tasks.md は
この粒度を標準とする。
