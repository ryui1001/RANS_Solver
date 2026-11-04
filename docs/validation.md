# 検証基盤

ソルバー出力をベンチマーク参照データと比較し、合否を記録する仕組み。
実行は `programs/tools/scripts/run_validation.sh`(uvx ベース、システムツール不要)。

## 構成

| パス | 役割 | Git |
|---|---|---|
| `programs/tests/criteria/*.toml` | 検証合格基準(受入閾値・根拠・承認状態) | する |
| `docs/validation-schema.md` | 結果レコード(JSON/CSV/MD)のスキーマ定義 | する |
| `results/validation/<run_id>/` | 実行結果 run.json / checks.csv / summary.md / logs/ | しない |
| `programs/tests/verification/test_*.py` | 数値比較テスト本体(pytest・決定的) | する |
| `programs/tests/regression/golden/` | 回帰基準の数値(小さな JSON/CSV) | する |

## 手順(データが揃ったフェーズで)

1. `programs/tools/scripts/build.sh` → `programs/tools/scripts/run_validation.sh` でビルド〜テスト〜基準検査を一括実行
2. 各ベンチマークは `programs/tests/verification/test_<dataset>_*.py` を追加し、
   `programs/tests/criteria/<dataset>.toml` の閾値を読む(**閾値をテストコードに直書きしない**)
3. 結果は `results/validation/<run_id>/` に追記式で蓄積。合否履歴は
   `checks.csv` を時系列で集約して評価する

## 保護ルール(AGENTS.md と同一)

- `programs/tests/criteria/` の変更は開発コードと同じコミットに入れない。
  緩和には人間承認が必要で、根拠を criteria 本文に書く。
  下検査: `programs/tools/scripts/check_criteria_change.sh`
- `criteria` の `status = "draft"` の間、その基準は合否判定に使わない
  (ランナーは skip として報告する)。人間承認後に `approved` へ変更する。
