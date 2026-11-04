# Python コーディング規約(RANS_Solver 検証・データ処理)

## 基本

- Python **3.12 以上**。仮想環境はプロジェクト直下 `.venv`(uv で作成、git 除外)。
- 依存管理: `pyproject.toml` + `uv lock`(検証用は `programs/tools/` 配下にまとめてよい)。
- リンタ/フォーマット: **ruff**(`uvx ruff check` / `uvx ruff format`)、型チェック: **mypy**。
- 主要ライブラリ: `numpy`, `matplotlib`, `pytest`。科学計算依存は用途を絞って追加する。

## 規約

- PEP 8 準拠(ruff format が正)。識別子は snake_case、クラスは PascalCase。
- 公開関数には型ヒント必須。docstring は NumPy 形式(引数・戻り値・参照)。
- 検証スクリプトは `programs/tests/verification/test_*.py`(pytest 収集可)とし、
  データ処理・可視化の utility は `programs/tools/processing/` に置く。
- 検証コードは決定的でなければならない: 乱数を使う場合は seed を固定し、記録する。
- ソルバー出力の読み取りはパーサを一元化する(`programs/tools/processing/reader.py`)。
  フォーマット変更は仕様変更として OpenSpec に起こす。

## データと出力

- 検証で生成した図・CSV は `results/`(git 除外)に書き、リポジトリにバイナリを残さない。
- 回帰基準となる数値(収束履歴の最終値、抗力係数など)は
  `programs/tests/regression/golden/` に小さな JSON/CSV として版本管理する。
