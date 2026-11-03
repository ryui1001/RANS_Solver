"""pytest 共通設定: py/ をトップレベルインポートパスに追加する。

`py` という名前は pytest 系ライブラリと衝突するため、py/ 配下の
パッケージは `from processing.xxx import ...` 形式で参照する。
(pytest rootdir は py/pyproject.toml により py/ になる)
"""

import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))          # py/ 配下(processing 等)
sys.path.insert(0, str(_HERE.parent / "scripts"))  # validation_runner 等の検証ハーネス
