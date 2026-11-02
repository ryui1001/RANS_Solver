"""pytest 共通設定: py/ をトップレベルインポートパスに追加する。

`py` という名前は pytest 系ライブラリと衝突するため、py/ 配下の
パッケージは `from processing.xxx import ...` 形式で参照する。
(pytest rootdir は py/pyproject.toml により py/ になる)
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
