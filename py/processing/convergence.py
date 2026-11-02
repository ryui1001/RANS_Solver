"""ソルバー収束履歴 CSV の共通処理。

検証・回帰テストから使う小さな純関数のみ置く。フォーマット仕様の
変更は OpenSpec 仕様変更として扱う(python-style.md)。
"""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class ConvergenceSummary:
    """収束履歴の要約。

    Attributes:
        final: 最終行の residual 値。
        reduction: log10(初值) - log10(終值)。大きいほど収束が進む。
        iterations: 行数(残差評価回数)。
    """

    final: float
    reduction: float
    iterations: int


def summarize_residual_history(csv_path: Path, column: str = "residual") -> ConvergenceSummary:
    """残差履歴 CSV(列ヘッダ付き・1 行 1 イテレーション)を要約する。

    Args:
        csv_path: 残差列を持つ CSV のパス。
        column: 残差値の列名。

    Returns:
        最終値・対数低下桁数・反復数。

    Raises:
        ValueError: 行数が 2 未満、値が非有限、または非正(対数を取れない)の場合。
    """
    values: list[float] = []
    with csv_path.open(newline="") as f:
        for row in csv.DictReader(f):
            values.append(float(row[column]))
    if len(values) < 2:
        raise ValueError(f"残差が 2 行未満では収束を評価できない: {len(values)} 行")
    if any(not math.isfinite(v) for v in values):
        raise ValueError("残差に非有限(NaN/inf)の値がある")
    if any(v <= 0 for v in values):
        raise ValueError("残差に非正の値がある(対数低下を定義できない)")
    reduction = math.log10(values[0]) - math.log10(values[-1])
    return ConvergenceSummary(final=values[-1], reduction=reduction, iterations=len(values))
