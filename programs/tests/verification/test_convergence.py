"""programs/tools/processing/convergence.py の单元测试(mock 自律タスク実演・2026-11-02)。

決定的: 入力は tmp_path に合成 CSV を書き、外部データに依存しない。
"""

from __future__ import annotations

from pathlib import Path

import pytest

from processing.convergence import ConvergenceSummary, summarize_residual_history


def write_csv(tmp_path: Path, header: str, values: list[str]) -> Path:
    p = tmp_path / "hist.csv"
    p.write_text("\n".join([header, *values]) + "\n")
    return p


def test_reduction_counts_decades(tmp_path: Path) -> None:
    p = write_csv(tmp_path, "iter,residual", ["0,1.0e-2", "1,1.0e-4", "2,1.0e-7"])
    s = summarize_residual_history(p)
    assert s == ConvergenceSummary(final=1.0e-7, reduction=5.0, iterations=3)


def test_non_positive_residual_rejected(tmp_path: Path) -> None:
    p = write_csv(tmp_path, "residual", ["1e-3", "0.0"])
    with pytest.raises(ValueError, match="非正"):
        summarize_residual_history(p)


def test_too_few_rows_rejected(tmp_path: Path) -> None:
    p = write_csv(tmp_path, "residual", ["1e-3"])
    with pytest.raises(ValueError, match="2 行未満"):
        summarize_residual_history(p)


def test_nan_rejected(tmp_path: Path) -> None:
    p = write_csv(tmp_path, "residual", ["1e-3", "nan"])
    with pytest.raises(ValueError, match="非有限"):
        summarize_residual_history(p)
