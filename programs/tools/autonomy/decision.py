"""失敗/成功の分類・シグネチャ正規化・進展判定の純粋関数群。

進展の定義(テスト値): メトリクス(stdout 最終行の数値、小さいほど良い)が
暫定最良値から eps より大きく改善した場合だけ「進展」。コミット数や
変更ファイル数は進展としない(ユーザー要求)。
"""
from __future__ import annotations

import hashlib
import re

# 人間判断待ちを表す予約終了コード(worker 側から合図する既定値)
AWAITING_HUMAN_EXIT = 125

_HEX = re.compile(r"[0-9a-fA-F]{8,}")
_NUM = re.compile(r"\d+(?:\.\d+)?")


def normalize(text: str) -> str:
    """ログから揮発性(長い16進・数値)を除去して比較可能にする。"""
    t = _HEX.sub("<HEX>", text or "")
    t = _NUM.sub("<N>", t)
    return re.sub(r"\s+", " ", t).strip()


def signature(exit_code: object, stdout: str, stderr: str) -> str:
    body = f"exit={exit_code}\n{normalize(stdout)}\n{normalize(stderr)}"
    return hashlib.sha256(body.encode("utf-8")).hexdigest()[:16]


def parse_metric(stdout: str) -> float | None:
    """stdout 最終の非空行を数値として解釈(出来なければ None)。"""
    for line in reversed((stdout or "").splitlines()):
        line = line.strip()
        if line:
            try:
                return float(line)
            except ValueError:
                return None
    return None


def improved(best: float | None, metric: float | None, eps: float) -> bool:
    """best に対し metric が eps より大きく改善していれば True(初回は True)。"""
    if metric is None:
        return False
    if best is None:
        return True
    return (best - metric) > eps
