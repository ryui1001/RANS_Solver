"""検証パイプライン自体の smoke テスト: データ台帳 CHECKSUMS.sha256 の書式検査。

ハッシュ実再計算(797MB zip 含む)は検証実行時のスクリプトに任せ、
ここでは収集・決定性を担保する軽量検査のみ行う(AGENTS.md: 検証は決定的に)。
"""

import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]  # リポジトリルート(programs/ の一つ上)
CHECKSUMS = REPO / "datasets" / "CHECKSUMS.sha256"
LINE = re.compile(r"^[0-9a-f]{64}  \S.+$")  # sha256sum 標準書式: hash + 2空間 + パス


def test_checksums_file_exists() -> None:
    assert CHECKSUMS.is_file(), f"{CHECKSUMS} が無い(datasets/CHECKSUMS.sha256)"


def test_checksums_lines_are_sha256sum_format() -> None:
    lines = CHECKSUMS.read_text().splitlines()
    body = [ln for ln in lines if ln and not ln.startswith("#")]
    assert body, "CHECKSUMS にエントリが無い"
    bad = [ln for ln in body if not LINE.match(ln)]
    assert not bad, f"sha256sum 書式に違反する行: {bad[:3]}"


def test_checksums_paths_unique() -> None:
    body = [ln for ln in CHECKSUMS.read_text().splitlines()
            if ln and not ln.startswith("#")]
    paths = [ln.split("  ", 1)[1] for ln in body if LINE.match(ln)]
    assert len(paths) == len(set(paths)), "CHECKSUMS に重複パスがある"
