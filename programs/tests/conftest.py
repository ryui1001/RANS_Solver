"""Shared pytest imports for verification tests and processing tools."""
import sys
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[2]  # リポジトリルート(programs/ の一つ上)
sys.path.insert(0, str(_ROOT / "programs" / "tools"))
sys.path.insert(0, str(_ROOT / "programs" / "tools" / "scripts"))
