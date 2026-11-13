"""Pytest bootstrap: make src/python importable (for `from common import ...`)."""
from pathlib import Path
import sys

SRC_PY = Path(__file__).resolve().parent / "src" / "python"
if str(SRC_PY) not in sys.path:
    sys.path.insert(0, str(SRC_PY))
