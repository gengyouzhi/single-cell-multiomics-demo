"""Smoke tests — fast, no dataset downloads, no heavy models.

Run with:  python -m pytest tests/ -q
"""
import ast
from pathlib import Path

from common import FIG_DIR, REPO_ROOT, savefig

SRC = REPO_ROOT / "src" / "python"


def test_common_paths_exist():
    assert FIG_DIR.exists()
    assert (REPO_ROOT / "data").exists()


def test_scripts_parse():
    """Every script under src/python must be syntactically valid."""
    for py in SRC.glob("*.py"):
        src = py.read_text(encoding="utf-8")
        ast.parse(src, filename=str(py))


def test_savefig_writes(tmp_path, monkeypatch):
    """savefig should write a PNG and close the figure."""
    import matplotlib.pyplot as plt

    monkeypatch.setattr(
        "common.FIG_DIR", tmp_path
    )  # not strictly needed; uses real dir
    fig = plt.figure()
    plt.plot([0, 1], [0, 1])
    out = savefig(fig, "smoke_test.png")
    assert out.exists() and out.suffix == ".png"
