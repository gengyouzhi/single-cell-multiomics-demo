"""Shared utilities for the single-cell / spatial multi-omics demo.

Provides:
  * Repo-relative DATA_DIR / FIG_DIR so scripts work from any CWD.
  * A `savefig` helper that writes PNGs into results/figures and closes them.
  * A small `download` helper (with local cache) for the heavier modules.
  * DATA_URLS: permanent public links to the 10x Genomics datasets.

All analysis scripts import from here so output locations stay consistent.
"""
from __future__ import annotations

import urllib.request
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # headless / CI friendly
import matplotlib.pyplot as plt

# ── Repo layout ──────────────────────────────────────────────────────────────
REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = REPO_ROOT / "data" / "raw"
FIG_DIR = REPO_ROOT / "results" / "figures"
DATA_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

# ── Public, permanent dataset links (10x Genomics) ────────────────────────────
# The lightweight modules (01, 04) fetch via scanpy/squidpy built-ins.
# The heavier modules (02, 03) can use these if a direct loader is preferred.
DATA_URLS = {
    "pbmc_10k_protein_v3": (
        "https://cf.10xgenomics.com/samples/cell-exp/3.0.0/"
        "pbmc_10k_protein_v3/pbmc_10k_protein_v3_filtered_feature_bc_matrix.tar.gz"
    ),
}


def savefig(fig, name: str, dpi: int = 150) -> Path:
    """Persist a matplotlib figure (or scanpy plotting object) to
    results/figures/<name> and close it.

    Accepts: matplotlib Figure, matplotlib Axes, or scanpy plotting objects
    (DotPlot / MatrixPlot / StackedViolin) which expose their own `.savefig`.
    """
    path = FIG_DIR / name

    # scanpy plotting objects expose their own saver
    if hasattr(fig, "savefig") and not isinstance(fig, plt.Figure):
        try:
            fig.savefig(path)
            print(f"[fig] wrote {path}")
            return path
        except TypeError:
            pass  # fall through to generic handling

    # matplotlib Axes -> underlying Figure
    if hasattr(fig, "figure") and not isinstance(fig, plt.Figure):
        fig = fig.figure

    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"[fig] wrote {path}")
    return path


def download(url: str, dest: Path, desc: str | None = None) -> Path:
    """Download `url` to `dest`, honoring a local cache."""
    if dest.exists():
        print(f"[dl ] cached {dest}")
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    print(f"[dl ] downloading {desc or url}")
    urllib.request.urlretrieve(url, dest)
    print(f"[dl ] saved {dest} ({dest.stat().st_size / 1e6:.1f} MB)")
    return dest


def banner(title: str) -> None:
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70)
