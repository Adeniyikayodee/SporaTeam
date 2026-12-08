"""Shared forest-plot style for paper figures."""
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(os.environ.get("SPORA_ROOT", Path(__file__).resolve().parents[2]))
D = ROOT / "data/science"
OUT = D / "figures"
INK, MUTED, GRID, BLUE = "#191919", "#666666", "#e6e6e6", "#257de0"


def forest(rows, xlabel, path, title):
    """rows: list of (label, est, lo, hi), or (header,) for a section heading."""
    fig, ax = plt.subplots(figsize=(6.4, 0.32 * len(rows) + 1.1))
    for i, r in enumerate(rows):
        y = len(rows) - i
        if len(r) == 1:
            ax.text(-0.02, y, r[0], transform=ax.get_yaxis_transform(), ha="right", va="center", color=INK, weight="bold", fontsize=9)
            continue
        label, est, lo, hi = r
        ax.plot([lo, hi], [y, y], color=BLUE, lw=2, solid_capstyle="round")
        ax.plot(est, y, "o", color=BLUE, ms=6, mec="white", mew=1.5)
        ax.text(-0.02, y, label, transform=ax.get_yaxis_transform(), ha="right", va="center", color=MUTED, fontsize=9)
    ax.axvline(0, color=MUTED, lw=1)
    ax.set_yticks([])
    ax.set_ylim(0.3, len(rows) + 0.7)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=8)
    ax.set_xlabel(xlabel, color=MUTED, fontsize=9)
    ax.set_title(title, color=INK, fontsize=10, loc="left")
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{path}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{path}.png", dpi=200, bbox_inches="tight")
    print(OUT / f"{path}.png")
