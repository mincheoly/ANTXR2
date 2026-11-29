"""Figure 2a: the gut dataset and the co-expression screen.

  left   IBDverse, 1.85 M cells on the published UMAP (fig1cd_row.panel_c; was 1c).
  right  how the screen scores one program in one population x state, and its two
         registers (story 1 "The arc"; memory coupling-two-registers):
         cells -> program score per cell (PC1 weights) -> ANTXR2's noise-corrected
         correlation with the score (memento) -> read two ways: raw rho, and
         ANTXR2's percentile among 200 genes matched on genomic span and
         expression. The small curve is a normal with the matched genes' mean and
         SD for one real case (IBDverse pooled fibroblasts, healthy, hallmark
         IFN-alpha response; landscape_ref/coupling.csv), with ANTXR2's rho marked;
         its shape is schematic, its numbers are not.
No in-panel title (captions: story/fig2_captions.md).

    python scripts/fig2a_screen.py -> /data/antxr2/fig2/panels/fig2a_screen.{svg,png}
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

import fig2b_landscape as F      # house style
import fig1cd_row as U
from fig2_fib_scatter import ACCENT, NEUTRAL

warnings.filterwarnings("ignore")
FIG = Path("/data/antxr2/fig2")
SRC = Path("/data/antxr2/program_coexpr/output/landscape_ref/coupling.csv")
BOX = dict(boxstyle="round,pad=0.012,rounding_size=0.02", fc="#f4f3f0", ec=F.GRID, lw=0.6)


def box(ax, x, y, w, h, head, body, accent=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, transform=ax.transAxes, clip_on=False, **(BOX | (dict(ec=ACCENT, lw=0.8)
                                                                              if accent else {}))))
    ax.text(x + 0.02, y + h - 0.035, head, transform=ax.transAxes, fontsize=6.3, fontweight="bold", va="top",
            color=F.INK)
    ax.text(x + 0.02, y + h - 0.115, body, transform=ax.transAxes, fontsize=5.6, va="top", color=F.INK2,
            linespacing=1.3)


def arrow(ax, a, b):
    ax.add_patch(FancyArrowPatch(a, b, transform=ax.transAxes, arrowstyle="-|>", mutation_scale=7, lw=0.7,
                                 color=F.INK2))


def main():
    c = pd.read_csv(SRC)
    ex = c[(c.population == "fibroblast (pooled)") & (c.state == "normal") & (c.scheme == "pc1")
           & (c.unit == "hallmark:INTERFERON_ALPHA_RESPONSE")].iloc[0]

    fig = plt.figure(figsize=(7.0, 3.0))
    ax_u = fig.add_axes([0.0, 0.27, 0.33, 0.72])
    lax = fig.add_axes([0.0, 0.0, 0.36, 0.24])
    U.panel_c(ax_u, lax)
    ax = fig.add_axes([0.375, 0.035, 0.61, 0.94])
    ax.axis("off")
    # row 1: the estimate
    box(ax, 0.00, 0.62, 0.29, 0.36, "1  Cells", "one population\nin one state")
    box(ax, 0.355, 0.62, 0.29, 0.36, "2  Program score", "per cell: PC1-weighted\nmean of the program's\ngenes "
        "(118 programs)")
    box(ax, 0.71, 0.62, 0.29, 0.36, "3  ρ with ANTXR2", "across cells, corrected\nfor counting noise\n(memento)")
    arrow(ax, (0.295, 0.80), (0.35, 0.80))
    arrow(ax, (0.65, 0.80), (0.705, 0.80))
    # row 2: the two registers
    box(ax, 0.00, 0.0, 0.40, 0.50, "Raw register:  ρ",
        "Does ANTXR2 move with the\nprogram? Random genes sit at\n+0.06 to +0.18 with random\nprograms, "
        "so ρ alone is not\nspecific.")
    box(ax, 0.45, 0.0, 0.55, 0.50, "Matched-gene register:  percentile",
        "ANTXR2 among 200 genes matched\non genomic span and expression", accent=True)
    arrow(ax, (0.86, 0.615), (0.78, 0.505))
    arrow(ax, (0.80, 0.615), (0.25, 0.505))
    # inset: matched genes' distribution for one real case
    ai = ax.inset_axes([0.49, 0.04, 0.47, 0.2])
    xs = np.linspace(ex.anchor_mean - 3.2 * ex.anchor_sd, max(ex.rho, ex.anchor_mean + 3.2 * ex.anchor_sd) + 0.03,
                     200)
    ys = np.exp(-0.5 * ((xs - ex.anchor_mean) / ex.anchor_sd) ** 2)
    ai.fill_between(xs, ys, color=NEUTRAL, alpha=0.6, lw=0)
    ai.axvline(ex.rho, ymax=0.95, color=ACCENT, lw=1.2)
    ai.text(ex.rho + 0.01, 0.75, f"ANTXR2\nρ {ex.rho:.2f}\n{ex.pct:.0f}th pct", color=ACCENT, fontsize=5.2,
            ha="left", va="center")
    ai.text(ex.anchor_mean - 1.3 * ex.anchor_sd, 0.75, f"matched\ngenes\nρ {ex.anchor_mean:+.2f}", color=F.INK2,
            fontsize=5.2, ha="right", va="center")
    ai.set_xlim(xs[0] - 0.12, xs[-1] + 0.12)
    ai.set_ylim(0, 1.05)
    ai.axis("off")
    png = FIG / "panels/fig2a_screen.png"
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    print(f"wrote {png}; example rho {ex.rho:.3f}, anchors {ex.anchor_mean:.3f} +- {ex.anchor_sd:.3f}, "
          f"pct {ex.pct:.1f}")


if __name__ == "__main__":
    main()
