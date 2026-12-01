"""Figure 3a: what Figure 3 compares (analysis set-up diagram).

User 2026-12-01: "the fact that we are talking about differences across
state/stim is not obvious when we transition to Figure 3. 3a needs to be a
diagram of our analysis setup" (diagramming skill). Figure 2 measured
co-variation across cells within one condition; Figure 3 measures a change in
ANTXR2's level between conditions. The drawing shows that mechanism, in the same
four-step layout as 2a:
  1 conditions   physiologic state in vivo (healthy, CD uninflamed, CD inflamed)
                 and exogenous interferon in vitro (control vs IFN-alpha, -beta,
                 -gamma, -lambda)
  2 one value per donor   the cells of one type from one donor pooled: ANTXR2
                 counts per 10k (MX1 the same way, as the interferon yardstick)
  3 compare      the two designs, drawn as what they are: between donors (IBDverse
                 has one sample per donor, so states are different people: groups
                 compared) and within donor (paired biopsies, stimulated vs control
                 cells of the same donor: a fold change per donor)
  4 questions    which panel asks what (b-g)
Right: the contrast with Figure 2. Explanations live in the caption
(story/fig3_captions.md). Toy marks in step 3 are schematic, not data.

    python scripts/fig3a_setup.py -> /data/antxr2/fig2/panels/fig3a_setup.{svg,png}
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch

import fig2b_landscape as F      # house style
from fig2_fib_scatter import ACCENT, NEUTRAL
from fig2a_screen import arrow, note, step

warnings.filterwarnings("ignore")
FIG = Path("/data/antxr2/fig2")
SX = 0.86
H = 1.95


def chip(L, x, y, w, h, text, fc, ec, tc, fs=5.3, lw=0.7):
    L.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.003,rounding_size=0.012", transform=L.transData,
                               fc=fc, ec=ec, lw=lw))
    L.text(x + w / 2, y + h / 2, text, transform=L.transData, fontsize=fs, color=tc, ha="center", va="center",
           linespacing=1.05)


def main():
    fig = plt.figure(figsize=(7.0, H))
    L = fig.add_axes([0, 0, SX, 1])
    L.axis("off")
    L.set_xlim(0, 1)
    L.set_ylim(0, 1)

    def A(r):
        return fig.add_axes([r[0] * SX, r[1], r[2] * SX, r[3]])
    top = 0.96

    # 1 conditions: two lanes
    step(L, 0.035, top, 1, "Contrast conditions")
    note(L, 0.035, 0.79, "physiologic state · in vivo", va="center", style="italic", fontsize=5.2)
    cw, ch = 0.072, 0.15
    for k, (lab, key, tc) in enumerate((("healthy", "normal", F.INK), ("CD\nuninflamed", "cd_uninflamed", F.SURF),
                                        ("CD\ninflamed", "cd_inflamed", F.SURF))):
        chip(L, 0.035 + k * (cw + 0.008), 0.57, cw, ch, lab, F.STATE_COL[key], F.STATE_COL[key], tc)
    note(L, 0.035, 0.5, "gut biopsies", va="center", fontsize=5.0)
    note(L, 0.035, 0.37, "exogenous interferon · in vitro", va="center", style="italic", fontsize=5.2)
    chip(L, 0.035, 0.15, 0.092, ch, "control", F.SURF, NEUTRAL, F.INK)
    chip(L, 0.135, 0.15, 0.132, ch, "IFN-α, β,\nγ or λ", matplotlib.colors.to_rgba(F.INK, 0.08), F.INK, F.INK)
    note(L, 0.035, 0.08, "cultured cells, same donor", va="center", fontsize=5.0)
    arrow(L, (0.278, 0.45), (0.318, 0.45), "cells")

    # 2 one value per donor
    step(L, 0.32, top, 2, "Pool per donor")
    L.add_patch(FancyBboxPatch((0.33, 0.36), 0.075, 0.3, boxstyle="round,pad=0.004,rounding_size=0.015",
                               transform=L.transData, fc="#f4f3f0", ec=NEUTRAL, lw=0.6))
    rng = np.random.default_rng(2)
    L.scatter(0.3675 + rng.uniform(-0.028, 0.028, 22), 0.51 + rng.uniform(-0.12, 0.12, 22), s=3.5, color=NEUTRAL,
              lw=0, transform=L.transData, zorder=3)
    note(L, 0.3675, 0.3, "one donor,\none cell type", ha="center", va="top", fontsize=5.0)
    arrow(L, (0.41, 0.51), (0.455, 0.51), "pool")
    L.scatter([0.475], [0.51], s=40, color=ACCENT, edgecolor=F.SURF, lw=0.6, transform=L.transData, zorder=4)
    note(L, 0.475, 0.62, "ANTXR2 per\n10k counts", ha="center", va="bottom", color=F.INK, fontsize=5.3)
    note(L, 0.475, 0.4, "MX1 the\nsame way", ha="center", va="top", fontsize=5.0)
    arrow(L, (0.505, 0.45), (0.545, 0.45), "compare")

    # 3 compare: the two designs, schematic
    step(L, 0.55, top, 3, "Compare levels")
    a1 = A([0.552, 0.33, 0.108, 0.45])
    for x, col, mu in ((0, F.STATE_COL["normal"], 0.0), (1, F.STATE_COL["cd_inflamed"], 0.55)):
        y = mu + rng.normal(0, 0.22, 9)
        a1.scatter(x + rng.uniform(-0.18, 0.18, len(y)), y, s=5, color=col, edgecolor=F.SURF, lw=0.3, zorder=3)
        a1.plot([x - 0.25, x + 0.25], [np.median(y)] * 2, color=col, lw=1.2, zorder=4)
    a2 = A([0.69, 0.33, 0.095, 0.45])
    for k in range(6):
        y0 = rng.normal(0, 0.25)
        y1 = y0 + 0.45 + rng.normal(0, 0.12)
        a2.plot([0, 1], [y0, y1], color=NEUTRAL, lw=0.6, zorder=2)
        a2.scatter([0, 1], [y0, y1], s=5, color=[NEUTRAL, F.INK], edgecolor=F.SURF, lw=0.3, zorder=3)
    for a_, labs in ((a1, ("healthy", "inflamed")), (a2, ("ctrl", "IFN"))):
        a_.set_xlim(-0.45, 1.45)
        a_.set_ylim(-0.8, 1.25)
        a_.set_xticks([0, 1])
        a_.set_xticklabels(labs, fontsize=4.6)
        a_.tick_params(axis="x", length=0, pad=1)
        a_.set_yticks([])
        for s_ in ("top", "right"):
            a_.spines[s_].set_visible(False)
        a_.spines["left"].set_color(F.INK2)
        a_.spines["bottom"].set_color(F.INK2)
    note(L, 0.606, 0.83, "between donors", ha="center", va="center", color=F.INK, fontsize=5.4)
    note(L, 0.7375, 0.83, "within donor", ha="center", va="center", color=F.INK, fontsize=5.4)
    note(L, 0.606, 0.2, "states are different\npeople: groups\n(IBDverse)", ha="center", va="top", fontsize=4.9)
    note(L, 0.7375, 0.2, "fold change per\ndonor (paired biopsies,\nstimulation)", ha="center", va="top", fontsize=4.9)
    arrow(L, (0.79, 0.45), (0.83, 0.45), None)

    # 4 what each panel asks
    step(L, 0.835, top, 4, "Questions")
    qs = [("b", "with inflammation?"), ("c", "same patient?"), ("d", "how large, vs MX1?"), ("e", "which interferon?"),
          ("f", "which cell types?"), ("g", "which species?")]
    for k, (letter, q) in enumerate(qs):
        y = 0.77 - k * 0.115
        L.text(0.84, y, letter, transform=L.transData, fontsize=5.8, fontweight="bold", color=F.INK, va="center")
        note(L, 0.862, y, q, va="center", color=F.INK, fontsize=5.4)

    # right: the contrast with Figure 2
    fig.add_artist(plt.Line2D([SX + 0.012, SX + 0.012], [0.08, 0.93], color=F.GRID, lw=0.8))
    fig.text(SX + 0.028, 0.86, "Level, not\nco-variation", fontsize=6.0, fontweight="bold", color=F.INK, va="top",
             linespacing=1.35)
    fig.text(SX + 0.028, 0.56, "Figure 2: ρ across\ncells within one\ncondition.\nHere: the change\nbetween conditions.",
             fontsize=5.2, color=F.INK2, va="top", linespacing=1.35)
    png = FIG / "panels/fig3a_setup.png"
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    print(f"wrote {png}")


if __name__ == "__main__":
    main()
