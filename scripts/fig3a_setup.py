"""Figure 3a: study design, drawn (two arms: physiologic state, exogenous interferon).

User 2026-12-01: the move from Figure 2 (co-variation within a condition) to
differences across state / stimulation was not obvious; first diagram was "not
the kind of diagram I had in mind": more graphics for stimulation ("thunder"
clip-art style) and disease; drop the right half (design comparison, questions,
note). Inspiration (study-design panels in the literature; text descriptions
found by web search, 2026-12-01): Martin et al. 2019 Cell Fig. 1A (resected
ileum, paired inflamed / uninflamed tissue), IBDverse Fig. 1a (healthy donors
and CD patients -> biopsies -> single cells), Kang et al. 2018 (donor PBMCs
cultured with or without IFN-beta), Hagai et al. 2018 Nature Fig. 1a (fibroblasts
from several species, stimulated or control), the Immune Dictionary Fig. 1
(cytokine stimulation workflow). Shared vocabulary: person silhouettes for
donors, a tissue strip for disease state, dishes with a stimulus symbol, a
lightning bolt for the stimulus.

  top     physiologic state (in vivo): healthy donor and Crohn's patient ->
          ileal biopsies: healthy, CD uninflamed, CD inflamed (villi blunted,
          immune cells, interferon-high marks in violet) -> single cells
  bottom  exogenous interferon (in vitro): cells of one donor (fibroblast,
          ciliated cell, monocyte, lymphocyte icons; several species for
          fibroblasts) -> control dish and IFN dish under a violet bolt
          (IFN-alpha / beta, gamma, lambda)
  right   both arms end in the same read-out: ANTXR2 per donor, condition vs
          reference (schematic box + strip; MX1 alongside)
Everything is drawn in inch coordinates (aspect equal), so shapes are true.
Explanations live in the caption (story/fig3_captions.md); marks are schematic.

    python scripts/fig3a_setup.py -> /data/antxr2/fig2/panels/fig3a_setup.{svg,png}
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, Polygon

import fig2b_landscape as F      # house style
from fig2_fib_scatter import ACCENT, NEUTRAL

warnings.filterwarnings("ignore")
FIG = Path("/data/antxr2/fig2")
W, H = 7.0, 2.15
TISSUE, TISSUE_EDGE = "#ece7e1", "#8f8a83"
SOFT = "#f4f3f0"


def txt(ax, x, y, s, size=5.6, color=None, **kw):
    ax.text(x, y, s, fontsize=size, color=color or F.INK2, linespacing=1.15, **kw)


def arrow(ax, a, b, label=None, dy=0.05, color=None):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=7, lw=0.8, color=color or F.INK2,
                                 shrinkA=0, shrinkB=0, zorder=2))
    if label:
        txt(ax, (a[0] + b[0]) / 2, max(a[1], b[1]) + dy, label, size=5.2, ha="center", va="bottom", style="italic")


def person(ax, x, y, s, col):
    """Silhouette: head + shoulders; (x, y) = feet centre, s = height."""
    ax.add_patch(Circle((x, y + 0.78 * s), 0.17 * s, fc=col, ec="none", zorder=3))
    ax.add_patch(FancyBboxPatch((x - 0.27 * s, y), 0.54 * s, 0.52 * s, boxstyle=f"round,pad=0,rounding_size={0.2 * s}",
                                fc=col, ec="none", zorder=3))


def villi(ax, x0, y0, w, h, n, frac, inflamed=False, rng=None):
    """Mucosa strip: a base band and n villi (rounded fingers) of height frac * h."""
    base = 0.22 * h
    pts = [(x0, y0), (x0 + w, y0), (x0 + w, y0 + base)]
    fw = w / n * 0.62
    for i in range(n)[::-1]:
        cx = x0 + (i + 0.5) * w / n
        fh = frac * (h - base) * (0.85 + 0.3 * rng.random()) if inflamed else frac * (h - base)
        r = fw / 2
        pts += [(cx + r, y0 + base), (cx + r, y0 + base + max(fh - r, 0))]
        ang = np.linspace(0, np.pi, 9)
        pts += [(cx + r * np.cos(a), y0 + base + max(fh - r, 0) + r * np.sin(a)) for a in ang]
        pts += [(cx - r, y0 + base)]
    pts += [(x0, y0 + base)]
    ax.add_patch(Polygon(pts, closed=True, fc=TISSUE, ec=TISSUE_EDGE, lw=0.6, zorder=3, joinstyle="round"))
    if inflamed:   # immune infiltrate (ink) and interferon-high cells (violet) in the base
        k = 16
        ax.scatter(x0 + 0.05 * w + 0.9 * w * rng.random(k), y0 + 0.02 + 0.6 * base * rng.random(k) + 0.03,
                   s=2.2, color=F.INK2, lw=0, zorder=4)
        ax.scatter(x0 + 0.05 * w + 0.9 * w * rng.random(9), y0 + 0.04 + (base + 0.25 * (h - base)) * rng.random(9),
                   s=5, color=ACCENT, lw=0, zorder=4)


def dish(ax, x, y, r, rng, ink=None):
    ax.add_patch(Ellipse((x, y), 2 * r, 0.72 * r, fc=SOFT, ec=F.INK2, lw=0.7, zorder=3))
    ax.add_patch(Ellipse((x, y + 0.02 * r), 1.75 * r, 0.56 * r, fc="none", ec=NEUTRAL, lw=0.4, zorder=3))
    for _ in range(11):
        a, d = rng.uniform(0, 2 * np.pi), rng.uniform(0, 0.75) ** 0.5
        ax.add_patch(Ellipse((x + 0.72 * r * d * np.cos(a), y + 0.22 * r * d * np.sin(a)), 0.16 * r, 0.07 * r,
                             angle=rng.uniform(-30, 30), fc=ink or NEUTRAL, ec="none", zorder=4))


def bolt(ax, x, y, s, col):
    p = np.array([(0.10, 1.0), (-0.32, 0.02), (-0.02, 0.06), (-0.22, -1.0), (0.38, 0.22), (0.06, 0.16), (0.36, 1.0)])
    ax.add_patch(Polygon(p * s + (x, y), closed=True, fc=col, ec=F.SURF, lw=0.6, zorder=5, joinstyle="miter"))


def cell_icons(ax, x, y, s):
    """fibroblast (spindle), ciliated cell, monocyte, lymphocyte; returns their x positions."""
    xs = [x + k * 0.36 * s * 2.2 for k in range(4)]
    ax.add_patch(Polygon([(xs[0] - 0.42 * s, y), (xs[0], y + 0.13 * s), (xs[0] + 0.42 * s, y), (xs[0], y - 0.13 * s)],
                         closed=True, fc=SOFT, ec=F.INK2, lw=0.6, zorder=3, joinstyle="round"))
    ax.add_patch(Ellipse((xs[0], y), 0.16 * s, 0.09 * s, fc=F.INK2, ec="none", zorder=4))
    ax.add_patch(FancyBboxPatch((xs[1] - 0.13 * s, y - 0.2 * s), 0.26 * s, 0.34 * s,
                                boxstyle=f"round,pad=0,rounding_size={0.05 * s}", fc=SOFT, ec=F.INK2, lw=0.6, zorder=3))
    ax.add_patch(Circle((xs[1], y - 0.08 * s), 0.06 * s, fc=F.INK2, ec="none", zorder=4))
    for dx in np.linspace(-0.1, 0.1, 5) * s:
        ax.plot([xs[1] + dx, xs[1] + dx + 0.02 * s], [y + 0.14 * s, y + 0.24 * s], color=F.INK2, lw=0.5, zorder=4)
    ax.add_patch(Circle((xs[2], y), 0.18 * s, fc=SOFT, ec=F.INK2, lw=0.6, zorder=3))
    ax.add_patch(Ellipse((xs[2] + 0.03 * s, y), 0.2 * s, 0.12 * s, angle=35, fc=F.INK2, ec="none", zorder=4))
    ax.add_patch(Circle((xs[3], y), 0.13 * s, fc=SOFT, ec=F.INK2, lw=0.6, zorder=3))
    ax.add_patch(Circle((xs[3], y), 0.095 * s, fc=F.INK2, ec="none", zorder=4))
    return xs


def readout(fig, ax_main, x, y, w, h):
    """Schematic box + strip: reference vs condition, ANTXR2 per donor."""
    b = ax_main.transData.transform([(x, y), (x + w, y + h)])
    inv = fig.transFigure.inverted().transform(b)
    a = fig.add_axes([inv[0, 0], inv[0, 1], inv[1, 0] - inv[0, 0], inv[1, 1] - inv[0, 1]])
    rng = np.random.default_rng(5)
    for xx, col, mu in ((0, NEUTRAL, 0.0), (1, ACCENT, 0.6)):
        v = mu + rng.normal(0, 0.2, 8)
        F.box(a, xx, v, col, width=0.5, lw=0.8)
        F.strip(a, xx, v, col, half=0.1, s=5, rng=rng)
    a.set_xlim(-0.6, 1.6)
    a.set_ylim(-0.7, 1.3)
    a.set_xticks([0, 1])
    a.set_xticklabels(["reference", "condition"], fontsize=5.0)
    a.tick_params(axis="x", length=0, pad=1)
    a.set_yticks([])
    for s_ in ("top", "right"):
        a.spines[s_].set_visible(False)
    a.set_ylabel("ANTXR2\nper donor", fontsize=5.2, labelpad=2)
    return a


def main():
    rng = np.random.default_rng(11)
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.set_aspect("equal")
    ax.axis("off")
    ytop, ybot = 1.3, 0.22                # lane baselines

    # ---------------- top lane: physiologic state, in vivo
    txt(ax, 0.3, H - 0.06, "Physiologic state · in vivo", size=6.3, color=F.INK, fontweight="bold", va="top")
    person(ax, 0.5, ytop + 0.05, 0.42, F.STATE_COL["normal"])
    person(ax, 0.95, ytop + 0.05, 0.42, F.STATE_COL["cd_inflamed"])
    txt(ax, 0.5, ytop - 0.03, "healthy\ndonor", size=5.2, ha="center", va="top")
    txt(ax, 0.95, ytop - 0.03, "Crohn's\npatient", size=5.2, ha="center", va="top")
    arrow(ax, (1.25, ytop + 0.26), (1.5, ytop + 0.26), "biopsy")
    sw, sh, gap = 0.66, 0.42, 0.14
    strips = [("healthy", 1.0, False), ("CD uninflamed", 0.95, False), ("CD inflamed", 0.42, True)]
    for k, (lab, frac, infl) in enumerate(strips):
        x0 = 1.62 + k * (sw + gap)
        villi(ax, x0, ytop + 0.07, sw, sh, 6, frac, inflamed=infl, rng=rng)
        txt(ax, x0 + sw / 2, ytop - 0.03, lab, size=5.3, color=F.INK, ha="center", va="top")
    xi = 1.62 + 2 * (sw + gap)                # key for the inflamed strip's marks
    ax.scatter([xi + 0.05], [ytop - 0.2], s=5, color=ACCENT, lw=0)
    txt(ax, xi + 0.1, ytop - 0.2, "interferon-high cells", size=4.9, va="center")
    xa, xb = 1.62 + (sw + gap), 1.62 + 2 * (sw + gap) + sw
    yb = ytop + 0.07 + sh + 0.08
    ax.plot([xa, xa, xb, xb], [yb - 0.03, yb, yb, yb - 0.03], color=F.INK2, lw=0.6)
    txt(ax, (xa + xb) / 2, yb + 0.02, "same patient (paired cohorts)", size=5.0, ha="center", va="bottom")
    arrow(ax, (4.05, ytop + 0.26), (4.4, ytop + 0.26), "single cells")

    # ---------------- bottom lane: exogenous interferon, in vitro
    txt(ax, 0.3, ybot + 0.84, "Exogenous interferon · in vitro", size=6.3, color=F.INK, fontweight="bold",
        va="top")
    cell_icons(ax, 0.42, ybot + 0.32, 0.42)
    txt(ax, 0.3, ybot + 0.02, "fibroblasts, airway epithelium, blood cells,\nkeratinocytes; fibroblasts from 10 species",
        size=5.0, va="top")
    arrow(ax, (1.9, ybot + 0.3), (2.15, ybot + 0.3), "culture")
    dish(ax, 2.6, ybot + 0.26, 0.3, rng)
    txt(ax, 2.6, ybot + 0.06, "control", size=5.3, color=F.INK, ha="center", va="top")
    dish(ax, 3.5, ybot + 0.26, 0.3, rng, ink=matplotlib.colors.to_rgba(ACCENT, 0.75))
    bolt(ax, 3.5, ybot + 0.6, 0.2, ACCENT)
    txt(ax, 3.5, ybot + 0.06, "+ interferon", size=5.3, color=F.INK, ha="center", va="top")
    txt(ax, 3.75, ybot + 0.64, "IFN-α, β (type I)\nIFN-γ (type II)\nIFN-λ (type III)", size=5.0, va="center")
    txt(ax, 3.05, ybot + 0.26, "same\ndonor", size=4.9, ha="center", va="center", style="italic")

    # ---------------- shared read-out
    ax.add_patch(FancyArrowPatch((4.45, ytop + 0.26), (5.1, 1.12), connectionstyle="arc3,rad=-0.2",
                                 arrowstyle="-|>", mutation_scale=7, lw=0.8, color=F.INK2, zorder=2))
    ax.add_patch(FancyArrowPatch((3.9, ybot + 0.2), (5.1, 0.68), connectionstyle="arc3,rad=0.25",
                                 arrowstyle="-|>", mutation_scale=7, lw=0.8, color=F.INK2, zorder=2))
    readout(fig, ax, 5.55, 0.55, 1.2, 0.92)
    txt(ax, 6.15, 1.58, "same read-out", size=6.0, color=F.INK, fontweight="bold", ha="center", va="bottom")
    txt(ax, 6.15, 0.3, "pooled per donor and cell type;\nMX1 measured alongside", size=5.0, ha="center",
        va="top")
    png = FIG / "panels/fig3a_setup.png"
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    print(f"wrote {png}")


if __name__ == "__main__":
    main()
