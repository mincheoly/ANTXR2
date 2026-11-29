"""Figure 1a (redesign 2, user 2026-11-23): ANTXR2 is ubiquitous, not uniform,
and the data to study it are rich.

Left: generic pictogram (restroom-sign style, drawn here) with magnifier
circles on 7 body regions, linked to blocks of the dot plot. Middle: dot plot,
rows = Tabula Sapiens tissues (head to toe), columns = cell group; dot size =
fraction of cells with >= 1 ANTXR2 UMI, colour = log mean CP10k min-max scaled
within each cell group (user 2026-11-23; comparisons stay within one cell group on
one platform, so the counting-mode effect cancels) (donor-equal
weight; one platform). Hollow = a single donor.

    -> /data/antxr2/fig1/panels/fig1a_dots.png
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.patches import Circle, ConnectionPatch, FancyBboxPatch

import fig1_panels as P

warnings.filterwarnings("ignore")
ROOT = Path("/data/antxr2/fig1")
SEQ = LinearSegmentedColormap.from_list("blue", ["#cde2fb", "#86b6ef", "#3987e5", "#256abf", "#104281", "#0d366b"])
GROUPS = ["Epithelial", "Stromal", "Endothelial", "Myeloid", "Lymphoid", "Neural"]
FIGURE = "#8a93a3"     # pictogram fill
REDS = LinearSegmentedColormap.from_list("reds", ["#fbe4e3", "#f3a9a7", "#e34948", "#b52d2c", "#7a1716"])
REGIONS = [  # name, tissues (head to toe), magnifier (x, y, r) in pictogram units (feet 0, crown 8)
    ("Head & neck", ["Eye", "Ear", "Tongue", "Salivary_Gland", "Thymus", "Trachea"], (0, 7.25, 0.62)),
    ("Thorax", ["Lung", "Heart", "Mammary"], (0, 5.95, 0.45)),
    ("Upper abdomen", ["Liver", "Stomach", "Pancreas", "Spleen", "Kidney"], (0, 5.17, 0.3)),
    ("Gut", ["Small_Intestine", "Large_Intestine"], (0, 4.55, 0.3)),
    ("Pelvis", ["Bladder", "Prostate", "Uterus", "Ovary"], (0, 3.93, 0.3)),
    ("Body-wide", ["Skin", "Fat", "Muscle", "Vasculature"], None),            # from the bracket under the feet
    ("Blood & immune", ["Blood", "Bone_Marrow", "Lymph_Node"], None),
]
HFS = {"Skin", "Small_Intestine", "Large_Intestine"}   # gingiva is not sampled in Tabula Sapiens; tongue is not an HFS site

def _smooth(pts, n=200, closed=True):
    """Catmull-Rom spline through pts (a closed loop by default)."""
    p = np.asarray(pts, float)
    if closed:
        p = np.vstack([p[-1], p, p[0], p[1]])
    out = []
    for i in range(1, len(p) - 2):
        p0, p1, p2, p3 = p[i - 1], p[i], p[i + 1], p[i + 2]
        for t in np.linspace(0, 1, max(2, n // len(p)), endpoint=False):
            out.append(0.5 * ((2 * p1) + (-p0 + p2) * t + (2 * p0 - 5 * p1 + 4 * p2 - p3) * t ** 2
                              + (-p0 + 3 * p1 - 3 * p2 + p3) * t ** 3))
    return np.array(out)


def _limb(centre, widths, n=120):
    """Smooth closed outline around a centreline with a width profile (PCHIP through both,
    so elbows / knees taper without kinks). Returns (outline, end point, end direction)."""
    from scipy.interpolate import PchipInterpolator
    c = np.asarray(centre, float)
    u = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]
    u /= u[-1]
    t = np.linspace(0, 1, n)
    xy = np.c_[PchipInterpolator(u, c[:, 0])(t), PchipInterpolator(u, c[:, 1])(t)]
    w = PchipInterpolator(np.linspace(0, 1, len(widths)), widths)(t)
    d = np.gradient(xy, axis=0)
    d /= np.hypot(d[:, 0], d[:, 1])[:, None]
    nrm = np.c_[-d[:, 1], d[:, 0]]
    outline = np.vstack([xy + nrm * w[:, None] / 2, (xy - nrm * w[:, None] / 2)[::-1]])
    return outline, xy[-1], d[-1], w[-1]


def pictogram(ax):
    """Standing human silhouette from 8-head-height proportions (feet at y = 0, crown at
    y = 8). Limb widths follow typical proportions (upper arm ~0.45 head, forearm ~0.35,
    wrist ~0.24, thigh ~0.8, knee ~0.42, calf ~0.5, ankle ~0.22); limbs start inside the
    torso and end in rounded caps with the hand / foot attached along the limb. Same fill
    everywhere, so overlaps read as one figure."""
    from matplotlib.patches import Circle as Circ, Ellipse, Polygon
    kw = dict(fc=FIGURE, ec=FIGURE, lw=0.3, zorder=1)
    ax.add_patch(Ellipse((0, 7.45), 0.74, 1.02, **kw))                                          # head
    ax.add_patch(Polygon([(-0.16, 7.05), (0.16, 7.05), (0.2, 6.6), (-0.2, 6.6)], **kw))         # neck
    torso_r = [(0.2, 6.74), (0.6, 6.66), (0.86, 6.5), (0.9, 6.2), (0.82, 5.75), (0.7, 5.25), (0.63, 4.85),
               (0.69, 4.45), (0.8, 4.08), (0.68, 3.72), (0.08, 3.58)]
    ax.add_patch(Polygon(_smooth(torso_r + [(-x, y) for x, y in torso_r[::-1]]), **kw))        # torso
    for sx in (-1, 1):
        arm, end, dirn, wend = _limb([(0.62, 6.22), (0.9, 6.1), (1.0, 5.5), (1.04, 4.95), (1.11, 4.4),
                                      (1.18, 3.98)], [0.48, 0.44, 0.38, 0.31, 0.3, 0.24])
        ax.add_patch(Polygon(arm * [sx, 1], **kw))                                                # arm
        ax.add_patch(Circ((sx * 0.83, 6.3), 0.23, **kw))                                          # shoulder
        ax.add_patch(Circ((sx * end[0], end[1]), wend / 2, **kw))                                 # wrist cap
        hand = end + dirn * 0.26
        ang = np.degrees(np.arctan2(dirn[1], dirn[0])) - 90
        ax.add_patch(Ellipse((sx * hand[0], hand[1]), 0.3, 0.66, angle=sx * ang, **kw))           # hand
        leg, end, dirn, wend = _limb([(0.36, 4.1), (0.38, 3.4), (0.33, 2.6), (0.3, 2.05), (0.31, 1.45),
                                      (0.27, 0.6), (0.26, 0.25)],
                                     [0.8, 0.72, 0.55, 0.42, 0.5, 0.28, 0.22])
        ax.add_patch(Polygon(leg * [sx, 1], **kw))                                                # leg
        ax.add_patch(Circ((sx * end[0], end[1]), wend / 2, **kw))                                 # ankle cap
        ax.add_patch(Ellipse((sx * 0.33, 0.13), 0.36, 0.26, **kw))                                # foot
    ax.set_xlim(-2.7, 1.9)
    ax.set_ylim(-1.5, 8.2)
    ax.set_aspect("equal")
    ax.axis("off")


def main():
    g = pd.read_csv(ROOT / "tables/1a_dotplot.csv")
    # min-max within each cell group (column), on log CP10k; anchors from >= 2-donor dots
    lg = np.log10(g.cp10k)
    anc = g[g.donors >= 2].assign(lg=np.log10(g.cp10k)).groupby("grp").lg.agg(["min", "max"])
    g["lr"] = ((lg - g.grp.map(anc["min"])) / (g.grp.map(anc["max"]) - g.grp.map(anc["min"]))).clip(0, 1)
    tissues, regs = [], []
    for reg, ts, _ in REGIONS:
        for t in ts:
            if (g.tissue == t).any():
                tissues.append(t)
                regs.append(reg)
    n = len(tissues)
    # extra vertical gap between regions
    import os as _os
    gap = float(_os.environ.get("FIG1A_GAP", 0.6))      # extra rows between regions
    ypos, y = [], 0.0
    for i in range(n):
        if i and regs[i] != regs[i - 1]:
            y += gap
        ypos.append(y)
        y += 1.0
    ypos = np.array(ypos)
    tpos = dict(zip(tissues, ypos))

    figh = float(_os.environ.get("FIG1A_H", 6.0))       # compact-layout test override
    fig = plt.figure(figsize=(7.2, figh))
    top, bot = 0.85, 0.12
    ax_p = fig.add_axes([0.0, bot - 0.02, 0.29, top - bot + 0.04])
    ax_d = fig.add_axes([0.52, bot, 0.45, top - bot])   # fills the width; wider gap to the figure
    pictogram(ax_p)

    norm = matplotlib.colors.Normalize(0, 1)
    size = lambda det: 6 + 140 * det   # noqa: E731  (detection fraction -> marker area)
    for j, grp in enumerate(GROUPS):
        q = g[(g.grp == grp) & g.tissue.isin(tissues)]
        yy = q.tissue.map(tpos)
        multi = q.donors >= 2
        ax_d.scatter(np.full(multi.sum(), j), yy[multi], s=size(q.det[multi]), c=q.lr[multi], cmap=REDS,
                     norm=norm, edgecolor=P.SURF, lw=0.4, zorder=3)
        ax_d.scatter(np.full((~multi).sum(), j), yy[~multi], s=size(q.det[~multi]), facecolor="none",
                     edgecolor=REDS(norm(q.lr[~multi])), lw=0.9, zorder=3)
    ax_d.set_xlim(-0.6, len(GROUPS) - 0.4)
    ax_d.set_ylim(ypos[-1] + 0.7, -0.7)
    ax_d.set_xticks(range(len(GROUPS)))
    ax_d.set_xticklabels([x.lower() for x in GROUPS], rotation=40, ha="left")
    ax_d.xaxis.tick_top()
    ax_d.tick_params(axis="x", length=0, pad=2)
    ax_d.set_yticks(ypos)
    ax_d.set_yticklabels([t.replace("_", " ") for t in tissues])
    for tl, t in zip(ax_d.get_yticklabels(), tissues):
        if t in HFS:
            tl.set_fontweight("bold")
    ax_d.tick_params(axis="y", length=0, labelsize=6.3)
    for sp in ax_d.spines.values():
        sp.set_visible(False)
    for j in range(len(GROUPS)):
        ax_d.axvline(j, color=P.GRID, lw=0.5, zorder=0)

    # whole-body bracket under the feet (rotated), for tissues distributed through the body
    BY, BX = -0.25, 1.0
    ax_p.plot([-BX, BX], [BY, BY], color=P.INK2, lw=0.9)
    for xx in (-BX, BX):
        ax_p.plot([xx, xx], [BY, BY + 0.18], color=P.INK2, lw=0.9)
    ax_p.text(-BX - 0.12, BY - 0.05, "throughout\nthe body", fontsize=6, ha="right", va="center", color=P.INK)

    # magnifiers + brackets + leader lines. Brackets sit a fixed physical distance left of
    # the dot plot (clear of the tissue labels), so widening the plot does not move them.
    from matplotlib.lines import Line2D
    from matplotlib.transforms import ScaledTranslation, blended_transform_factory
    BRACKET_IN = 1.07
    xb_tr = blended_transform_factory(ax_d.transAxes + ScaledTranslation(-BRACKET_IN, 0, fig.dpi_scale_trans),
                                      ax_d.transData)
    lab_tr = blended_transform_factory(ax_d.transAxes + ScaledTranslation(-BRACKET_IN + 0.105, 0,
                                                                          fig.dpi_scale_trans), ax_d.transData)
    tick_tr = blended_transform_factory(ax_d.transAxes + ScaledTranslation(-BRACKET_IN + 0.03, 0,
                                                                           fig.dpi_scale_trans), ax_d.transData)
    to_fig = fig.transFigure.inverted()
    mids, brackets = {}, []
    for reg, _, mag in REGIONS:
        idx = [i for i, rr in enumerate(regs) if rr == reg]
        if not idx:
            continue
        y0, y1 = ypos[idx[0]] - 0.45, ypos[idx[-1]] + 0.45
        ym = (y0 + y1) / 2
        mids[reg] = ym
        fig.add_artist(Line2D([0, 0], [y0, y1], transform=xb_tr, color=P.INK2, lw=0.8))
        brackets.append((y0, y1))
        # region name set vertically between the bracket and the tissue labels
        label = "Blood &\nimmune" if reg == "Blood & immune" else reg   # longer than its 3-row bracket
        fig.text(0, ym, label, transform=lab_tr, fontsize=5.6, ha="center", va="center", rotation=90,
                 color=P.INK, linespacing=0.95)
        if mag is None:
            continue
        cx, cy, r = mag
        ax_p.add_patch(Circle((cx, cy), r, fc="white", alpha=0.35, ec="none", zorder=4))
        ax_p.add_patch(Circle((cx, cy), r, fill=False, ec=P.INK, lw=1.1, zorder=5))
        fig.add_artist(ConnectionPatch(xyA=(cx + r, cy), coordsA=ax_p.transData, xyB=(0, ym), coordsB=xb_tr,
                                       color=P.INK2, lw=0.6, zorder=6))

    # bracket end ticks, drawn in figure coordinates once the layout is final
    fig.canvas.draw()
    for y0, y1 in brackets:
        for yy in (y0, y1):
            a_, b_ = to_fig.transform(xb_tr.transform((0, yy))), to_fig.transform(tick_tr.transform((0, yy)))
            fig.add_artist(Line2D([a_[0], b_[0]], [a_[1], a_[1]], transform=fig.transFigure, color=P.INK2, lw=0.8))
    # distributed tissues: right-angle connectors from the bracket under the feet. The stem
    # runs down to the blood & immune bracket's level, then straight across to it; a vertical
    # from that line rises to the body-wide bracket's level and runs across to it.
    stem_top = to_fig.transform(ax_p.transData.transform((0, BY)))
    blood = to_fig.transform(xb_tr.transform((0, mids["Blood & immune"])))
    body = to_fig.transform(xb_tr.transform((0, mids["Body-wide"])))
    xj = blood[0] - 0.035   # junction, just left of the brackets
    seg = lambda xs, ys: fig.add_artist(Line2D(xs, ys, transform=fig.transFigure, color=P.INK2, lw=0.9))  # noqa: E731
    seg([stem_top[0], stem_top[0]], [stem_top[1], blood[1]])          # stem down to the blood level
    seg([stem_top[0], blood[0]], [blood[1], blood[1]])                 # across to blood & immune
    seg([xj, xj], [blood[1], body[1]])                                 # up to the body-wide level
    seg([xj, body[0]], [body[1], body[1]])                             # across to body-wide

    # legends: colour + size
    cax = fig.add_axes([0.45, 0.065, 0.16, 0.012])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=REDS), cax=cax, orientation="horizontal")
    cb.set_ticks([0, 1])
    cb.set_ticklabels(["lowest", "highest"])
    cb.ax.tick_params(labelsize=5.8, length=2)
    cb.outline.set_visible(False)
    cb.set_label("ANTXR2 across tissues, scaled within each cell group\n(log CP10k; Tabula Sapiens 10x 3′ v3, donor-equal weight)",
                 fontsize=6.2)
    lx = 0.72
    legend_parts = []
    for det in (0.1, 0.3, 0.6):
        legend_parts.append(fig.add_artist(plt.Line2D([lx], [0.06], marker="o", ms=np.sqrt(size(det)),
                                                      color=P.NEUTRAL, ls="", transform=fig.transFigure)))
        legend_parts.append(fig.text(lx + 0.018, 0.06, f"{det:.0%}", fontsize=5.8, va="center", color=P.INK2))
        lx += 0.065
    legend_parts.append(fig.text(0.72, 0.038, "cells with ANTXR2 detected\n(hollow: one donor)", fontsize=6.2,
                                 color=P.INK, va="top"))

    # centre the two legends, as a group, on the figure
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    boxes = [cax.get_tightbbox(rend), cax.xaxis.label.get_window_extent(rend)] + [
        a.get_window_extent(rend) for a in legend_parts
                                         if not isinstance(a, plt.Line2D)]   # marker extents are unreliable
    x0 = min(inv.transform(b.p0)[0] for b in boxes)
    x1 = max(inv.transform(b.p1)[0] for b in boxes)
    dx = 0.5 - (x0 + x1) / 2
    pos = cax.get_position()
    cax.set_position([pos.x0 + dx, pos.y0, pos.width, pos.height])
    for a in legend_parts:
        if isinstance(a, plt.Line2D):
            a.set_xdata([a.get_xdata()[0] + dx])
        else:
            a.set_x(a.get_position()[0] + dx)

    fig.text(0.01, 0.985, "a", fontsize=10, fontweight="bold", va="top")
    out = Path(__import__("os").environ.get("FIG1_PANELS", ROOT / "panels")) / "fig1a_dots.png"
    P.save(fig, out, dpi=250, crop_vertical=True)
    print(f"-> {out}")


if __name__ == "__main__":
    main()
