"""Figure 1a (redesign, user 2026-11-23): where ANTXR2 is expressed in the body.

Left: anatomical schematic (female figure of the user-supplied
/data/antxr2/fig1/assets/body_schematic.png) with magnifier circles on 7 body regions. Right: heatmap, rows = tissue x cell
group (Tabula Sapiens 10x 3' v3, ordered head to toe and grouped by region),
columns = donors split by sex, plus the donor-equal-weight mean. Leader lines
link each magnifier to its block of rows. Values are uncorrected CP10k from one
platform (intron-inclusive): compare tissues within a cell group; the counting-
mode correction is introduced later in the figure.

Rows need >= 2 donors with >= 20 cells. Cell-group icons are cropped from the
same schematic.

    -> /data/antxr2/fig1/panels/fig1a_body.png
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, LogNorm
from matplotlib.patches import Circle, ConnectionPatch, Rectangle
from PIL import Image

import fig1_panels as P

warnings.filterwarnings("ignore")
ROOT = Path("/data/antxr2/fig1")
IMG = ROOT / "assets/body_schematic.png"
SEQ = LinearSegmentedColormap.from_list("blue", ["#cde2fb", "#86b6ef", "#3987e5", "#256abf", "#104281", "#0d366b"])
MISSING = "#f0efec"
GROUPS = ["Epithelial", "Stromal", "Endothelial", "Myeloid", "Lymphoid", "Neural"]
GCOL = {"Epithelial": "#1baf7a", "Stromal": "#e87ba4", "Endothelial": "#eda100", "Myeloid": "#eb6834",
        "Lymphoid": "#6250d6", "Neural": "#008300"}
# icon crops (x0, y0, x1, y1) in schematic pixels
ICONS = {"Neural": (520, 30, 665, 185), "Stromal": (500, 215, 665, 285), "Epithelial": (540, 320, 625, 425),
         "Myeloid": (520, 475, 640, 585), "Lymphoid": (540, 625, 630, 715)}
# region -> (tissues head to toe, magnifier centre x, y, radius in schematic pixels)
REGIONS = [
    ("Head & neck", ["Eye", "Ear", "Tongue", "Salivary_Gland", "Thymus", "Trachea"], (372, 130, 38)),
    ("Thorax", ["Lung", "Heart", "Mammary"], (372, 240, 33)),
    ("Upper abdomen", ["Liver", "Stomach", "Pancreas", "Spleen", "Kidney"], (372, 300, 22)),
    ("Gut", ["Small_Intestine", "Large_Intestine"], (372, 350, 22)),
    ("Pelvis", ["Bladder", "Prostate", "Uterus", "Ovary"], (372, 400, 22)),
    ("Body-wide", ["Skin", "Fat", "Muscle", "Vasculature"], (413, 480, 26)),
    ("Blood & immune", ["Blood", "Bone_Marrow", "Lymph_Node"], (410, 605, 22)),
]
HFS = {"Skin", "Small_Intestine", "Large_Intestine", "Tongue"}   # a priori HFS-involved (tongue: oral, nearest to gingiva)
MIN_DONORS = 2


def on_surface(path):
    """RGBA schematic composited onto the page colour (transparent areas otherwise render white)."""
    im = Image.open(path).convert("RGBA")
    bg = Image.new("RGBA", im.size, P.SURF)
    out = np.asarray(Image.alpha_composite(bg, im).convert("RGB")).copy()
    # the schematic also carries opaque near-white background: map it to the page colour
    white = out.min(-1) > 240
    out[white] = np.array(matplotlib.colors.to_rgb(P.SURF)) * 255
    return out


def matrix():
    d = pd.read_csv(ROOT / "tables/1a_body_heatmap_long.csv")
    sex = pd.read_csv(ROOT / "tables/ts_donor_sex.csv", index_col=0).sex
    keep = d.groupby(["tissue", "grp"]).donor.transform("nunique") >= MIN_DONORS
    d = d[keep]
    rows = []
    for reg, tissues, _ in REGIONS:
        for t in tissues:
            for g in GROUPS:
                if ((d.tissue == t) & (d.grp == g)).any():
                    rows.append((reg, t, g))
    m = d.pivot_table(index=["tissue", "grp"], columns="donor", values="cp10k")
    m = m.reindex(pd.MultiIndex.from_tuples([(t, g) for _, t, g in rows]))
    order = {s: sorted([c for c in m.columns if sex.get(c) == s], key=lambda c: -m[c].notna().sum())
             for s in ("male", "female")}
    return m, rows, order


def main():
    m, rows, order = matrix()
    nrow = len(rows)
    fig = plt.figure(figsize=(7.2, 7.4))
    # geometry (figure fractions)
    top, bot = 0.93, 0.15
    X0 = 0.44   # left edge of the heatmap block
    ax_img = fig.add_axes([0.0, bot - 0.03, 0.30, top - bot + 0.07])
    ax_grp = fig.add_axes([X0 - 0.018, bot, 0.012, top - bot])
    hm_w = 0.30
    nm, nf = len(order["male"]), len(order["female"])
    ax_m = fig.add_axes([X0, bot, hm_w * nm / (nm + nf), top - bot])
    ax_f = fig.add_axes([X0 + hm_w * nm / (nm + nf) + 0.006, bot, hm_w * nf / (nm + nf), top - bot])
    ax_mean = fig.add_axes([X0 + hm_w + 0.016, bot, 0.02, top - bot])

    # body schematic, bodies only
    im = on_surface(IMG)
    ax_img.imshow(im[:, 250:500], extent=(250, 500, 764, 0))
    ax_img.set_xlim(250, 500)
    ax_img.set_ylim(764, 0)
    ax_img.axis("off")

    norm = LogNorm(0.03, 5)
    cmap = SEQ.copy()
    cmap.set_bad(MISSING)
    for ax, s in ((ax_m, "male"), (ax_f, "female")):
        ax.imshow(np.ma.masked_invalid(m[order[s]].values), aspect="auto", cmap=cmap, norm=norm,
                  interpolation="nearest")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f"{s} donors ({len(order[s])})", fontsize=6.5, color=P.INK2, pad=3)
        for sp in ax.spines.values():
            sp.set_visible(False)
    mean = m.mean(1).values[:, None]   # donor-equal weight
    ax_mean.imshow(mean, aspect="auto", cmap=cmap, norm=norm, interpolation="nearest")
    ax_mean.set_xticks([])
    ax_mean.set_yticks([])
    ax_mean.set_title("mean", fontsize=6.5, color=P.INK2, pad=3)
    for sp in ax_mean.spines.values():
        sp.set_visible(False)

    # cell-group strip
    gi = np.array([[GROUPS.index(g)] for _, _, g in rows])
    ax_grp.imshow(gi, aspect="auto", cmap=ListedColormap([GCOL[g] for g in GROUPS]), vmin=-0.5,
                  vmax=len(GROUPS) - 0.5, interpolation="nearest")
    ax_grp.axis("off")

    # tissue separators + labels (right), region brackets (left) + magnifiers
    tissues = [t for _, t, _ in rows]
    regs = [r for r, _, _ in rows]
    edges = [i for i in range(1, nrow) if tissues[i] != tissues[i - 1]]
    for ax in (ax_m, ax_f, ax_mean, ax_grp):
        for e in edges:
            ax.axhline(e - 0.5, color=P.SURF, lw=1.2 if regs[e] == regs[e - 1] else 2.6)
    x_lab = X0 + hm_w + 0.045
    to_fig = lambda y: fig.transFigure.inverted().transform(ax_m.transData.transform((0, y)))[1]  # noqa: E731
    starts = [0] + edges
    ends = edges + [nrow]
    for s, e in zip(starts, ends):
        t = tissues[s]
        fig.text(x_lab, to_fig((s + e - 1) / 2), t.replace("_", " "), fontsize=5.8, va="center",
                 color=P.INK, fontweight="bold" if t in HFS else "normal")
    for reg, tl, (cx, cy, r) in REGIONS:
        idx = [i for i, rr in enumerate(regs) if rr == reg]
        if not idx:
            continue
        y0, y1 = idx[0] - 0.4, idx[-1] + 0.4
        xb = -1.6
        ax_grp.plot([xb, xb], [y0, y1], color=P.INK2, lw=0.8, clip_on=False)
        for yy in (y0, y1):
            ax_grp.plot([xb, xb + 0.6], [yy, yy], color=P.INK2, lw=0.8, clip_on=False)
        ax_img.add_patch(Circle((cx, cy), r, fill=False, ec=P.INK, lw=1.1, zorder=5))
        ax_img.add_patch(Circle((cx, cy), r, fill=True, fc="white", alpha=0.18, lw=0, zorder=4))
        con = ConnectionPatch(xyA=(cx + r, cy), coordsA=ax_img.transData, xyB=(xb, (y0 + y1) / 2),
                              coordsB=ax_grp.transData, color=P.INK2, lw=0.6, zorder=6)
        fig.add_artist(con)
        ax_img.text(cx - r - 5, cy, reg, fontsize=5.8, ha="right", va="center", color=P.INK, zorder=7,
                    bbox=dict(boxstyle="round,pad=0.15", fc=P.SURF, ec="none", alpha=0.85))

    # colour bar + group key with icons
    cax = fig.add_axes([X0, 0.095, hm_w, 0.012])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=SEQ), cax=cax, orientation="horizontal")
    cb.set_ticks([0.03, 0.1, 0.3, 1, 3])
    cb.set_ticklabels(["0.03", "0.1", "0.3", "1", "3"])
    cb.ax.tick_params(labelsize=6, length=2)
    cb.outline.set_visible(False)
    cb.set_label("ANTXR2, CP10k (Tabula Sapiens 10x 3′ v3, uncorrected)", fontsize=6.3)
    fig.patches.append(Rectangle((X0 + hm_w + 0.02, 0.095), 0.012, 0.012, transform=fig.transFigure,
                                 fc=MISSING, ec=P.NEUTRAL, lw=0.4))
    fig.text(X0 + hm_w + 0.036, 0.101, "not sampled", fontsize=6, va="center", color=P.INK2)
    icons = on_surface(IMG)
    kx = 0.03
    for g in GROUPS:
        if g in ICONS:
            x0, y0, x1, y1 = ICONS[g]
            ia = fig.add_axes([kx, 0.008, 0.036, 0.04])
            ia.imshow(icons[y0:y1, x0:x1])
            ia.axis("off")
        fig.patches.append(Rectangle((kx + 0.039, 0.021), 0.01, 0.014, transform=fig.transFigure, fc=GCOL[g], lw=0))
        fig.text(kx + 0.053, 0.028, g.lower(), fontsize=6.2, va="center", color=P.INK)
        kx += 0.16
    fig.text(0.03, 0.06, "Cell group (row colour strip):", fontsize=6.3, color=P.INK2)
    fig.text(0.02, 0.975, "a", fontsize=10, fontweight="bold", va="top")
    fig.text(0.06, 0.975, "ANTXR2 is detected in every sampled tissue and cell group", fontsize=7.5, va="top")
    out = ROOT / "panels/fig1a_body.png"
    P.save(fig, out, dpi=250)
    print(f"-> {out}  ({nrow} rows, {nm}+{nf} donors)")


if __name__ == "__main__":
    main()
