"""Figure 1c + 1d, one 7.2-in row (user 2026-11-23).

1c  The gut dataset the co-expression analyses use: IBDverse, all 1.85 M cells on
    its published UMAP, coloured by cell category. In-scope groups (stem,
    enterocyte, colonocyte, secretory, mesenchymal, myeloid) take categorical slots
    1-6 in fixed order; T/ILC, B and plasma (lymphocytes, not analysed) are grey
    context. Random draw order, rasterised points, labels at group medians.
1d  ANTXR2 along the crypt-to-surface axis, two sub-panels: small intestine
    (ileum) and large intestine (rectum). No pooling into compartments and no
    connecting line (user 2026-11-23): every author population of the
    absorptive / colonocyte lineage with >= 4,000 cells gets its own box, under
    its own author label. Ordering rule, stated so it is not a judgement call:
    stem first (highest LGR5), then the proliferative populations by MKI67+
    fraction descending, then the post-mitotic ones by maturation marker (FABP6
    then APOA4 in ileum; KRT20 / CEACAM5 in rectum). BEST4 cells are left out of
    both -- a separate lineage, not a step on this axis.
    One box per population x state over donor values (pooled CP10k per donor,
    >= 20 cells): box = IQR, line = median, whiskers = 5th-95th centile. States
    are an ordinal grey ramp. Rectum in IBDverse is healthy donors only, so it
    carries one box per population.

No in-panel titles (captions: story/fig1_captions.md); the sub-panel
tissue labels are category labels, not titles.
    -> /data/antxr2/fig1/panels/fig1cd.{svg,png}
       tables/1d_crypt_villus.csv (per population, both tissues)
"""
import warnings
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Rectangle

import palette as PAL
import fig1_panels as P

warnings.filterwarnings("ignore")
ROOT = Path("/data/antxr2/fig1")
H5AD = "/data/antxr2/raw/ibdverse/ibdverse.h5ad"
CAT = "author_cell_type_category"
GROUPS = [("Stem", "#2a78d6"), ("Enterocyte", "#eb6834"), ("Colonocyte", "#1baf7a"), ("Secretory", "#eda100"),
          ("Mesenchymal", "#e87ba4"), ("Myeloid", "#008300")]
LYMPHOID = {"T/ILC", "B", "Plasma"}
CONTEXT = "#cfcdc6"

# (author_cell_type, label on the axis) in crypt -> surface order; labels drop the
# redundant "Enterocyte " / "Colonocyte " prefix, full names in the caption.
POPS = {
    "ileum": [("Enterocyte stem OLFM4lo LGR5hi", "stem OLFM4lo LGR5hi"),
              ("Enterocyte stem MKI67", "stem MKI67"),
              ("Enterocyte progenitor OLFM4int MKI67", "prog OLFM4int MKI67"),
              ("Enterocyte progenitor crypt OLFM4hi", "prog crypt OLFM4hi"),
              ("Enterocyte progenitor/precursor crypt OLFM4hi", "prog/prec crypt OLFM4hi"),
              ("Enterocyte progenitor/precursor crypt OLFM4lo", "prog/prec crypt OLFM4lo"),
              ("Enterocyte top villus", "top villus")],
    "rectum": [("Colonocyte stem LGR5lo", "stem LGR5lo"),
               ("Colonocyte progenitor OLFM4hi MKI67hi", "prog OLFM4hi MKI67hi"),
               ("Colonocyte progenitor OLFM4lo MKI67lo", "prog OLFM4lo MKI67lo"),
               ("Colonocyte progenitor OLFM4lo", "prog OLFM4lo"),
               ("Colonocyte RBFOX1", "RBFOX1"),
               ("Colonocyte CEACAM7lo KRT20lo IFI27lo", "CEACAM7lo KRT20lo"),
               ("Colonocyte CEACAM7hi KRT20hi IFI27hi", "CEACAM7hi KRT20hi")],
}
TISSUE_LABEL = {"ileum": "small intestine (ileum)", "rectum": "large intestine (rectum)"}
STATES = [("Healthy", PAL.STATE["normal"]), ("CD uninflamed", PAL.STATE["cd_uninflamed"]),
          ("CD inflamed", PAL.STATE["cd_inflamed"])]   # the paper-wide state ramp (palette.py)
MIN_CELLS = 20
rng = np.random.default_rng(0)


def panel_c(ax, lax):
    with h5py.File(H5AD, "r") as f:
        um = f["obsm/X_umap"][:]
    lab = pd.read_parquet(ROOT / "cells/ibdverse.parquet", columns=[CAT])[CAT].astype(str).values
    grp = np.where(np.isin(lab, list(LYMPHOID)), "Lymphoid", lab)
    colours = dict(GROUPS, Lymphoid=CONTEXT)
    order = rng.permutation(len(grp))
    lym = grp[order] == "Lymphoid"
    for m in (lym, ~lym):   # grey context first, in-scope cells on top
        o = order[m]
        ax.scatter(um[o, 0], um[o, 1], s=0.03, c=[colours[g] for g in grp[o]], lw=0, rasterized=True)
    for g, _ in GROUPS:
        sel = grp == g
        ax.text(np.median(um[sel, 0]), np.median(um[sel, 1]), g, fontsize=5.8, ha="center", va="center",
                color=P.INK, bbox=dict(boxstyle="round,pad=0.1", fc=P.SURF, ec="none", alpha=0.8))
    for g in LYMPHOID:
        sel = lab == g
        ax.text(np.median(um[sel, 0]), np.median(um[sel, 1]), g, fontsize=5.8, ha="center", va="center",
                color=P.INK2, bbox=dict(boxstyle="round,pad=0.1", fc=P.SURF, ec="none", alpha=0.8))
    ax.set_aspect("equal", adjustable="datalim")
    ax.axis("off")
    counts = pd.Series(grp).value_counts()
    h = [Line2D([], [], marker="o", ls="", ms=5, color=c) for _, c in GROUPS] + \
        [Line2D([], [], marker="o", ls="", ms=5, color=CONTEXT)]
    lbl = [f"{g} ({counts[g] / 1e3:,.0f}k)" for g, _ in GROUPS] + \
          [f"T, B, plasma ({counts['Lymphoid'] / 1e3:,.0f}k), not analysed"]
    lax.axis("off")
    lax.legend(h, lbl, loc="upper left", ncol=2, fontsize=5.8, frameon=False, handletextpad=0.3,
               columnspacing=0.8, labelspacing=0.45, borderaxespad=0)


def donor_values():
    """Per-donor ANTXR2 CP10k in each author population, per tissue and state."""
    want = {p: ti for ti, v in POPS.items() for p, _ in v}
    c = pd.read_parquet(ROOT / "cells/ibdverse.parquet",
                        columns=["author_cell_type", "tissue", "disease", "author_inflammation_status",
                                 "donor_id", "ANTXR2", "total"]).astype(
        {"author_cell_type": str, "tissue": str, "disease": str,
         "author_inflammation_status": str, "donor_id": str})
    c = c[c.author_cell_type.isin(want) & (c.tissue == c.author_cell_type.map(want))]
    c["state"] = np.where(c.disease == "normal", "Healthy",
                          np.where(c.author_inflammation_status == "inflamed", "CD inflamed", "CD uninflamed"))
    d = (c.groupby(["tissue", "state", "author_cell_type", "donor_id"])
          .agg(n=("total", "size"), a=("ANTXR2", "sum"), t=("total", "sum")).reset_index())
    d = d[d.n >= MIN_CELLS]
    d["cp10k"] = d.a / d.t * 1e4
    summ = (d.groupby(["tissue", "state", "author_cell_type"])
             .agg(n_donors=("donor_id", "size"), cells=("n", "sum"), mean=("cp10k", "mean"),
                  median=("cp10k", "median"), q25=("cp10k", lambda v: v.quantile(.25)),
                  q75=("cp10k", lambda v: v.quantile(.75))).reset_index())
    rank = {p: i for ti, v in POPS.items() for i, (p, _) in enumerate(v)}
    summ["x"] = summ.author_cell_type.map(rank)
    summ = summ.sort_values(["tissue", "state", "x"])
    summ.to_csv(ROOT / "tables/1d_crypt_villus.csv", index=False)
    return d, summ


def tint(hexcol, f=0.78):
    r, g, b = (int(hexcol[i:i + 2], 16) for i in (1, 3, 5))
    return tuple(((1 - f) * v + f * 255) / 255 for v in (r, g, b))


def panel_d(ax, d, tissue, ymax, first):
    pops = POPS[tissue]
    sub = d[d.tissue == tissue]
    states = [(s, c) for s, c in STATES if (sub.state == s).any()]
    n = len(states)
    w = 0.82 / n
    for j, (s, col) in enumerate(states):
        pos, data = [], []
        for i, (p, _) in enumerate(pops):
            v = sub[(sub.state == s) & (sub.author_cell_type == p)].cp10k.values
            if len(v) >= 3:
                pos.append(i + (j - (n - 1) / 2) * w)
                data.append(v)
        bp = ax.boxplot(data, positions=pos, widths=w * 0.86, patch_artist=True, showfliers=False,
                        whis=(5, 95), manage_ticks=False, zorder=3)
        for b in bp["boxes"]:
            b.set(facecolor=tint(col), edgecolor=col, lw=0.5)
        for part in ("whiskers", "caps"):
            for ln in bp[part]:
                ln.set(color=col, lw=0.5)
        for m in bp["medians"]:
            m.set(color=col, lw=1.0)
    if first:   # state legend sits inside the sub-panel that has the states (user 2026-11-23)
        hl = [Rectangle((0, 0), 1, 1, facecolor=tint(c), edgecolor=c, lw=0.6) for _, c in states]
        ax.legend(hl, [st for st, _ in states], loc="upper left", fontsize=5.6, frameon=False,
                  handletextpad=0.4, handlelength=1.1, labelspacing=0.35, borderaxespad=0.3)
    ax.set_xticks(range(len(pops)))
    ax.set_xticklabels([lb for _, lb in pops], fontsize=5.2, rotation=45, ha="right", rotation_mode="anchor")
    ax.tick_params(axis="x", length=0, pad=2)
    ax.tick_params(axis="y", labelsize=5.8)
    ax.set_ylim(0, ymax)
    ax.set_xlim(-0.6, len(pops) - 0.4)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    P.grid(ax, "y")
    if first:
        ax.set_ylabel("ANTXR2, CP10k per donor", fontsize=6.4)
    else:
        ax.tick_params(axis="y", labelleft=False)
        ax.text(0.98, 0.98, "healthy only", transform=ax.transAxes, fontsize=5.6, color=P.INK2,
                ha="right", va="top")
    ax.text(0.5, -0.50, TISSUE_LABEL[tissue], transform=ax.transAxes, fontsize=6.2, color=P.INK2,
            ha="center", va="center")
    ax.text(0.0, -0.60, "crypt", transform=ax.transAxes, fontsize=5.6, color=P.INK2, ha="left", va="center")
    ax.text(1.0, -0.60, "surface", transform=ax.transAxes, fontsize=5.6, color=P.INK2, ha="right", va="center")
    ax.add_artist(FancyArrowPatch((0.21, -0.60), (0.77, -0.60), transform=ax.transAxes, arrowstyle="-|>",
                                  mutation_scale=7, color=P.INK2, lw=0.7, clip_on=False))


def main():
    d, summ = donor_values()
    ymax = d.groupby(["tissue", "state", "author_cell_type"]).cp10k.quantile(0.95).max() * 1.08
    import os as _os
    figh = float(_os.environ.get("FIG1CD_H", 4.0))      # compact-layout test override
    fig = plt.figure(figsize=(7.2, figh))
    ax_c = fig.add_axes([0.0, 0.30, 0.34, 0.66])
    lax = fig.add_axes([0.0, 0.04, 0.40, 0.24])
    ax_i = fig.add_axes([0.47, 0.46, 0.27, 0.49])
    ax_r = fig.add_axes([0.78, 0.46, 0.21, 0.49])
    panel_c(ax_c, lax)
    panel_d(ax_i, d, "ileum", ymax, first=True)
    panel_d(ax_r, d, "rectum", ymax, first=False)
    fig.text(0.01, 0.985, "c", fontsize=10, fontweight="bold", va="top")
    fig.text(0.42, 0.985, "d", fontsize=10, fontweight="bold", va="top")
    out = Path(__import__("os").environ.get("FIG1_PANELS", ROOT / "panels")) / "fig1cd.png"
    P.save(fig, out, dpi=300, crop_vertical=True)
    print(summ.round(3).to_string(index=False))
    print(f"-> {out}")


if __name__ == "__main__":
    main()
