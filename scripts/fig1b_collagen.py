"""Figure 1b (user 2026-11-23): fibroblast ANTXR2 and its substrate ratio, one slot
per organ. The panel's claim is only that the atlas data are consistent with known
HFS biology (user: "not arguing for collagen biology"); no other collagen is shown.

Organs on the x axis, sorted by COL6/ANTXR2. Rows: ANTXR2 CP10k (receptor alone
does not single out HFS tissues: skin ranks 15/18 in Tabula Sapiens, gingiva 6/6
in GCA); COL6A1+A2+A3 / ANTXR2 (both HFS tissues on top). Ratio = per-donor pooled
UMI ratio. Each organ pools its datasets:
value = mean of the dataset means (geometric for the ratio), so a dataset with
many donors does not dominate; 95% interval from resampling donors within each
dataset. Linear axes (donor points dropped to save space); no median line (user), fold labels = organ / median organ. Accent = HFS involvement fixed a priori (skin,
gingiva / oral mucosa, intestine). Under the axis, a source matrix shows which
datasets contribute to each organ (filled = intron-counted, hollow = exon-only,
converted).

Everything is on the intron-inclusive scale (Tabula Sapiens, IBDverse). GCA
small-intestine fibroblasts and the one re-aligned gingiva library (GSM5005046)
use their own re-aligned, intron-inclusive counts (fig1_realigned_cells.py;
2026-11-29). The rest of GCA (not re-aligned) and the dermal atlas are converted
donor by donor with the factors measured on the same reads, matched to the
donor's chemistry (median over the re-aligned fibroblast libraries; ANTXR2 from
46 3' v2, 3 3' v3, 15 5'; fig1_tables.factor_table).

    python fig1b_collagen.py            -> the panel
    python fig1b_collagen.py --within   -> D4 within-atlas ranks, tables/1b_within_atlas.csv

    -> /data/antxr2/fig1/panels/fig1b_collagen.{svg,png}
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import palette as PAL
import fig1_panels as P
import fig1_tables as T

warnings.filterwarnings("ignore")
ROOT = Path("/data/antxr2/fig1")
ACCENT, OTHER = PAL.HFS, PAL.REF     # HFS-involved: emphasis by ink; other organs: reference grey (palette.py)
COL6 = ["COL6A1", "COL6A2", "COL6A3"]
ROWS = [("antxr2", False, "ANTXR2, CP10k"), ("ratio", True, "COL6 / ANTXR2")]
ATLAS = {"tabula_sapiens": "Tabula Sapiens", "ibdverse": "IBDverse", "gca_healthy": "Gut Cell Atlas",
         "skin_fibroblast": "Dermal atlas"}
ORGAN = {"IBDverse ileum": "Small intestine", "IBDverse rectum": "Large intestine", "Skin (dermal atlas)": "Skin",
         "Oral mucosa": "Gingiva / oral", "Muscle": "Skeletal muscle"}
SOURCES = ["tabula_sapiens", "ibdverse", "gca_healthy", "skin_fibroblast"]
HFS = {"Skin", "Gingiva / oral", "Small intestine", "Large intestine"}
MIN_DONORS = 2
rng = np.random.default_rng(0)


def donor_values():
    d = pd.read_csv(ROOT / "tables/1bc_fibroblasts_donors.csv")
    f = T.factor_table("Fibroblast", ["ANTXR2"] + COL6)
    print("fibroblast factors by chemistry (exon -> intron-inclusive, log2):\n", f.round(2).to_string())
    exon = (d.cls == "exon").values
    chem = d.assay.map(T.chem_of).values
    up = lambda g: np.where(exon, 2 ** f[g].reindex(chem).values, 1.0)   # noqa: E731
    d["antxr2"] = d.cp10k_ANTXR2 * up("ANTXR2")
    d["col6"] = sum(d[f"cp10k_{g}"] * up(g) for g in COL6)
    d["ratio"] = sum(d[f"sum_{g}"] * up(g) for g in COL6) / (d.sum_ANTXR2 * up("ANTXR2"))
    d["converted"] = exon
    return d.replace([np.inf, -np.inf], np.nan)


def summarise(d):
    """One row per organ: mean over datasets of the donor-equal dataset means; 95%
    interval from resampling donors within each dataset (2,000 draws)."""
    d = d.assign(organ=d.group.map(lambda g: ORGAN.get(g, g)))
    keep = d.groupby(["organ", "atlas"]).donor.transform("size") >= MIN_DONORS
    d = d[keep]
    rows = []
    for organ, q in d.groupby("organ"):
        parts = {a: g for a, g in q.groupby("atlas")}
        r = dict(organ=organ, sources=list(parts), converted={a: bool(g.converted.mean() > 0.5) for a, g in parts.items()},
                 hfs=organ in HFS, n=len(q))
        for col, geo, _ in ROWS:
            vals = {a: (np.log(g[col][g[col] > 0].values) if geo else g[col].dropna().values) for a, g in parts.items()}
            est = np.mean([v.mean() for v in vals.values()])
            boot = np.array([np.mean([rng.choice(v, len(v)).mean() for v in vals.values()]) for _ in range(2000)])
            lo, hi = np.quantile(boot, [0.025, 0.975])
            if geo:
                est, lo, hi = np.exp(est), np.exp(lo), np.exp(hi)
            r.update({col: est, col + "_lo": lo, col + "_hi": hi})
        rows.append(r)
    return pd.DataFrame(rows).sort_values("ratio", ascending=False).reset_index(drop=True), d


def main():
    d = donor_values()
    t, d = summarise(d)
    t.drop(columns=["converted"]).to_csv(ROOT / "tables/1b_collagen.csv", index=False)
    n = len(t)
    x = np.arange(n)
    import os as _os
    # Layout in INCHES (the original 7.2x4.9 figure, reproduced exactly by default).
    # FIG1B_ROW shrinks the two plot rows for the compact-layout test; the label band,
    # source matrix and gaps are text-sized and stay put, so the figure height follows.
    LABEL_IN, SRC_IN, GAP1, GAP2, TOP_IN = 1.2005, 0.5145, 0.1715, 0.2205, 0.49
    ROW_IN = float(_os.environ.get("FIG1B_ROW", 1.1515))
    figh = LABEL_IN + SRC_IN + GAP1 + ROW_IN + GAP2 + ROW_IN + TOP_IN
    fig = plt.figure(figsize=(7.2, figh))
    y_s = LABEL_IN
    y_r = y_s + SRC_IN + GAP1
    y_c = y_r + ROW_IN + GAP2
    ax_s = fig.add_axes([0.12, y_s / figh, 0.85, SRC_IN / figh])
    ax_r = fig.add_axes([0.12, y_r / figh, 0.85, ROW_IN / figh])
    ax_c = fig.add_axes([0.12, y_c / figh, 0.85, ROW_IN / figh])
    ax_r.sharex(ax_c); ax_s.sharex(ax_c)
    for ax, (col, _, title) in zip((ax_c, ax_r), ROWS):
        for i, r in t.iterrows():
            c = ACCENT if r.hfs else OTHER
            ax.errorbar(i, r[col], yerr=[[r[col] - r[col + "_lo"]], [r[col + "_hi"] - r[col]]], fmt="none",
                        ecolor=c, elinewidth=1.3, capsize=3, capthick=1.3, zorder=3)
            ax.scatter(i, r[col], s=34, color=c, zorder=4, lw=0)
        ax.set_ylim(0, t[col + "_hi"].max() * 1.08)
        est = t[col]
        med = np.median(est)
        # no median line drawn (user); fold labels are relative to the median organ (caption)
        if col == "ratio":   # fold labels on the substrate ratio only
            for i, r in t.iterrows():
                if r.hfs and est.iloc[i] > 1.8 * med:
                    ax.text(i + 0.3, est.iloc[i], f"{est.iloc[i] / med:.1f}×", fontsize=6.4, color=ACCENT,
                            fontweight="bold", va="center", ha="left")
        ax.set_ylabel(title, fontsize=6.8)
        for sp in ("top", "right", "bottom"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(axis="x", length=0, labelbottom=False)
        P.grid(ax, "y")
        for i in range(n):
            if i % 2 == 0:
                ax.axvspan(i - 0.5, i + 0.5, color=PAL.STRIPE, zorder=0, lw=0)
    ax_c.set_xlim(-0.6, n - 0.4)
    # organ names under the source matrix
    for i, r in t.iterrows():
        ax_s.text(i + 0.15, -0.12, r.organ, transform=ax_s.get_xaxis_transform(), rotation=40, ha="right",
                  va="top", fontsize=6.3, color=P.INK, fontweight="bold" if r.hfs else "normal")
    # source matrix
    for j, src in enumerate(SOURCES):
        ax_s.axhline(j, color=P.GRID, lw=0.5, zorder=0)
        for i, r in t.iterrows():
            if src in r.sources:
                conv = r.converted[src]
                ax_s.scatter(i, j, s=20, zorder=3, lw=1.1, edgecolor=P.INK2, facecolor=P.SURF if conv else P.INK2)
    ax_s.set_yticks(range(len(SOURCES)))
    ax_s.set_yticklabels([ATLAS[s_] for s_ in SOURCES], fontsize=6.2)
    ax_s.set_ylim(len(SOURCES) - 0.5, -0.5)
    ax_s.tick_params(axis="both", length=0, labelbottom=False)
    for sp in ax_s.spines.values():
        sp.set_visible(False)

    from matplotlib.lines import Line2D
    h = [Line2D([], [], marker="o", ls="", ms=5.5, color=ACCENT), Line2D([], [], marker="o", ls="", ms=5.5,
                                                                         color=OTHER),
         Line2D([], [], marker="o", ls="", ms=4.5, mfc=P.INK2, mec=P.INK2),
         Line2D([], [], marker="o", ls="", ms=4.5, mfc=P.SURF, mec=P.INK2, mew=1.1)]
    ax_c.legend(h, ["HFS-involved (a priori)", "other", "source: intron-counted",
                    "source: exon-only, converted"], loc="lower right", ncol=4, fontsize=6.2,
                frameon=False, handletextpad=0.3, columnspacing=0.9, bbox_to_anchor=(1, 1.02))
    fig.text(0.01, 0.985, "b", fontsize=10, fontweight="bold", va="top")
    out = Path(__import__("os").environ.get("FIG1_PANELS", ROOT / "panels")) / "fig1b_collagen.png"
    P.save(fig, out, dpi=250, crop_vertical=True)
    print(t[["organ", "sources", "n", "antxr2", "ratio"]].round(2).to_string(index=False))
    print(f"-> {out}")


def within_atlas():
    """D4: does the gut's middling COL6/ANTXR2 hold inside a single dataset? Per atlas,
    each organ's donor-equal geometric mean ratio (>= MIN_DONORS donors) on the same
    intron-inclusive scale as the panel (GCA small intestine from its re-aligned reads,
    the other GCA organs converted by chemistry-matched factors), as a fold of that
    atlas's median organ, and its rank. -> tables/1b_within_atlas.csv"""
    d = donor_values()
    d = d.assign(organ=d.group.map(lambda g: ORGAN.get(g, g)))
    rows = []
    for atlas, q in d.groupby("atlas"):
        for organ, g in q.groupby("organ"):
            v = g.ratio[g.ratio > 0].dropna()
            if len(v) >= MIN_DONORS:
                rows.append(dict(atlas=atlas, organ=organ, n=len(v), converted_share=g.converted.mean(),
                                 ratio=float(np.exp(np.log(v).mean()))))
    t = pd.DataFrame(rows)
    t["x_median"] = t.ratio / t.groupby("atlas").ratio.transform("median")
    t["rank"] = t.groupby("atlas").ratio.rank(ascending=False).astype(int)
    t["of"] = t.groupby("atlas").organ.transform("size")
    t = t.sort_values(["atlas", "rank"])
    t.to_csv(ROOT / "tables/1b_within_atlas.csv", index=False)
    print(t.round(2).to_string(index=False))


if __name__ == "__main__":
    import sys
    within_atlas() if "--within" in sys.argv else main()
