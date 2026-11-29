"""Supplementary Figure S1: counting-mode calibration.

a  Same reads, two counting modes (gingiva 3' v3 fibroblasts): per-gene shift
   in library share when intronic reads are counted, against genomic span.
b  ANTXR2's shift by cell group and library (the factors used in Figure 1).
c  Do the factors explain the cross-atlas difference? Tabula Sapiens vs GCA
   3' v3 fibroblasts: observed log2 share ratio vs predicted (gingiva factor).
d  Span trend of the cross-atlas ratio before and after subtracting the
   predicted shift, for each chemistry-matched comparison.

Inputs: /data/antxr2/realign/factors/{factors.parquet, groups.csv},
        /data/antxr2/realign/validate/{genes.parquet, comparison.csv}
    -> /data/antxr2/fig1/panels/figS1_calibration.png
"""
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import fig1_panels as P
from program_config import gene_spans

warnings.filterwarnings("ignore")
F = P.Path("/data/antxr2/realign")
SAMPLE_LABEL = {"WTDAtest7770719": "sigmoid A (3′ v2)", "WTDAtest7770716": "sigmoid B (3′ v2)",
                "GSM5005046": "gingiva (3′ v3)"}
GROUP_ORDER = ["Fibroblast", "Endothelial", "Myeloid", "Epithelial"]
LIB_COL = {"WTDAtest7770719": "#86b6ef", "WTDAtest7770716": "#2a78d6", "GSM5005046": "#eb6834"}
MARK = {"ANTXR2": P.INK, "ANTXR1": "#1baf7a", "COL6A1": "#eda100", "ACTB": P.INK2}


def panel_a(ax):
    f = pd.read_parquet(F / "factors/factors.parquet")
    d = f[(f["sample"] == "GSM5005046") & (f.group == "Fibroblast")].drop_duplicates("gene").set_index("gene")
    span = np.log10(gene_spans())
    span = span[~span.index.duplicated()]
    d = d[d.index.isin(span.index)]
    x = span[d.index].values / 1  # log10 bp
    ax.scatter(10 ** x / 1e3, d.lf_share, s=2, color=P.NEUTRAL, alpha=0.35, lw=0, rasterized=True)
    for g, c in MARK.items():
        if g in d.index:
            ax.scatter(10 ** span[g] / 1e3, d.lf_share[g], s=26, color=c, zorder=4, edgecolor=P.SURF, lw=0.6)
            off = {"ACTB": (4, -10), "COL6A1": (-30, 6)}.get(g, (4, 4))
            ax.annotate(g, (10 ** span[g] / 1e3, d.lf_share[g]), xytext=off, textcoords="offset points",
                        fontsize=6, color=P.INK2)
    r = spearmanr(x, d.lf_share)[0]
    ax.set_xscale("log")
    ax.axhline(0, color=P.INK2, lw=0.6)
    ax.set_ylim(-1, 5)
    ax.set_xlabel("Genomic span (kb)")
    ax.set_ylabel("log2 share, intron-inclusive / exon-only")
    ax.set_title(f"Same reads, two counting modes\n(gingival fibroblasts; {len(d):,} genes, ρ = {r:.2f})", loc="left")
    P.grid(ax, "y")


def panel_b(ax):
    f = pd.read_parquet(F / "factors/factors.parquet")
    a = f[(f.gene == "ANTXR2") & f.group.isin(GROUP_ORDER)]
    for j, g in enumerate(GROUP_ORDER):
        q = a[a.group == g]
        for k, (_, r) in enumerate(q.iterrows()):
            ax.scatter(r.lf_share, j + (k - (len(q) - 1) / 2) * 0.18, s=30, color=LIB_COL[r["sample"]],
                       edgecolor=P.SURF, lw=0.6, zorder=3)
    for s, c in LIB_COL.items():
        ax.scatter([], [], s=30, color=c, label=SAMPLE_LABEL[s])
    ax.set_yticks(range(len(GROUP_ORDER)))
    ax.set_yticklabels(GROUP_ORDER)
    ax.invert_yaxis()
    ax.axvline(0, color=P.INK2, lw=0.6)
    ax.set_xlim(0, 2.4)
    ax.set_xlabel("ANTXR2 log2 share shift")
    ax.set_title("ANTXR2's shift depends on cell type", loc="left")
    ax.legend(loc="upper right", handletextpad=0.2, borderaxespad=0.2)
    P.grid(ax)


def panel_c(ax):
    g = pd.read_parquet(F / "validate/genes.parquet")
    d = g[(g.factor_source == "3' v3 gingiva") & (g.group == "Fibroblast") & (g.atlas == "tabula_sapiens")
          & (g.gca_chemistry == "10x 3' v3")]
    ax.scatter(d.predicted, d.observed, s=2, color=P.NEUTRAL, alpha=0.35, lw=0, rasterized=True)
    lim = [-1.5, 3.5]
    ax.plot(lim, lim, color=P.INK2, lw=0.7, ls=(0, (3, 2)))
    slope, icpt = np.polyfit(d.predicted, d.observed, 1)
    xs = np.array(lim)
    ax.plot(xs, icpt + slope * xs, color="#2a78d6", lw=1.2)
    for gname, c in MARK.items():
        q = d[d.gene == gname]
        if len(q):
            ax.scatter(q.predicted, q.observed, s=26, color=c, zorder=4, edgecolor=P.SURF, lw=0.6)
            ax.annotate(gname, (q.predicted.iloc[0], q.observed.iloc[0]), xytext=(4, -9), textcoords="offset points",
                        fontsize=6, color=P.INK2)
    r = spearmanr(d.predicted, d.observed)[0]
    ax.set_xlim(lim)
    ax.set_ylim(-3, 5)
    ax.set_xlabel("Predicted shift (gingiva factor)")
    ax.set_ylabel("Observed log2 share, TS / GCA")
    ax.set_title(f"Factors predict TS / GCA ratios\n(fibroblasts, 3′ v3; ρ = {r:.2f}, slope {slope:.2f})",
                 loc="left")
    ax.text(0.97, 0.04, "dashed: y = x", transform=ax.transAxes, ha="right", fontsize=6, color=P.INK2)
    P.grid(ax, "y")


def panel_d(ax):
    t = pd.read_csv(F / "validate/comparison.csv")
    t = t[t.gca_chemistry == "10x 3' v3"]
    t = t[((t.group == "Fibroblast") & (t.factor_source == "3' v3 gingiva"))
          | ((t.group == "GutEpithelial") & (t.factor_source == "3' v2 sigmoid"))]
    lab = {"tabula_sapiens": "Tabula Sapiens", "ibdverse": "IBDverse"}
    grp = {"Fibroblast": "fibroblasts", "GutEpithelial": "gut epithelium"}
    t = t.assign(name=[f"{lab[a]}, {grp[g]}" for a, g in zip(t.atlas, t.group)]).reset_index(drop=True)
    y = np.arange(len(t))
    ax.hlines(y, t.rho_span_resid, t.rho_span_obs, color=P.GRID, lw=1.8, zorder=2)
    ax.scatter(t.rho_span_obs, y, s=30, facecolor=P.SURF, edgecolor=P.INK, lw=0.9, zorder=3, label="observed")
    ax.scatter(t.rho_span_resid, y, s=30, color=P.INK, zorder=4, lw=0, label="after correction")
    for i, r in t.iterrows():
        ax.text(0.68, i, f"ANTXR2 left over\n{r.antxr2_resid:+.2f} ({r.antxr2_resid_pct:.0f}th pct)", fontsize=5.6,
                color=P.INK2, va="center")
    ax.set_yticks(y)
    ax.set_yticklabels(t.name)
    ax.invert_yaxis()
    ax.axvline(0, color=P.INK2, lw=0.6)
    ax.set_xlim(-0.2, 1.1)
    ax.set_xlabel("Spearman ρ, cross-atlas log ratio vs genomic span")
    ax.set_title("Correction removes most of the length trend\n(vs GCA 3′ v3)", loc="left")
    ax.legend(loc="upper left", bbox_to_anchor=(0, -0.28), ncol=2, handletextpad=0.2)
    P.grid(ax)


def main():
    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.62, left=0.1, right=0.95, top=0.92, bottom=0.12)
    axs = [fig.add_subplot(gs[i, j]) for i in range(2) for j in range(2)]
    for ax, fn, L in zip(axs, (panel_a, panel_b, panel_c, panel_d), "abcd"):
        fn(ax)
        P.letter(ax, L)
    P.place_letters(fig)
    out = P.OUT / "figS1_calibration.png"
    P.save(fig, out)
    print(f"-> {out}")


if __name__ == "__main__":
    main()
