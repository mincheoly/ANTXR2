"""Supplementary Figure S1: counting-mode calibration.

Rebuilt 2026-11-29 on the full re-alignment (103 libraries with factors;
notes/evidence/realign_results.md), replacing the 3-library version.
a  Same reads, two counting modes: per-gene shift in library share when
   intronic reads are counted, against genomic span (fibroblasts, median over
   the 55 3' v2 libraries; genes measured in >= 10).
b  ANTXR2's shift per library, fibroblasts vs epithelium, by chemistry (the
   factors Figure 1b uses are these medians).
c  Do the factors explain the cross-atlas difference? Tabula Sapiens vs GCA
   3' v2 fibroblasts: observed log2 share ratio vs predicted (3' v2 factors).
d  Span trend of the cross-atlas ratio before and after subtracting the
   chemistry-matched predicted shift; ANTXR2's residual.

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


def libs():
    lib = pd.read_csv(F / "libraries_inscope.csv").set_index("sampleID").assay
    lib["GSM5005046"] = "10x 3' v3"
    return lib


def panel_a(ax):
    f = pd.read_parquet(F / "factors/factors.parquet")
    lib = libs()
    f = f[(f.group == "Fibroblast") & (f["sample"].map(lib) == "10x 3' v2")]
    n = f.groupby("gene")["sample"].nunique()
    d = f[f.gene.isin(n[n >= 10].index)].groupby("gene").lf_share.median()
    span = np.log10(gene_spans())
    span = span[~span.index.duplicated()]
    d = d[d.index.isin(span.index)]
    x = span[d.index].values
    ax.scatter(10 ** x / 1e3, d.values, s=2, color=P.NEUTRAL, alpha=0.35, lw=0, rasterized=True)
    for g, c in MARK.items():
        if g in d.index:
            ax.scatter(10 ** span[g] / 1e3, d[g], s=26, color=c, zorder=4, edgecolor=P.SURF, lw=0.6)
            off = {"ACTB": (4, -10), "COL6A1": (-30, 6)}.get(g, (4, 4))
            ax.annotate(g, (10 ** span[g] / 1e3, d[g]), xytext=off, textcoords="offset points",
                        fontsize=6, color=P.INK2)
    r = spearmanr(x, d.values)[0]
    ax.set_xscale("log")
    ax.axhline(0, color=P.INK2, lw=0.6)
    ax.set_ylim(-1, 5)
    ax.set_xlabel("Genomic span (kb)")
    ax.set_ylabel("log2 share, intron-inclusive / exon-only")
    ax.text(0.02, 0.97, f"fibroblasts, 55 libraries (3′ v2)\n{len(d):,} genes, ρ = {r:.2f}", transform=ax.transAxes,
            fontsize=6, color=P.INK2, va="top")
    P.grid(ax, "y")


CHEM_STYLE = {"10x 3' v2": (P.INK, "o", "3′ v2"), "10x 3' v3": ("#eb6834", "D", "3′ v3"),
              "5'": (P.NEUTRAL, "o", "5′")}


def panel_b(ax):
    f = pd.read_parquet(F / "factors/factors.parquet")
    lib = libs()
    a = f[(f.gene == "ANTXR2") & f.group.isin(["Fibroblast", "Epithelial"])].copy()
    a["chem"] = [("5'" if "5'" in str(lib.get(s_, "")) else lib.get(s_, "")) for s_ in a["sample"]]
    a = a[a.chem.isin(CHEM_STYLE)]
    rng = np.random.default_rng(0)
    for j, g in enumerate(["Fibroblast", "Epithelial"]):
        for k, (chem, (c, m, lab)) in enumerate(CHEM_STYLE.items()):
            q = a[(a.group == g) & (a.chem == chem)]
            yy = j + (k - 1) * 0.22 + rng.uniform(-0.06, 0.06, len(q))
            ax.scatter(q.lf_share, yy, s=9 if m == "o" else 18, color=c, marker=m, lw=0, alpha=0.8, zorder=3,
                       label=f"{lab}" if j == 0 else None)
            if len(q):
                ax.plot([q.lf_share.median()] * 2, [j + (k - 1) * 0.22 - 0.1, j + (k - 1) * 0.22 + 0.1],
                        color=P.INK, lw=1.4, zorder=4)
                ax.text(3.75, j + (k - 1) * 0.22, f"{q.lf_share.median():+.2f} (n={len(q)})", fontsize=5.4,
                        color=P.INK2, va="center", ha="right")
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["Fibroblasts", "Epithelium"])
    ax.invert_yaxis()
    ax.axvline(0, color=P.INK2, lw=0.6)
    ax.set_xlim(-0.2, 3.8)
    ax.set_xticks([0, 0.5, 1, 1.5, 2, 2.5])
    ax.set_ylim(1.45, -0.45)
    ax.set_xlabel("ANTXR2 log2 share shift, per library")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.12), handletextpad=0.1, borderaxespad=0, fontsize=5.8,
              ncol=3, columnspacing=0.8)
    P.grid(ax)


def panel_c(ax):
    g = pd.read_parquet(F / "validate/genes.parquet")
    d = g[(g.factor_source == "10x 3' v2") & (g.group == "Fibroblast") & (g.atlas == "tabula_sapiens")
          & (g.gca_chemistry == "10x 3' v2")]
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
            ax.annotate(gname, (q.predicted.iloc[0], q.observed.iloc[0]), textcoords="offset points",
                        xytext={"COL6A1": (-34, 4), "ACTB": (4, -10)}.get(gname, (4, -9)),
                        fontsize=6, color=P.INK2)
    r = spearmanr(d.predicted, d.observed)[0]
    ax.set_xlim(lim)
    ax.set_ylim(-3, 5)
    ax.set_xlabel("Predicted shift (3′ v2 factors)")
    ax.set_ylabel("Observed log2 share, TS / GCA 3′ v2")
    ax.text(0.02, 0.97, f"fibroblasts, {len(d):,} genes\nρ = {r:.2f}, slope {slope:.2f}", transform=ax.transAxes,
            fontsize=6, color=P.INK2, va="top")
    ax.text(0.02, 0.83, "dashed: y = x; blue: fit", transform=ax.transAxes, fontsize=6, color=P.INK2, va="top")
    P.grid(ax, "y")


def panel_d(ax):
    t = pd.read_csv(F / "validate/comparison.csv")
    t = t[t.factor_source == t.gca_chemistry]          # chemistry-matched factors only
    lab = {"tabula_sapiens": "TS", "ibdverse": "IBDverse"}
    grp = {"Fibroblast": "fibroblasts", "GutEpithelial": "gut epith."}
    ch = {"10x 3' v2": "3′ v2", "10x 3' v3": "3′ v3*"}
    t = t.assign(name=[f"{lab[a]}, {grp[g]} ({ch[c]})" for a, g, c in zip(t.atlas, t.group, t.gca_chemistry)])
    t = t.sort_values(["gca_chemistry", "group", "atlas"]).reset_index(drop=True)
    y = np.arange(len(t))
    ax.hlines(y, t.rho_span_resid, t.rho_span_obs, color=P.GRID, lw=1.8, zorder=2)
    ax.scatter(t.rho_span_obs, y, s=30, facecolor=P.SURF, edgecolor=P.INK, lw=0.9, zorder=3, label="observed")
    ax.scatter(t.rho_span_resid, y, s=30, color=P.INK, zorder=4, lw=0, label="after correction")
    for i, r in t.iterrows():
        ax.text(0.8, i, f"ANTXR2 {r.antxr2_resid:+.2f}", fontsize=5.6, color=P.INK2, va="center")
    ax.set_yticks(y)
    ax.set_yticklabels(t.name)
    ax.invert_yaxis()
    ax.axvline(0, color=P.INK2, lw=0.6)
    ax.set_xlim(-0.2, 1.1)
    ax.set_xlabel("Spearman ρ, cross-atlas log ratio vs genomic span")
    ax.text(0.0, -0.3, "* 3′ v3 factors from 2 libraries: indicative\nright: ANTXR2 left over after correction (log2)",
            transform=ax.transAxes, fontsize=5.6, color=P.INK2)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, handletextpad=0.2, borderaxespad=0.1)
    P.grid(ax)


def main():
    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.75, left=0.1, right=0.95, top=0.92, bottom=0.12)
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
