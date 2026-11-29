"""Every gene's correlation with three Wnt sets in three crypt populations
(healthy ileum), from bracq_tests.py genes. Grey: all genes above the floor;
violet outline: ANTXR2's 200 span-matched anchors; black line: ANTXR2.
Right column: correlation with Bracq's set against genomic span, among genes
in the anchors' expression range (binned median, 10-90% band); ANTXR2 and
anchors marked.
    python bracq_genes_plot.py -> /data/antxr2/bracq/panels/genes_wnt.{svg,png}"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import fig2b_landscape as F
from fig1_panels import save
from program_config import gene_spans

T = pd.read_csv("/data/antxr2/bracq/genes_wnt.csv")
ACCENT, GREY = "#6250d6", "#b8b7b1"
POPS = [("Enterocyte stem OLFM4lo LGR5hi", "stem LGR5hi"), ("Enterocyte stem MKI67", "stem MKI67"),
        ("Enterocyte progenitor crypt OLFM4hi", "prog crypt OLFM4hi")]
PROGS = [("bracq:WNT_output", "Bracq Wnt output"), ("hallmark:WNT_BETA_CATENIN_SIGNALING", "Hallmark Wnt/β-catenin"),
         ("progeny:WNT", "PROGENy WNT")]
STATE = "normal"
bins = np.linspace(-0.4, 0.8, 49)
fig, axs = plt.subplots(3, 4, figsize=(7.4, 5.0), gridspec_kw=dict(width_ratios=[1, 1, 1, 1.15]))
fig.subplots_adjust(left=0.07, right=0.99, bottom=0.14, top=0.95, wspace=0.42, hspace=0.42)
SPAN = np.log10(gene_spans())
for i, (pop, pname) in enumerate(POPS):
    for j, (u, uname) in enumerate(PROGS):
        ax = axs[i, j]
        d = T[(T.population == pop) & (T.state == STATE) & (T.program == u)]
        r, an = d.rho.dropna(), d[d.anchor].rho.dropna()
        x = d[d.gene == "ANTXR2"].rho.iloc[0]
        ax.hist(r.clip(-0.4, 0.8), bins=bins, density=True, color=GREY, lw=0)
        ax.hist(an.clip(-0.4, 0.8), bins=bins[::2], density=True, histtype="step", color=ACCENT, lw=1.0)
        ax.axvline(0, color=F.INK2, lw=0.4, ls=":")
        ax.axvline(x, color=F.INK, lw=1.1)
        ax.text(0.0, 1.0, f"ANTXR2 {x:+.2f}: {(r < x).mean() * 100:.0f}th of all,"
                          f" {(an < x).mean() * 100:.0f}th of matched\nall-gene median {r.median():+.2f}",
                transform=ax.transAxes, ha="left", va="bottom", fontsize=5.0, color=F.INK2)
        ax.set_yticks([])
        ax.set_xlim(-0.4, 0.8)
        ax.tick_params(labelsize=5.8)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        if j == 0:
            ax.set_ylabel(pname, fontsize=6.6)
        if i == 2:
            ax.set_xlabel(f"correlation with\n{uname}", fontsize=6.2)
    # gene-length dependence, Bracq set, among genes in the anchors' expression range
    ax = axs[i, 3]
    d = T[(T.population == pop) & (T.state == STATE) & (T.program == PROGS[0][0])].dropna(subset=["rho"]).copy()
    a = d[d.anchor]
    d["span"] = d.gene.map(SPAN)
    d = d[(d.raw_mean >= a.raw_mean.min()) & (d.raw_mean <= a.raw_mean.max()) & d.span.notna()]
    eb = np.quantile(d.span, np.linspace(0, 1, 16))
    k = np.clip(np.digitize(d.span, eb[1:-1]), 0, 14)
    g = d.groupby(k).rho
    mid = d.span.groupby(k).median()
    ax.fill_between(mid, g.quantile(0.1), g.quantile(0.9), color=GREY, alpha=0.6, lw=0)
    ax.plot(mid, g.median(), color=F.INK2, lw=1)
    ax.scatter(a.gene.map(SPAN), a.rho, s=3, color=ACCENT, lw=0, alpha=0.7)
    z = d[d.gene == "ANTXR2"]
    ax.scatter(z.span, z.rho, s=22, color=F.INK, marker="D", lw=0, zorder=5)
    ax.axhline(0, color=F.INK2, lw=0.4, ls=":")
    ax.set_ylim(-0.3, 0.6)
    ax.set_xlim(2.5, 6.3)
    ax.tick_params(labelsize=5.8)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.set_ylabel("correlation with Bracq set", fontsize=5.8, labelpad=1)
    if i == 2:
        ax.set_xlabel("log10 gene span (bp), genes at\nANTXR2-like expression", fontsize=6.2)

h = [plt.Rectangle((0, 0), 1, 1, color=GREY), plt.Line2D([], [], color=ACCENT, lw=1),
     plt.Line2D([], [], color=F.INK, lw=1.1)]
fig.legend(h, ["all genes ≥ floor", "200 matched genes (same length, expression)", "ANTXR2"], fontsize=5.6, loc="lower left", ncol=3,
           handlelength=1.2, bbox_to_anchor=(0.07, 0.0), frameon=False)
save(fig, "/data/antxr2/bracq/panels/genes_wnt.png", dpi=220)
