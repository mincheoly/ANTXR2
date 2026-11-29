"""Random genes x random programs (bracq_tests.py null), healthy ileum.
Top: correlation of 2000 random genes with library programs (PC1 weights),
random 50-gene sets with equal positive weights, and random 50-gene sets with
random signs. Bottom: (a) mean correlation by random-set size; (b) by the target
gene's length (quartiles; random positive 50-gene sets); (c) LGR5hi, what a
random 50-gene score tracks across cells (pooled within donor); (d) ANTXR2's
percentile among its 200 matched genes over every active program.
    python bracq_null_plot.py -> /data/antxr2/bracq/panels/null.{svg,png}"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import fig2b_landscape as F
from fig1_panels import save

ACCENT, GREY = "#6250d6", "#a3a29c"
SEQ = ["#d9d8d4", "#a3a29c", "#6b6a66", "#2b2a28"]
t = pd.read_csv("/data/antxr2/bracq/null_rho.csv").dropna(subset=["rho"])
POPS = [("Enterocyte stem OLFM4lo LGR5hi", "stem LGR5hi"), ("Enterocyte stem MKI67", "stem MKI67"),
        ("Enterocyte progenitor crypt OLFM4hi", "prog crypt OLFM4hi"), ("Enterocyte top villus", "top villus"),
        ("fibroblast (pooled)", "fibroblasts")]
fig = plt.figure(figsize=(7.4, 4.6))
gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.15], hspace=0.55, left=0.13, right=0.97, top=0.93, bottom=0.1)
top = gs[0].subgridspec(1, 5, wspace=0.12)
bins = np.linspace(-0.5, 0.8, 53)
for j, (pop, name) in enumerate(POPS):
    ax = fig.add_subplot(top[j])
    d = t[t.population == pop]
    for kind, col, ls, lw in [("library (PC1)", F.INK, "-", 1.0), ("random +, 50 genes", ACCENT, "-", 1.2),
                              ("random ±, 50 genes", GREY, "--", 1.0)]:
        r = d[d.kind == kind].rho.clip(-0.5, 0.8)
        h, e = np.histogram(r, bins=bins, density=True)
        ax.plot((e[1:] + e[:-1]) / 2, h, color=col, ls=ls, lw=lw)
        ax.plot([r.mean()] * 2, [0, -0.25], color=col, lw=1.6, solid_capstyle="butt")
    ax.axvline(0, color=F.INK2, lw=0.4, ls=":")
    ax.set_yticks([]); ax.set_xlim(-0.5, 0.8); ax.set_ylim(-0.35, None)
    ax.tick_params(labelsize=5.8)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.set_xlabel(f"correlation, {name}", fontsize=6.2)
h = [plt.Line2D([], [], color=F.INK, lw=1), plt.Line2D([], [], color=ACCENT, lw=1.2),
     plt.Line2D([], [], color=GREY, lw=1, ls="--")]
fig.legend(h, ["library programs (PC1 weights)", "random 50-gene sets, all weights +",
               "random 50-gene sets, random signs"], loc="upper left", ncol=3, fontsize=5.8,
           bbox_to_anchor=(0.12, 1.0), frameon=False, handlelength=1.6)
fig.text(0.12, 0.945, "2000 random genes per population; ticks under each curve mark its mean",
         fontsize=5.4, color=F.INK2)
bot = gs[1].subgridspec(1, 5, wspace=0.3, width_ratios=[1, 1, 0.55, 1.0, 1])
names = [n for _, n in POPS]
y = np.arange(len(POPS))[::-1]


def dots(ax, vals, labels, title, ylab=True):
    for k, (v, lab) in enumerate(zip(vals, labels)):
        ax.scatter(v, y, s=14, color=SEQ[k + (4 - len(vals))], zorder=3, lw=0, label=lab)
    ax.hlines(y, np.min(vals, 0), np.max(vals, 0), color=GREY, lw=0.6, zorder=2)
    ax.axvline(0, color=F.INK2, lw=0.4, ls=":")
    ax.set_yticks(y); ax.set_yticklabels(names if ylab else [], fontsize=5.8)
    ax.tick_params(labelsize=5.8)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.set_xlabel(title, fontsize=6.2)
    ax.legend(fontsize=5.0, loc="lower right", handletextpad=0.1, borderaxespad=0, frameon=False)


ax = fig.add_subplot(bot[0])
vals = [[t[(t.population == p) & (t.kind == f"random +, {n} genes")].rho.mean() for p, _ in POPS] for n in (10, 50, 200)]
dots(ax, vals, ["10 genes", "50", "200"], "(a) mean correlation,\nrandom + sets by size")
ax = fig.add_subplot(bot[1])
d = t[t.kind == "random +, 50 genes"].copy()
d["q"] = d.groupby("population").span.transform(lambda s: pd.qcut(np.log10(s), 4, labels=False))
vals = [[d[(d.population == p) & (d.q == q)].rho.mean() for p, _ in POPS] for q in range(4)]
dots(ax, vals, ["shortest ¼", "", "", "longest ¼"], "(b) mean correlation by\ntarget gene length", ylab=False)
ax = fig.add_subplot(bot[3])
feat = {"long-gene share": 0.63, "genes detected": 0.15, "total UMI": 0.04, "ribosomal share": -0.38,
        "mito share": -0.43}   # from the LGR5hi check below; 30 random 50-gene sets, median
yy = np.arange(len(feat))[::-1]
ax.barh(yy, list(feat.values()), color=[ACCENT if v > 0 else GREY for v in feat.values()], height=0.6)
ax.axvline(0, color=F.INK2, lw=0.5)
ax.set_yticks(yy); ax.set_yticklabels(list(feat), fontsize=5.8)
ax.set_xlim(-0.6, 0.8); ax.tick_params(labelsize=5.8)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.set_xlabel("(c) stem LGR5hi: random score\nvs per-cell feature (r)", fontsize=6.2)
ax = fig.add_subplot(bot[4])
L = pd.read_csv("/data/antxr2/program_coexpr/output/landscape_ref/coupling.csv")
L = L[(L.scheme == "pc1") & (L.activity_sd >= 0.2) & (L.state == "normal")]
data = [L[L.population == p].pct.values for p, _ in POPS]
bp = ax.boxplot(data, positions=y, vert=False, widths=0.55, showfliers=False, patch_artist=True,
                medianprops=dict(color=F.INK, lw=1.2), boxprops=dict(facecolor="#e4e3df", lw=0.5),
                whiskerprops=dict(lw=0.5), capprops=dict(lw=0.5))
ax.axvline(50, color=F.INK2, lw=0.5, ls=":")
ax.set_yticks(y); ax.set_yticklabels([])
ax.set_xlim(0, 100); ax.tick_params(labelsize=5.8)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.set_xlabel("(d) ANTXR2 percentile among\nmatched genes, all programs", fontsize=6.2)
save(fig, "/data/antxr2/bracq/panels/null.png", dpi=220)
