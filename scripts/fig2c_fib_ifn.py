"""Figure 2c: how strongly ANTXR2 couples to interferon in gut fibroblasts, in
both registers, in every state (notes/evidence/fibroblasts.md, "Level in IBDverse fibroblasts").

IBDverse ileum, pooled fibroblasts, healthy / CD uninflamed / CD inflamed
(landscape_ref/coupling.csv, PC1 scheme). Active non-TF programs only (activity
SD >= 0.2; CollecTRI regulons excluded, as in 2b).
  left   raw register: ANTXR2's rho with each of the 5 non-TF IFN programs
         (violet) against its 200 span-matched genes (grey: mean +- 1 SD of the
         matched genes' rho), one column per state, shared x axis.
  right  matched-gene register: ANTXR2's percentile among its matched genes for
         every active program, one strip per state; the 5 IFN programs violet.
         Printed: their median rank among all programs by percentile.
No in-panel title (captions: story/fig2_captions.md).

    python scripts/fig2c_fib_ifn.py -> /data/antxr2/fig2/panels/fig2c_fib_ifn.{svg,png}
                                       /data/antxr2/fig2/tables/2c_fib_ifn.csv
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import fig2_state_changes as S
import fig2b_landscape as F      # house style
from fig2_fib_scatter import IFN_COL, NEUTRAL

warnings.filterwarnings("ignore")
SRC = Path("/data/antxr2/program_coexpr/output/landscape_ref/coupling.csv")
FIG = Path("/data/antxr2/fig2")
POP = "fibroblast (pooled)"
STATES = ["normal", "cd_uninflamed", "cd_inflamed"]
STATE_LAB = {"normal": "Healthy", "cd_uninflamed": "CD uninflamed", "cd_inflamed": "CD inflamed"}
IFN5 = ["hallmark:INTERFERON_ALPHA_RESPONSE", "hallmark:INTERFERON_GAMMA_RESPONSE", "cytosig:IFN1",
        "cytosig:IFNG", "progeny:JAK-STAT"]
SD_MIN = 0.2


def load():
    L = pd.read_csv(SRC)
    L = L[(L.population == POP) & (L.scheme == "pc1") & L.state.isin(STATES)
          & ~L.unit.str.startswith("collectri:") & (L.activity_sd >= SD_MIN)].copy()
    L["rank_pct"] = L.groupby("state").pct.rank(ascending=False, method="average")
    L["rank_rho"] = L.groupby("state").rho.rank(ascending=False, method="average")
    L["n_active"] = L.groupby("state").unit.transform("size")
    # coupling.csv keeps the anchors' mean / SD on the beta scale (rho x activity spread);
    # divide by the activity spread to put them on ANTXR2's rho scale
    L["anchor_rho_mean"] = L.anchor_mean / L.activity_sd
    L["anchor_rho_sd"] = L.anchor_sd / L.activity_sd
    return L


def main():
    L = load()
    ifn = L[L.unit.isin(IFN5)]
    tab = ifn[["state", "unit", "rho", "anchor_rho_mean", "anchor_rho_sd", "pct", "rank_rho", "rank_pct",
               "n_active"]]
    tab.to_csv(FIG / "tables/2c_fib_ifn.csv", index=False)
    summ = ifn.groupby("state").agg(rho_lo=("rho", "min"), rho_hi=("rho", "max"),
                                    anchor_med=("anchor_rho_mean", "median"),
                                    med_rank_pct=("rank_pct", "median"), med_rank_rho=("rank_rho", "median"),
                                    best_rank_rho=("rank_rho", "min"), n=("n_active", "first"))
    print(summ.round(3).to_string())

    fig = plt.figure(figsize=(7.0, 2.35))
    gl = fig.add_gridspec(1, 3, left=0.17, right=0.60, bottom=0.2, top=0.8, wspace=0.12)
    axr = fig.add_axes([0.69, 0.2, 0.29, 0.6])
    order = IFN5[::-1]
    for j, st in enumerate(STATES):
        ax = fig.add_subplot(gl[0, j])
        d = ifn[ifn.state == st].set_index("unit").reindex(order)
        y = np.arange(len(order))
        ax.hlines(y, d.anchor_rho_mean - d.anchor_rho_sd, d.anchor_rho_mean + d.anchor_rho_sd, color=NEUTRAL, lw=2.2,
                  zorder=2)
        ax.plot(d.anchor_rho_mean, y, "|", color=F.INK2, ms=5, mew=0.8, zorder=3)
        ax.scatter(d.rho, y, s=22, color=IFN_COL, edgecolor=F.SURF, lw=0.6, zorder=4)
        ax.axvline(0, color=F.GRID, lw=0.6, zorder=0)
        ax.set_xlim(-0.2, 0.5)
        ax.set_xticks([0, 0.2, 0.4])
        ax.set_ylim(-0.6, len(order) - 0.4)
        ax.set_yticks(y)
        ax.set_yticklabels([S.display_name(u) for u in order] if j == 0 else [])
        ax.tick_params(axis="y", length=0)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.text(0.5, 1.03, STATE_LAB[st], transform=ax.transAxes, ha="center", va="bottom", fontsize=6.3)
        if j == 1:
            ax.set_xlabel("correlation with the program (ρ)", fontsize=6.3)
    h = [plt.Line2D([], [], marker="o", ls="", ms=4.5, mfc=IFN_COL, mec=F.SURF),
         plt.Line2D([], [], color=NEUTRAL, lw=2.2)]
    fig.legend(h, ["ANTXR2", "200 matched genes\n(mean ± SD)"], loc="upper left", bbox_to_anchor=(0.035, 0.99),
               ncol=1, fontsize=5.8, handlelength=1.4, labelspacing=0.5)

    rng = np.random.default_rng(3)
    for j, st in enumerate(STATES):
        d = L[L.state == st]
        oth, hit = d[~d.unit.isin(IFN5)], d[d.unit.isin(IFN5)]
        axr.scatter(j + rng.uniform(-0.22, 0.22, len(oth)), oth.pct, s=5, color=NEUTRAL, lw=0, alpha=0.75, zorder=2)
        axr.scatter(j + rng.uniform(-0.12, 0.12, len(hit)), hit.pct, s=20, color=IFN_COL, edgecolor=F.SURF, lw=0.6,
                    zorder=4)
        axr.text(j, 104, f"median rank\n{hit.rank_pct.median():g} of {len(d)}", ha="center", va="bottom",
                 fontsize=5.6, color=F.INK2)
    axr.axhline(50, color=F.GRID, lw=0.6, zorder=0)
    axr.set_xticks(range(3))
    axr.set_xticklabels([STATE_LAB[s].replace("CD ", "CD\n") for s in STATES], fontsize=6.3)
    axr.set_xlim(-0.55, 2.55)
    axr.set_ylim(0, 100)
    axr.set_yticks([0, 25, 50, 75, 100])
    axr.set_ylabel("ANTXR2 percentile\namong matched genes", fontsize=6.3)
    for s in ("top", "right"):
        axr.spines[s].set_visible(False)
    axr.tick_params(axis="x", length=0)
    png = FIG / "panels/fig2c_fib_ifn.png"
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    print(f"wrote {png}")


if __name__ == "__main__":
    main()
