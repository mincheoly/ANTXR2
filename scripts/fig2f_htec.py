"""Figure 2e (was 2f / 3e): airway epithelium in vitro. In HTEC ciliated cells, ANTXR2's
coupling to interferon programs rises to the top of the cell's programs under
type I (and lambda) IFN, not under IFN-gamma (notes/evidence/epithelium.md, other organs).

GSE274751 (2 donors), ciliated cells, one strip per condition (control,
IFN-alpha, -beta, -gamma, -lambda; time points pooled within donor strata).
Value = ANTXR2's percentile among its 200 matched genes, for every active
non-TF program (activity SD >= 0.2; program_htec_ifn.py couple ->
htec_ifn/coupling_ciliated.csv). Box + strip (user 2026-11-30): violet box over
the 5 non-TF IFN programs per condition, their points filled = matched-gene
excess q < 0.05 (BH within condition, as computed by the script), hollow
otherwise; every other active program a grey point behind, for the cell's own
spread. The IFN programs' median rank among all programs per condition goes in
the caption (and 2f_htec.csv).
Counting mode: exon-only, kept by decision (user 2026-11-29; every claim is
within HTEC against length-matched genes).
No in-panel title (captions: story/fig2_captions.md).

    python scripts/fig2f_htec.py -> /data/antxr2/fig2/panels/fig2e_htec.{svg,png}
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import fig2b_landscape as F      # house style
import palette as PAL

warnings.filterwarnings("ignore")
SRC = Path("/data/antxr2/program_coexpr/output/htec_ifn/coupling_ciliated.csv")
FIG = Path("/data/antxr2/fig2")
IFN5 = ["hallmark:INTERFERON_ALPHA_RESPONSE", "hallmark:INTERFERON_GAMMA_RESPONSE", "cytosig:IFN1",
        "cytosig:IFNG", "progeny:JAK-STAT"]
COND = [("control", "control"), ("alpha", "IFN-α"), ("beta", "IFN-β"), ("gamma", "IFN-γ"), ("lambda", "IFN-λ")]
# each condition wears its stimulus colour, as in Figure 3d (same HTEC experiment; palette.py)
COND_COL = {"control": PAL.REF, "alpha": PAL.IFN_I, "beta": PAL.IFN_I, "gamma": PAL.IFN_II, "lambda": PAL.IFN_III}
SD_MIN = 0.2
Q = 0.05


def main():
    c = pd.read_csv(SRC)
    c = c[~c.unit.str.startswith("collectri:") & (c.activity_sd >= SD_MIN)].copy()
    c["rank_pct"] = c.groupby("stim").pct.rank(ascending=False, method="average")
    ifn = c[c.unit.isin(IFN5)]
    ifn[["stim", "unit", "rho", "pct", "excess", "excess_q", "rank_pct"]].to_csv(FIG / "tables/2f_htec.csv",
                                                                                 index=False)
    print(ifn.pivot_table(index="unit", columns="stim", values="excess_q").round(3).to_string())

    fig, ax = plt.subplots(figsize=(2.7, 2.5))
    fig.subplots_adjust(left=0.2, right=0.98, bottom=0.12, top=0.8)
    draw_box(ax, c)
    png = FIG / "panels/fig2e_htec.png"
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    print(f"wrote {png}")


def draw_box(ax, c):
    rng = np.random.default_rng(3)
    for j, (st, lab) in enumerate(COND):
        d = c[c.stim == st]
        oth, hit = d[~d.unit.isin(IFN5)], d[d.unit.isin(IFN5)]
        ax.scatter(j + rng.uniform(-0.32, 0.32, len(oth)), oth.pct, s=3, color=PAL.BACKGROUND, lw=0, zorder=1)
        col = COND_COL[st]
        F.box(ax, j, hit.pct.values, col, width=0.42, whis=(0, 100))
        xj = j + np.linspace(-0.17, 0.17, len(hit))
        sig = (hit.excess_q < Q).values
        ax.scatter(xj[sig], hit.pct[sig], s=13, color=col, edgecolor=F.SURF, lw=0.5, zorder=4)
        ax.scatter(xj[~sig], hit.pct[~sig], s=13, facecolor=F.SURF, edgecolor=col, lw=0.7, zorder=4)
    ax.axhline(50, color=F.GRID, lw=0.5, zorder=0)
    ax.set_xticks(range(len(COND)))
    ax.set_xticklabels([lab for _, lab in COND], fontsize=6)
    ax.set_xlim(-0.6, len(COND) - 0.4)
    ax.set_ylim(0, 101)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.tick_params(labelsize=5.8)
    ax.set_ylabel("ANTXR2 percentile\namong matched genes", fontsize=6.2)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.tick_params(axis="x", length=0)
    h = [plt.Line2D([], [], marker="o", ls="", ms=4, mfc=F.INK2, mec=F.SURF),
         plt.Line2D([], [], marker="o", ls="", ms=4, mfc=F.SURF, mec=F.INK2),
         plt.Line2D([], [], marker="o", ls="", ms=2.5, mfc=PAL.BACKGROUND, mec="none")]
    ax.legend(h, [f"IFN program, q < {Q:.2f}", "IFN program, n.s.", "other programs"], loc="lower left",
              bbox_to_anchor=(-0.02, 1.02), ncol=2, fontsize=5.4, handletextpad=0.2, columnspacing=0.8,
              borderaxespad=0, frameon=False)


if __name__ == "__main__":
    main()
