"""Figure 2f: airway epithelium in vitro. In HTEC ciliated cells, ANTXR2's
coupling to interferon programs rises to the top of the cell's programs under
type I (and lambda) IFN, not under IFN-gamma (story 3.3).

GSE274751 (2 donors), ciliated cells, one strip per condition (control,
IFN-alpha, -beta, -gamma, -lambda; time points pooled within donor strata).
Value = ANTXR2's percentile among its 200 matched genes, for every active
non-TF program (activity SD >= 0.2; program_htec_ifn.py couple ->
htec_ifn/coupling_ciliated.csv). The 5 non-TF IFN programs violet: filled =
matched-gene excess q < 0.05 (BH within condition, as computed by the script),
hollow otherwise. Printed: the IFN programs' median rank among all programs
in that condition. Same layout as 2c (right), so gut fibroblasts and airway
cells read on one scale.
Counting mode: exon-only, kept by decision (user 2026-11-29; every claim is
within HTEC against length-matched genes).
No in-panel title (captions: story/fig2_captions.md).

    python scripts/fig2f_htec.py -> /data/antxr2/fig2/panels/fig2f_htec.{svg,png}
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import fig2b_landscape as F      # house style
from fig2_fib_scatter import ACCENT, NEUTRAL

warnings.filterwarnings("ignore")
SRC = Path("/data/antxr2/program_coexpr/output/htec_ifn/coupling_ciliated.csv")
FIG = Path("/data/antxr2/fig2")
IFN5 = ["hallmark:INTERFERON_ALPHA_RESPONSE", "hallmark:INTERFERON_GAMMA_RESPONSE", "cytosig:IFN1",
        "cytosig:IFNG", "progeny:JAK-STAT"]
COND = [("control", "control"), ("alpha", "IFN-α"), ("beta", "IFN-β"), ("gamma", "IFN-γ"), ("lambda", "IFN-λ")]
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

    for name, size, adj in (("fig2f_htec", (3.4, 2.35), dict(left=0.2, right=0.97, bottom=0.14, top=0.8)),
                            ("fig3_htec", (7.0, 2.1), dict(left=0.1, right=0.99, bottom=0.14, top=0.78))):
        fig, ax = plt.subplots(figsize=size)
        fig.subplots_adjust(**adj)
        rng = np.random.default_rng(3)
        for j, (st, lab) in enumerate(COND):
            d = c[c.stim == st]
            oth, hit = d[~d.unit.isin(IFN5)], d[d.unit.isin(IFN5)]
            ax.scatter(j + rng.uniform(-0.22, 0.22, len(oth)), oth.pct, s=5, color=NEUTRAL, lw=0, alpha=0.75, zorder=2)
            xj = j + np.linspace(-0.2, 0.2, len(hit))
            sig = (hit.excess_q < Q).values
            ax.scatter(xj[sig], hit.pct[sig], s=20, color=ACCENT, edgecolor=F.SURF, lw=0.3, zorder=4)
            ax.scatter(xj[~sig], hit.pct[~sig], s=20, facecolor=F.SURF, edgecolor=ACCENT, lw=0.8, zorder=4)
            ax.text(j, 104, f"median rank\n{hit.rank_pct.median():g} of {len(d)}", ha="center", va="bottom",
                    fontsize=5.4, color=F.INK2)
        ax.axhline(50, color=F.GRID, lw=0.6, zorder=0)
        ax.set_xticks(range(len(COND)))
        ax.set_xticklabels([lab for _, lab in COND], fontsize=6.3)
        ax.set_xlim(-0.55, len(COND) - 0.45)
        ax.set_ylim(0, 100)
        ax.set_yticks([0, 25, 50, 75, 100])
        ax.set_ylabel("ANTXR2 percentile\namong matched genes", fontsize=6.3)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.tick_params(axis="x", length=0)
        h = [plt.Line2D([], [], marker="o", ls="", ms=4.5, mfc=ACCENT, mec=F.SURF),
             plt.Line2D([], [], marker="o", ls="", ms=4.5, mfc=F.SURF, mec=ACCENT),
             plt.Line2D([], [], marker="o", ls="", ms=3, mfc=NEUTRAL, mec="none")]
        fig.legend(h, [f"IFN program, q < {Q:.2f}", "IFN program, n.s.", "other programs"], loc="upper left",
                   bbox_to_anchor=(0.0 if name == "fig2f_htec" else 0.035, 1.0), ncol=3, fontsize=5.4, handletextpad=0.2, columnspacing=0.8)
        png = FIG / f"panels/{name}.png"
        fig.savefig(png.with_suffix(".svg"))
        fig.savefig(png, dpi=300)
        print(f"wrote {png}")


if __name__ == "__main__":
    main()
