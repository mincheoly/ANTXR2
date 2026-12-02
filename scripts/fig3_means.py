"""Figure 3 (stimulation; three-figure plan, user 2026-11-30), in vivo opening:
ANTXR2's level in inflamed gut epithelium. Box + strip (user 2026-11-30; dataviz
skill). Was Figure 3a-b of the four-figure trial (fig2d_epi_mean.py,
fig2e_inflammation.py), redrawn.

  fig3_mean_by_state  one point per donor: ANTXR2 pooled CP10k in the donor's cells
                      of each ileal absorptive-lineage population (>= 20 cells;
                      fig1cd_row.donor_values, the values of the old Figure 1d), IBDverse healthy /
                      CD uninflamed / CD inflamed (pastel one-hue teal ramp, light ->
                      dark; ordinal palette validated). Log2 axis. Printed above each
                      population: inflamed / healthy ratio of donor means, bold when
                      q < 0.05 (donor bootstrap, BH over 7 populations;
                      mean_by_state.py -> 2d_mean_by_state.csv). One donor with no
                      ANTXR2 count is drawn at the axis floor.
  fig3_paired         one point per patient: inflamed vs neighbouring uninflamed
                      biopsy, epithelium, log2 ratio (mean over the patient's
                      populations; a1b_paired.py -> a1b/paired_patients.csv).
                      ANTXR2 violet (the subject), ISG score coral (interferon response: MX1, ISG15,
                      IFIT1, IFIT3, IFI6, IFI44L, STAT1, IRF7). Marker = cohort
                      (Martin 2019 re-aligned reads; Kong 2023, Parikh 2019 released
                      counts; both sides of a pair counted the same way).

    python scripts/fig3_means.py -> /data/antxr2/fig2/panels/fig3_{mean_by_state,paired}.{svg,png}
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

import fig1cd_row as R
import fig2b_landscape as F      # house style, box(), strip()
from fig2_fib_scatter import ACCENT, NEUTRAL

warnings.filterwarnings("ignore")
FIG = Path("/data/antxr2/fig2")
STATES = [("Healthy", "normal", "healthy"), ("CD uninflamed", "cd_uninflamed", "CD uninflamed"),
          ("CD inflamed", "cd_inflamed", "CD inflamed")]
SHORT = {"stem OLFM4lo LGR5hi": "stem\nLGR5hi", "stem MKI67": "stem\nMKI67", "prog OLFM4int MKI67": "prog\nMKI67",
         "prog crypt OLFM4hi": "prog crypt\nOLFM4hi", "prog/prec crypt OLFM4hi": "prog/prec\nOLFM4hi",
         "prog/prec crypt OLFM4lo": "prog/prec\nOLFM4lo", "top villus": "top\nvillus"}
COHORTS = [("Martin2019", "ileum", "Martin 2019, CD ileum", "o"), ("Kong2023", "ileum", "Kong 2023, CD ileum", "s"),
           ("Kong2023", "colon", "Kong 2023, CD colon", "D"), ("Parikh2019", "colon", "Parikh 2019, UC colon", "^")]
FLOOR = 0.125


def spines(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def mean_by_state(ax, d, t):
    rng = np.random.default_rng(5)
    off = (-0.27, 0, 0.27)
    for i, (pop, lab) in enumerate(R.POPS["ileum"]):
        for (st, key, _), o in zip(STATES, off):
            v = np.maximum(d[(d.author_cell_type == pop) & (d.state == st)].cp10k.values, FLOOR)
            col = F.P_STATE[key]
            F.strip(ax, i + o, v, col, half=0.07, s=3, alpha=0.7, rng=rng)
            F.box(ax, i + o, v, col, width=0.22, lw=0.7, wash=F.P_WASH)
        r = t.set_index("population").loc[lab]
        sig = r.q_boot_IvH < 0.05
        ax.text(i, 4.6, f"{2 ** r.log2_IvH:.1f}×", ha="center", va="bottom", fontsize=5.8,
                color=F.INK if sig else F.INK2, fontweight="bold" if sig else "normal")
    ax.text(-0.62, 4.6, "inflamed /\nhealthy:", ha="right", va="bottom", fontsize=5.2, color=F.INK2, linespacing=1.15)
    ax.set_yscale("log", base=2)
    ax.set_ylim(FLOOR * 0.9, 4.5)
    ax.set_yticks([0.125, 0.25, 0.5, 1, 2, 4])
    ax.set_yticklabels(["0.125", "0.25", "0.5", "1", "2", "4"])
    ax.minorticks_off()
    ax.tick_params(axis="y", labelsize=5.8)
    ax.set_ylabel("ANTXR2 per donor (CP10k)", fontsize=6.2)
    ax.set_xticks(range(len(R.POPS["ileum"])))
    ax.set_xticklabels([SHORT[lab] for _, lab in R.POPS["ileum"]], fontsize=5.6, linespacing=1.1)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_xlim(-0.55, len(R.POPS["ileum"]) - 0.45)
    spines(ax)
    h = [plt.Line2D([], [], marker="s", ls="", ms=4.5, mfc=matplotlib.colors.to_rgba(F.P_STATE[k], F.P_WASH),
                    mec=F.P_STATE[k], mew=0.8) for _, k, _ in STATES]
    ax.legend(h, [lab for _, _, lab in STATES], loc="lower right", bbox_to_anchor=(1.0, 1.1), ncol=3, fontsize=5.6,
              handletextpad=0.3, columnspacing=1.0, borderaxespad=0, frameon=False)


def paired(ax, p):
    rng = np.random.default_rng(6)
    for x, col_name, col, lab in ((0, "lfc_antxr2", F.P_ACCENT, "ANTXR2"), (1, "lfc_isg", F.P_T1, "ISG score")):
        v = p[col_name].values
        F.box(ax, x, v, col, width=0.42, lw=0.8, wash=F.P_WASH)
        for study, site, _, mk in COHORTS:
            w = p[(p.study == study) & (p.site == site)][col_name].values
            ax.scatter(x + rng.uniform(-0.13, 0.13, len(w)), w, s=11, marker=mk, color=col, edgecolor=F.SURF,
                       lw=0.4, zorder=4)
        up = int((v > 0).sum())
        pv = wilcoxon(v).pvalue
        ax.text(x, 4.25, f"up in {up} of {len(v)}\n" + ("p < 0.001" if pv < 0.001 else f"p = {pv:.3f}"),
                ha="center", va="bottom",
                fontsize=5.6, color=F.INK, linespacing=1.15)
    ax.axhline(0, color=F.INK2, lw=0.6, zorder=0)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["ANTXR2", "ISG score"], fontsize=6)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylim(-1.0, 4.2)
    ax.set_yticks([-1, 0, 1, 2, 3, 4])
    ax.set_yticklabels(["−1", "0", "+1", "+2", "+3", "+4"])
    ax.tick_params(axis="y", labelsize=5.8)
    ax.set_ylabel("inflamed vs uninflamed biopsy,\nsame patient (log2 ratio)", fontsize=6.2)
    spines(ax)
    h = [plt.Line2D([], [], marker=mk, ls="", ms=3.5, mfc=F.INK2, mec="none") for *_, mk in COHORTS]
    ax.legend(h, [c[2] for c in COHORTS], loc="upper left", fontsize=5, handletextpad=0.2, borderaxespad=0.1,
              frameon=False, labelspacing=0.3)


def save(fig, name):
    png = FIG / f"panels/{name}.png"
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    plt.close(fig)
    print(f"wrote {png}")


def main():
    d, _ = R.donor_values()
    d = d[d.tissue == "ileum"]
    t = pd.read_csv(FIG / "tables/2d_mean_by_state.csv")
    fig = plt.figure(figsize=(4.4, 2.3))
    mean_by_state(fig.add_axes([0.2, 0.17, 0.78, 0.6]), d, t)
    save(fig, "fig3_mean_by_state")
    p = pd.read_csv("/data/antxr2/a1b/paired_patients.csv")
    fig = plt.figure(figsize=(2.6, 2.3))
    paired(fig.add_axes([0.27, 0.12, 0.7, 0.65]), p)
    save(fig, "fig3_paired")


if __name__ == "__main__":
    main()
