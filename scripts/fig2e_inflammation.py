"""Superseded draft (forest-plot versions; user 2026-11-30: box + strip in
fig2d_coupling_donors.py and fig3_means.py). Still writes 2e_ifn_coupling_IH.csv.

Was Figure 2e: with inflammation, ANTXR2's interferon coupling rises in progenitor,
proliferating-stem and villus enterocytes, and its level rises within the same
patient (notes/evidence/epithelium.md: governing coupling test, D1; and A1b).

  left   IBDverse ileum, change in ANTXR2's rho with each of the 5 non-TF IFN
         programs, CD inflamed minus healthy (memento, donor bootstrap 2,000 draws,
         three-state run; fig2/tables/2_anova3_rho.csv). 95% interval from the two
         states' SEs (disjoint donors). Filled = q < 0.10, one BH over every active
         non-TF program x population (603 tests). Populations crypt -> villus, then
         pooled fibroblasts (coupled in every state, no change).
  right  same patient, inflamed vs neighbouring uninflamed biopsy (A1b;
         a1b_paired.py -> a1b/paired_patients.csv): epithelium, one value per
         patient (mean over its populations of log2 inflamed / uninflamed pooled
         CP10k). Black = ANTXR2, hollow violet = ISG score (MX1, ISG15, IFIT1, IFIT3,
         IFI6, IFI44L, STAT1, IRF7). Martin 2019 from re-aligned reads; Kong 2023 and
         Parikh 2019 from released counts (both sides of a pair counted the same way).
No in-panel title (captions: story/fig2_captions.md).

    python scripts/fig2e_inflammation.py -> /data/antxr2/fig2/panels/fig2e_inflammation.{svg,png}
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

import fig2_state_changes as S
import fig2b_landscape as F      # house style
from fig2_fib_scatter import IFN_COL

warnings.filterwarnings("ignore")
FIG = Path("/data/antxr2/fig2")
ANOVA = FIG / "tables/2_anova3_rho.csv"
PAIRS = Path("/data/antxr2/a1b/paired_patients.csv")
IFN5 = ["hallmark:INTERFERON_ALPHA_RESPONSE", "hallmark:INTERFERON_GAMMA_RESPONSE", "cytosig:IFN1",
        "cytosig:IFNG", "progeny:JAK-STAT"]
POPS = [("Enterocyte stem OLFM4lo LGR5hi", "stem OLFM4lo LGR5hi"), ("Enterocyte stem MKI67", "stem MKI67"),
        ("Enterocyte progenitor crypt OLFM4hi", "prog crypt OLFM4hi"),
        ("Enterocyte progenitor/precursor crypt OLFM4lo", "prog/prec crypt OLFM4lo"),
        ("Enterocyte top villus", "top villus"), ("fibroblast (pooled)", "fibroblasts")]
GROUPS = [("Martin2019", "ileum", "Martin 2019, CD ileum"), ("Kong2023", "ileum", "Kong 2023, CD ileum"),
          ("Kong2023", "colon", "Kong 2023, CD colon"), ("Parikh2019", "colon", "Parikh 2019, UC colon")]
Q = 0.10


def coupling():
    t = pd.read_csv(ANOVA)
    a = t[~t.unit.str.startswith("collectri:") & t.active_all].copy()
    a["q_IH"] = S.bh(a.rho_p_IH.values)
    a["se_IH"] = np.sqrt(a.rho_I_se ** 2 + a.rho_H_se ** 2)
    return a[a.unit.isin(IFN5)]


def draw_change(ax, a):
    n = len(POPS)
    y0 = np.arange(n)[::-1]
    offs = np.linspace(0.28, -0.28, len(IFN5))
    for i, (pop, lab) in enumerate(POPS):
        d = a[a.population == pop].set_index("unit")
        for k, u in enumerate(IFN5):
            if u not in d.index:
                continue
            r = d.loc[u]
            yy = y0[i] + offs[k]
            ax.hlines(yy, r.rho_d_IH - 1.96 * r.se_IH, r.rho_d_IH + 1.96 * r.se_IH, color=IFN_COL, lw=0.7, alpha=0.6,
                      zorder=2)
            filled = r.q_IH < Q
            ax.scatter(r.rho_d_IH, yy, s=13, zorder=3, facecolor=IFN_COL if filled else F.SURF,
                       edgecolor=F.SURF if filled else IFN_COL, lw=0.4 if filled else 0.7)
        if i < n - 1:
            ax.axhline(y0[i] - 0.5, color=F.GRID, lw=0.5, zorder=0)
    ax.axvline(0, color=F.INK2, lw=0.6, zorder=1)
    ax.set_yticks(y0)
    ax.set_yticklabels([lab for _, lab in POPS], fontsize=6.3)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.55, n - 0.45)
    ax.set_xlim(-0.35, 0.6)
    ax.set_xticks([-0.2, 0, 0.2, 0.4])
    ax.set_xticklabels(["−0.2", "0", "+0.2", "+0.4"])
    ax.set_xlabel("change in ρ with IFN programs,\nCD inflamed − healthy", fontsize=6.3)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    h = [plt.Line2D([], [], marker="o", ls="", ms=4, mfc=IFN_COL, mec=IFN_COL),
         plt.Line2D([], [], marker="o", ls="", ms=4, mfc=F.SURF, mec=IFN_COL)]
    ax.legend(h, [f"q < {Q:.2f}", f"q ≥ {Q:.2f}"], loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=2,
              fontsize=5.6, handletextpad=0.3, borderaxespad=0.0, columnspacing=1.0,
              title="5 interferon programs per population", title_fontsize=5.6)



def draw_pairs(axp, p):
    m = len(GROUPS)
    yg = np.arange(m)[::-1]
    rng = np.random.default_rng(2)
    for i, (study, site, lab) in enumerate(GROUPS):
        d = p[(p.study == study) & (p.site == site)]
        jy = yg[i] + rng.uniform(-0.12, 0.12, len(d))
        axp.scatter(d.lfc_isg, jy, s=14, facecolor=F.SURF, edgecolor=IFN_COL, lw=0.7, zorder=2)
        axp.scatter(d.lfc_antxr2, jy, s=14, color=F.INK, edgecolor=F.SURF, lw=0.4, zorder=3)
        if i < m - 1:
            axp.axhline(yg[i] - 0.5, color=F.GRID, lw=0.5, zorder=0)
    axp.axvline(0, color=F.INK2, lw=0.6, zorder=1)
    axp.set_yticks(yg)
    axp.set_yticklabels([g[2] for g in GROUPS], fontsize=6.3)
    axp.tick_params(axis="y", length=0)
    axp.set_ylim(-0.55, m - 0.45)
    axp.set_xlim(-1.0, 4.2)
    axp.set_xticks([-1, 0, 1, 2, 3, 4])
    axp.set_xticklabels(["−1", "0", "+1", "+2", "+3", "+4"])
    axp.set_xlabel("inflamed vs uninflamed biopsy,\nsame patient (log2 ratio)", fontsize=6.3)
    for s in ("top", "right", "left"):
        axp.spines[s].set_visible(False)
    v = p.lfc_antxr2.dropna()
    stat = (f"ANTXR2 up in {(v > 0).sum()} of {len(v)} patients\n"
            f"mean +{v.mean():.2f} log2, Wilcoxon p = {wilcoxon(v).pvalue:.3f}")
    h = [plt.Line2D([], [], marker="o", ls="", ms=4, mfc=F.INK, mec=F.INK),
         plt.Line2D([], [], marker="o", ls="", ms=4, mfc=F.SURF, mec=IFN_COL)]
    axp.legend(h, ["ANTXR2", "ISG score"], loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=2, fontsize=5.6,
               handletextpad=0.3, borderaxespad=0.0, columnspacing=1.0, title=stat, title_fontsize=5.6)
    return stat


def main():
    a = coupling()
    a.to_csv(FIG / "tables/2e_ifn_coupling_IH.csv", index=False)
    p = pd.read_csv(PAIRS)
    fig = plt.figure(figsize=(7.0, 2.5))
    draw_change(fig.add_axes([0.17, 0.19, 0.33, 0.6]), a)
    stat = draw_pairs(fig.add_axes([0.73, 0.19, 0.25, 0.6]), p)
    png = FIG / "panels/fig2e_inflammation.png"
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    print(f"wrote {png}\n{stat}")
    # the single panels are superseded by box + strip versions (user 2026-11-30):
    # fig2d_coupling_donors.py (Figure 2d) and fig3_means.py (fig3_paired)
    for name, w, box, fn, arg in ():
        f1 = plt.figure(figsize=(w, 2.5))
        fn(f1.add_axes(box), arg)
        out = FIG / f"panels/{name}.png"
        f1.savefig(out.with_suffix(".svg"))
        f1.savefig(out, dpi=300)
        print(f"wrote {out}")


if __name__ == "__main__":
    main()
