"""Figure 2d (was 3c): in gut epithelium, ANTXR2's IFN coupling rises with
inflammation in progenitor, proliferating-stem and villus enterocytes, not in
LGR5hi stem or OLFM4hi progenitor cells (story 3.2, governing test D1).

Box + strip (user 2026-11-30; dataviz skill): one point per donor, IBDverse ileum,
healthy / CD uninflamed / CD inflamed (one-hue grey ramp, light -> dark; ordinal
palette validated). Value: the donor's IFN coupling, ANTXR2's noise-corrected rho
with each active non-TF IFN program minus the mean of its 200 matched genes',
averaged over the programs (donor_ifn_coupling.py -> 2d_donor_ifn_mean.csv;
donors with >= 30 cells). Matched-gene register, as in 2a-2c; the raw-register
change is the same size (median delta excess vs delta rho within 0.02 in every
population). Boxes summarise donors. Significance (user 2026-11-30: "I need
significance levels"): brackets only where a contrast is significant, * q < 0.05,
** q < 0.01, *** q < 0.001, from the donor bootstrap of the plotted quantity
(the pooled estimate averaged over the IFN programs within each draw;
donor_ifn_coupling.py test -> 2d_ifn_mean_test.csv; BH over 5 populations x
2 contrasts, inflamed vs healthy and uninflamed vs healthy). Uninflamed vs
inflamed is not tested (no IBDverse donor has both; D1 asks for it within
patient). The per-program tests (2_anova3_rho.csv) go in the caption.

Fibroblasts are not drawn: 7-10 donors per state clear 30 cells (about 45 cells
each) and their per-donor values are noise (healthy estimates above 1). Their
pooled excess is +0.21 to +0.31 in every state (caption).

    PYTHONPATH=<memento worktree> ANTXR2_LANDSCAPE_RUN=ref python scripts/fig2d_coupling_donors.py
    -> /data/antxr2/fig2/panels/fig2d_coupling.{svg,png}
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import fig2b_landscape as F      # house style, box(), strip()
from fig2_state_changes import bh

warnings.filterwarnings("ignore")
FIG = Path("/data/antxr2/fig2")
IFN5 = ["hallmark:INTERFERON_ALPHA_RESPONSE", "hallmark:INTERFERON_GAMMA_RESPONSE", "cytosig:IFN1",
        "cytosig:IFNG", "progeny:JAK-STAT"]
POPS = [("Enterocyte_stem_OLFM4lo_LGR5hi", "Enterocyte stem OLFM4lo LGR5hi", "stem\nLGR5hi"),
        ("Enterocyte_stem_MKI67", "Enterocyte stem MKI67", "stem\nMKI67"),
        ("Enterocyte_progenitor_crypt_OLFM4hi", "Enterocyte progenitor crypt OLFM4hi", "prog crypt\nOLFM4hi"),
        ("Enterocyte_progenitor_precursor_crypt_OLFM4lo", "Enterocyte progenitor/precursor crypt OLFM4lo",
         "prog/prec\nOLFM4lo"),
        ("Enterocyte_top_villus", "Enterocyte top villus", "top\nvillus")]
STATES = [("normal", "healthy"), ("cd_uninflamed", "CD uninflamed"), ("cd_inflamed", "CD inflamed")]
Q = 0.10


def tests():
    t = pd.read_csv(FIG / "tables/2_anova3_rho.csv")
    a = t[~t.unit.str.startswith("collectri:") & t.active_all].copy()
    a["q_ex"] = bh(a.contrast_p_IH.values)
    a["q_rho"] = bh(a.rho_p_IH.values)
    i = a[a.unit.isin(IFN5)]
    return i.groupby("population").agg(n=("unit", "size"), k_ex=("q_ex", lambda q: int((q < Q).sum())),
                                       k_rho=("q_rho", lambda q: int((q < Q).sum())))


def draw(ax, m, tst):
    rng = np.random.default_rng(4)
    off = {st: o for (st, _), o in zip(STATES, (-0.27, 0, 0.27))}
    for i, (pop, pop_test, lab) in enumerate(POPS):
        for st, _ in STATES:
            v = m[(m.population == pop) & (m.state == st)].excess.values
            col = F.STATE_COL[st]
            F.strip(ax, i + off[st], v, col, half=0.07, s=4, alpha=0.75, rng=rng)
            F.box(ax, i + off[st], v, col, width=0.22, lw=0.7)
        r = tst.loc[pop]
        for tag, st in (("IH", "cd_inflamed"), ("UH", "cd_uninflamed")):      # brackets only where significant
            stars = "***" if r[f"q_{tag}"] < 0.001 else "**" if r[f"q_{tag}"] < 0.01 else "*" if r[f"q_{tag}"] < 0.05 else ""
            if not stars:
                continue
            y = 0.77 if tag == "IH" else 0.69
            x0, x1 = i + off["normal"], i + off[st]
            ax.plot([x0, x0, x1, x1], [y - 0.025, y, y, y - 0.025], color=F.INK, lw=0.6, solid_joinstyle="miter")
            ax.text((x0 + x1) / 2, y - 0.005, stars, ha="center", va="bottom", fontsize=7, color=F.INK)
    ax.axhline(0, color=F.GRID, lw=0.6, zorder=0)
    ax.set_xticks(range(len(POPS)))
    ax.set_xticklabels([p[2] for p in POPS], fontsize=5.8, linespacing=1.1)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_xlim(-0.55, len(POPS) - 0.45)
    ax.set_ylim(-0.62, 0.86)
    ax.set_yticks([-0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8])
    ax.set_yticklabels(["−0.4", "−0.2", "0", "+0.2", "+0.4", "+0.6", "+0.8"])
    ax.tick_params(axis="y", labelsize=5.8)
    ax.set_ylabel("IFN coupling per donor\n(ρ minus matched genes)", fontsize=6.2)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    h = [plt.Line2D([], [], marker="s", ls="", ms=4.5, mfc=matplotlib.colors.to_rgba(F.STATE_COL[st], 0.25),
                    mec=F.STATE_COL[st], mew=0.8) for st, _ in STATES]
    ax.legend(h, [lab for _, lab in STATES], loc="lower right", bbox_to_anchor=(1.0, 1.07), ncol=3, fontsize=5.6,
              handletextpad=0.3, columnspacing=1.0, borderaxespad=0, frameon=False)


def main():
    m = pd.read_csv(FIG / "tables/2d_donor_ifn_mean.csv")
    tst = pd.read_csv(FIG / "tables/2d_ifn_mean_test.csv").set_index("population")
    print(tests().to_string())          # per-program counts, for the caption
    print(tst[["d_IH", "q_IH", "d_UH", "q_UH"]].round(4).to_string())
    print(m.groupby(["population", "state"]).agg(donors=("donor", "size"), median=("excess", "median")).round(3)
          .to_string())
    fig = plt.figure(figsize=(4.3, 2.5))
    ax = fig.add_axes([0.25, 0.17, 0.73, 0.62])
    draw(ax, m, tst)
    png = FIG / "panels/fig2d_coupling.png"
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    print(f"wrote {png}")


if __name__ == "__main__":
    main()
