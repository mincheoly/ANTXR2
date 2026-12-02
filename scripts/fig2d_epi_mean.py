"""Superseded draft (forest-plot versions; user 2026-11-30: change panels are box + strip,
fig3_means.py). Still writes the Extended Data type I vs gamma panel (figED_typeI).

Was Figure 2d: in gut epithelium, ANTXR2's level rises with inflammation and tracks
type I interferon across samples (notes/evidence/epithelium.md, first two rows of the table).

  left   ANTXR2 mean, CD uninflamed and CD inflamed vs healthy, per ileal
         absorptive-lineage population (crypt -> villus): log2 ratio of donor
         means with the 95% donor-bootstrap interval; filled = q < 0.05 (BH over
         the 7 populations; mean_by_state.py -> fig2/tables/2d_mean_by_state.csv).
  right  across samples (donor x state), log2 ANTXR2 regressed on a type I-biased
         and an IFN-gamma-biased gene-set score together, state as covariate,
         donor-clustered SE (program_ifn_type_split.py donors ->
         ifn_type_split/donors/fits.csv). Coefficient per SD of score, 95% CI.
         The two scores correlate 0.6-0.9 across samples, so this is a
         type I-leaning association, not a separation.
No in-panel title (captions: story/fig2_captions.md).

    python scripts/fig2d_epi_mean.py -> /data/antxr2/fig2/panels/fig2d_epi_mean.{svg,png}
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
FIG = Path("/data/antxr2/fig2")
MEAN = FIG / "tables/2d_mean_by_state.csv"
FITS = Path("/data/antxr2/program_coexpr/output/ifn_type_split/donors/fits.csv")
STATE_COL = F.STATE_COL          # healthy / uninflamed / inflamed: the paper-wide state ramp (palette.py)
REG = [("Enterocyte_stem_OLFM4lo_LGR5hi", "stem OLFM4lo LGR5hi"),
       ("Enterocyte_progenitor_precursor_crypt_OLFM4lo", "prog/prec crypt OLFM4lo"),
       ("Enterocyte_top_villus", "top villus"),
       ("Ileum_goblet_MUC2hi_BCAS1hi", "goblet MUC2hi BCAS1hi"),
       ("fibroblast_pooled", "fibroblasts")]


def draw_mean(ax, t):
    n = len(t)
    y = np.arange(n)[::-1]
    for tag, st, off in (("U", "cd_uninflamed", 0.17), ("I", "cd_inflamed", -0.17)):
        col = STATE_COL[st]
        est, lo, hi, q = (t[f"log2_{tag}vH"], t[f"ci_lo_{tag}vH"], t[f"ci_hi_{tag}vH"], t[f"q_boot_{tag}vH"])
        ax.hlines(y + off, lo, hi, color=col, lw=1.1, zorder=2)
        sig = (q < 0.05).values
        ax.scatter(est[sig], (y + off)[sig], s=20, color=col, edgecolor=F.SURF, lw=0.5, zorder=3)
        ax.scatter(est[~sig], (y + off)[~sig], s=20, facecolor=F.SURF, edgecolor=col, lw=0.9, zorder=3)
    ax.axvline(0, color=F.INK2, lw=0.6, zorder=1)
    ax.set_yticks(y)
    ax.set_yticklabels(t.population, fontsize=6.3)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xlim(-0.35, 1.0)
    ax.set_xticks([-0.25, 0, 0.25, 0.5, 0.75])
    ax.set_xticklabels(["−0.25", "0", "+0.25", "+0.5", "+0.75"])
    ax.set_xlabel("ANTXR2 mean vs healthy (log2 ratio)", fontsize=6.3)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.annotate("crypt", xy=(-0.02, 1.0), xycoords="axes fraction", ha="right", va="bottom", fontsize=5.6,
                color=F.INK2)
    ax.annotate("villus", xy=(-0.02, -0.02), xycoords="axes fraction", ha="right", va="top", fontsize=5.6,
                color=F.INK2)
    h = [plt.Line2D([], [], marker="o", ls="-", lw=1.1, ms=4.2, color=STATE_COL["cd_uninflamed"]),
         plt.Line2D([], [], marker="o", ls="-", lw=1.1, ms=4.2, color=STATE_COL["cd_inflamed"]),
         plt.Line2D([], [], marker="o", ls="", ms=4.2, mfc=F.SURF, mec=F.INK2)]
    ax.legend(h, ["CD uninflamed", "CD inflamed", "q ≥ 0.05 (hollow)"], loc="lower left",
              bbox_to_anchor=(0.0, 1.02), ncol=3, fontsize=5.6, handlelength=1.6, borderaxespad=0.0,
              columnspacing=1.0)



def draw_typeI(axc, fits):
    rows = []
    for pop, lab in REG:
        f = fits[fits.model == pop].set_index("term")
        rows.append((lab, f.loc["IFN_I_biased"], f.loc["IFN_G_biased"]))
    m = len(rows)
    yc = np.arange(m)[::-1]
    for i, (lab, a, g) in enumerate(rows):
        for r, col, off in ((a, PAL.IFN_I, 0.15), (g, PAL.IFN_II, -0.15)):   # type I vs IFN-gamma, as in Figure 3
            axc.hlines(yc[i] + off, r.coef - 1.96 * r.se, r.coef + 1.96 * r.se, color=col, lw=1.1, zorder=2)
            filled = r.p < 0.05
            axc.scatter(r.coef, yc[i] + off, s=20, zorder=3, lw=0.8 if not filled else 0.5,
                        facecolor=col if filled else F.SURF, edgecolor=F.SURF if filled else col)
    axc.axvline(0, color=F.INK2, lw=0.6, zorder=1)
    axc.set_yticks(yc)
    axc.set_yticklabels([r[0] for r in rows], fontsize=6.3)
    axc.tick_params(axis="y", length=0)
    axc.set_ylim(-0.6, m - 0.4)
    axc.set_xlim(-0.3, 0.4)
    axc.set_xticks([-0.2, 0, 0.2, 0.4])
    axc.set_xticklabels(["−0.2", "0", "+0.2", "+0.4"])
    axc.set_xlabel("log2 ANTXR2 per SD of gene-set score", fontsize=6.3)
    for s in ("top", "right", "left"):
        axc.spines[s].set_visible(False)
    h = [plt.Line2D([], [], marker="o", ls="-", lw=1.1, ms=4.2, color=PAL.IFN_I),
         plt.Line2D([], [], marker="o", ls="-", lw=1.1, ms=4.2, color=PAL.IFN_II)]
    axc.legend(h, ["type I-biased", "IFN-γ-biased"], loc="lower left", bbox_to_anchor=(-0.05, 1.02),
               ncol=2, fontsize=5.6, handlelength=1.6, borderaxespad=0.0, columnspacing=1.0)
    return rows


def main():
    t = pd.read_csv(MEAN)
    fits = pd.read_csv(FITS)
    fig = plt.figure(figsize=(7.0, 2.3))
    draw_mean(fig.add_axes([0.2, 0.2, 0.33, 0.64]), t)
    rows = draw_typeI(fig.add_axes([0.75, 0.2, 0.23, 0.64]), fits)
    png = FIG / "panels/fig2d_epi_mean.png"
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    print(f"wrote {png}")
    # single panel: type I vs gamma goes to Extended Data (user 2026-11-30); the level panel is
    # redrawn as box + strip in fig3_means.py (fig3_mean_by_state), so it is not written here
    for name, w, box, fn, arg in (("figED_typeI", 3.1, [0.43, 0.2, 0.53, 0.64], draw_typeI, fits),):
        f1 = plt.figure(figsize=(w, 2.3))
        fn(f1.add_axes(box), arg)
        out = FIG / f"panels/{name}.png"
        f1.savefig(out.with_suffix(".svg"))
        f1.savefig(out, dpi=300)
        print(f"wrote {out}")
    print(pd.DataFrame([(r[0], r[1].coef, r[1].p, r[2].coef, r[2].p) for r in rows],
                       columns=["population", "typeI", "p_I", "gamma", "p_G"]).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
