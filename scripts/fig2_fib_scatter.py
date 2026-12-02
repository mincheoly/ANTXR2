"""Figure 2 (draft, story A2 / D3): fibroblast program coupling across datasets.

One point per program: ANTXR2's matched-gene percentile (share of its 200
span-matched genes it beats for that program) in IBDverse fibroblasts (x) vs
another dataset's fibroblasts (y). Left: Gut Cell Atlas postnatal fibroblasts,
counted from the re-aligned reads (intron-inclusive, like IBDverse;
program_extract_realigned.py). Right: dermal fibroblast atlas, pooled (exon-only;
no public re-alignment). The highlighted set is the 8 interferon
programs pre-specified on 2026-11-18 (hallmark IFN-alpha / IFN-gamma, CytoSig
IFN1 / IFNG, PROGENy JAK-STAT, CollecTRI IRF1 / IRF2 / STAT1), not chosen from
this plot. Shaded corner: >= 90th percentile in both.

Each panel states both datasets' donor split-half reliability
(Spearman-Brown, program_landscape_ref_donor_split.py), so a weak cloud
correlation can be read against the noise ceiling.

Rendered twice (user 2026-11-28, D3): without TF regulons (118 programs, as in
2b) and with them (all 600; CollecTRI regulons added).

Descriptive only. Programs are redundant (the IFN hits are largely one axis),
so counts in the corner are not independent; the selection-aware module
ranking is fig2_modules.py.

    python scripts/fig2_fib_scatter.py
    -> /data/antxr2/fig2/panels/fig2_fib_scatter_{nontf,all}.{svg,png} (both comparisons)
       /data/antxr2/fig2/panels/fig2_fib_scatter_{gca,skin}.{svg,png} (one each, non-TF; gca = Figure 2b)
       /data/antxr2/fig2/tables/2_fib_scatter.csv
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from scipy.stats import spearmanr

import fig2_state_changes as S
import palette as PAL
import fig2b_landscape as F      # house style (rcParams, INK, SURF, ...)

OUT = Path("/data/antxr2/program_coexpr/output")
FIG = Path("/data/antxr2/fig2")
SD_MIN = 0.2
CUT = 90
IFN_COL = PAL.IFN_I              # IFN programs wear the interferon role colour (palette.py)
NEUTRAL = PAL.BACKGROUND         # the other programs: context behind the data
IFN8 = ["hallmark:INTERFERON_ALPHA_RESPONSE", "hallmark:INTERFERON_GAMMA_RESPONSE", "cytosig:IFN1",
        "cytosig:IFNG", "progeny:JAK-STAT", "collectri:IRF1", "collectri:IRF2", "collectri:STAT1"]
PAIRS = [("landscape_gca_re_ref", "fibroblast (pooled)", "Gut Cell Atlas fibroblasts (postnatal)"),
         ("landscape_skin_ref", "fibroblast (pooled)", "Dermal fibroblast atlas (pooled)")]


def reliability(run, pop):
    """Donor split-half reliability (Spearman-Brown) per state, from <run>/donor_split/summary.csv."""
    s = pd.read_csv(OUT / run / "donor_split/summary.csv")
    return s.loc[s.population == pop, "reliability_full"].values


def label(u):
    src, name = u.split(":", 1)
    return f"{name} regulon · TF" if src == "collectri" else S.display_name(u)


def load(run, pop, min_states=1):
    """Percentile per program, averaged over the states where it is active."""
    L = pd.read_csv(OUT / run / "coupling.csv")
    L = L[(L.scheme == "pc1") & (L.population == pop) & (L.activity_sd >= SD_MIN)]
    g = L.groupby("unit").pct.agg(["mean", "size"])
    return g.loc[g["size"] >= min_states, "mean"]


def draw(ax, run, pop, name, x_all, rel_x, keep_tf):
    """One comparison on one axis; returns its table row."""
    y = load(run, pop)
    d = pd.concat([x_all.rename("x"), y.rename("y")], axis=1, join="inner")
    if not keep_tf:
        d = d[~d.index.str.startswith("collectri:")]
    ifn = d.index.isin(IFN8)
    corner = (d.x >= CUT) & (d.y >= CUT)
    r = spearmanr(d.x, d.y).statistic
    ax.add_patch(Rectangle((CUT, CUT), 100 - CUT + 2, 100 - CUT + 2, color=PAL.SCHEMATIC_FILL, lw=0, zorder=0))
    ax.scatter(d.x[~ifn], d.y[~ifn], s=5 if keep_tf else 9, color=NEUTRAL, lw=0, zorder=2,
               rasterized=keep_tf)
    ax.scatter(d.x[ifn], d.y[ifn], s=26, color=IFN_COL, edgecolor=F.SURF, lw=0.6, zorder=4)
    # labels in a column left of the cluster, spread apart, with leader lines
    lab = d.index[ifn | corner]
    ys = F.spread(d.y[lab].values, gap=4.3, lo=3, hi=101)
    XT = 86.5
    for u, yt in zip(lab, ys):
        ax.plot([XT + 0.6, d.x[u]], [yt, d.y[u]], color=PAL.REF, lw=0.4, zorder=3)
        ax.text(XT, yt, label(u), fontsize=5.4, ha="right", va="center", zorder=5,
                color=F.INK if u in IFN8 else F.INK2,
                bbox=dict(boxstyle="square,pad=0.05", fc=F.SURF, ec="none", alpha=0.85))
    both = d[["x", "y"]].min(axis=1).rank(ascending=False, method="min")   # 1 = high in both
    ifn_ranks = sorted(int(v) for v in both[ifn])
    ax.set_xlim(-2, 102)
    ax.set_ylim(-2, 102)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_xlabel("IBDverse fibroblasts (ileum)\nANTXR2 percentile among matched genes", fontsize=6.4)
    ax.set_ylabel(f"{name}\nANTXR2 percentile among matched genes", fontsize=6.4)
    ax.tick_params(labelsize=6)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.set_aspect("equal")
    n_c, n_ci = int(corner.sum()), int((corner & ifn).sum())
    rel_y = reliability(run, pop)
    ax.text(2, 2, f"{len(d)} programs, Spearman {r:.2f}\n≥ {CUT}th in both: "
                  + (f"{n_c}, of which {n_ci} in the IFN set" if n_c else "none")
                  + f"\nIFN set, rank by the lower of the two: {', '.join(map(str, ifn_ranks))}"
                  + f"\nreliability: IBDverse {rel_x.min():.2f}–{rel_x.max():.2f}, this dataset {rel_y[0]:.2f}",
            fontsize=5.6, color=F.INK2, va="bottom", zorder=6,
            bbox=dict(boxstyle="square,pad=0.15", fc=F.SURF, ec="none", alpha=0.85))
    return dict(comparison=name, n_programs=len(d), spearman=r,
                reliability_ibdverse=f"{rel_x.min():.2f}-{rel_x.max():.2f}", reliability_y=rel_y[0],
                corner=n_c, corner_ifn=n_ci, ifn_shown=int(ifn.sum()),
                ifn_rank_by_lower=", ".join(map(str, ifn_ranks)),
                corner_programs="; ".join(label(u) for u in d.index[corner]),
                ifn_xy="; ".join(f"{label(u)} ({d.x[u]:.0f}, {d.y[u]:.0f})" for u in d.index[ifn]))


def legend(ax):
    h = [plt.Line2D([], [], marker="o", ls="", ms=5, mfc=IFN_COL, mec=F.SURF),
         plt.Line2D([], [], marker="o", ls="", ms=3.5, mfc=NEUTRAL, mec="none")]
    ax.legend(h, ["pre-specified IFN programs", "other programs"], loc="upper left", fontsize=5.8,
              handletextpad=0.3, borderaxespad=0.1)


def save(fig, name):
    png = FIG / f"panels/{name}.png"
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    plt.close(fig)
    print(f"wrote {png}")


def main():
    x_all = load("landscape_ref", "fibroblast (pooled)", min_states=2)   # IBDverse: >= 2 of 3 states active
    rel_x = reliability("landscape_ref", "fibroblast (pooled)")
    rows = []
    for version, keep_tf in (("nontf", False), ("all", True)):
        fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.55))
        fig.subplots_adjust(left=0.09, right=0.99, bottom=0.16, top=0.97, wspace=0.32)
        for ax, (run, pop, name) in zip(axs, PAIRS):
            rows.append(dict(version=version, **draw(ax, run, pop, name, x_all, rel_x, keep_tf)))
        legend(axs[0])
        save(fig, f"fig2_fib_scatter_{version}")
    # single panels (user 2026-11-30): GCA is Figure 2b, skin goes to Extended Data
    for tag, (run, pop, name) in zip(("gca", "skin"), PAIRS):
        fig, ax = plt.subplots(figsize=(3.5, 3.55))
        fig.subplots_adjust(left=0.18, right=0.98, bottom=0.16, top=0.97)
        draw(ax, run, pop, name, x_all, rel_x, False)
        legend(ax)
        save(fig, f"fig2_fib_scatter_{tag}")
    t = pd.DataFrame(rows)
    t.to_csv(FIG / "tables/2_fib_scatter.csv", index=False)
    pd.set_option("display.max_colwidth", 400)
    print(t.drop(columns=["corner_programs", "ifn_xy"]).round(2).to_string(index=False))


if __name__ == "__main__":
    main()
