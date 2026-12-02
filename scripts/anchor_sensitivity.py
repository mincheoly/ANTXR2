"""Sensitivity of the matched-gene register to the number of matched genes
(user 2026-11-29: "maybe 200 genes might not be enough to convince people";
decision: keep 200, report this as a sensitivity check).

The landscape matches ANTXR2 to 200 genes: candidates within ANCHOR_SPAN_WINDOW
(0.15 log10) of its genomic span that clear the expression floor in every cell
of the population, then the 200 nearest on raw mean + detection. That pool
holds only ~850-1,300 genes, so here the same scoring
(program_landscape_ref.score, unchanged) is rerun with
  k = 1000  (85-100% of the pool: length-matched, expression matching nearly gone)
  k = all   (every length-matched candidate)
into isolated directories (inputs symlinked; the main coupling.csv is never
touched), and ANTXR2's percentile among its matched genes is compared with the
200-gene run. rho itself does not change; only the reference set does.

Scope: epithelium and fibroblasts (no lymphocytes). IBDverse: the 5 ileal
enterocyte and 4 goblet populations and pooled fibroblasts; GCA re-aligned and
dermal atlas: every landscape population.

    ANTXR2_LANDSCAPE_RUN=ref [ANTXR2_LANDSCAPE=gca_re|skin] python scripts/anchor_sensitivity.py run
    python scripts/anchor_sensitivity.py summary
    -> OUT_DIR/anchor_sensitivity/{<run>_<k>/coupling.csv, summary.csv}
       /data/antxr2/fig2/panels/figED_anchor_sensitivity.{svg,png}
"""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path("/data/antxr2/program_coexpr/output/anchor_sensitivity")
RUNS = ["landscape_ref", "landscape_gca_re_ref", "landscape_skin_ref"]
KS = {"1000": 1000, "all": 10 ** 6}
IFN5 = ["hallmark:INTERFERON_ALPHA_RESPONSE", "hallmark:INTERFERON_GAMMA_RESPONSE", "cytosig:IFN1",
        "cytosig:IFNG", "progeny:JAK-STAT"]
SD_MIN = 0.2
IBD_SCOPE = ["Enterocyte stem OLFM4lo LGR5hi", "Enterocyte stem MKI67", "Enterocyte progenitor crypt OLFM4hi",
             "Enterocyte progenitor/precursor crypt OLFM4lo", "Enterocyte top villus",
             "Ileum goblet MUC2lo BCAS1int", "Ileum goblet MUC2hi SPINK4hi", "Ileum goblet MUC2hi BCAS1hi",
             "Ileum goblet MUC2int", "fibroblast (pooled)"]


def run():
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import program_landscape as PL
    import program_landscape_ref as REF
    src = REF.LANDSCAPE_OUT
    pops = [p for p in PL.POPS if p in IBD_SCOPE] if src.name == "landscape_ref" else list(PL.POPS)
    for tag, k in KS.items():
        dst = OUT / f"{src.name}_{tag}"
        dst.mkdir(parents=True, exist_ok=True)
        for f in src.iterdir():
            if f.name in ("coupling.csv", "score_meta.json"):
                continue
            link = dst / f.name
            if not link.exists():
                link.symlink_to(f)
        for f in ("coupling.csv", "score_meta.json"):      # never write through to the main run
            assert not (dst / f).is_symlink(), dst / f
        REF.LANDSCAPE_OUT, REF.N_ANCHORS = dst, k
        t = time.time()
        REF.score(pops)
        print(f"{src.name} k={tag}: {len(pops)} populations, {time.time() - t:.0f}s -> {dst}", flush=True)


def active(path):
    c = pd.read_csv(path)
    c = c[(c.scheme == "pc1") & ~c.unit.str.startswith("collectri:") & (c.activity_sd >= SD_MIN)]
    return c.set_index(["population", "cell", "unit"])


def summary():
    from scipy.stats import spearmanr
    rows, pairs = [], []
    for run_ in RUNS:
        main = active(OUT.parent / run_ / "coupling.csv")
        meta0 = json.load(open(OUT.parent / run_ / "score_meta.json"))
        for tag in KS:
            alt = active(OUT / f"{run_}_{tag}" / "coupling.csv")
            meta = json.load(open(OUT / f"{run_}_{tag}" / "score_meta.json"))
            j = main[["rho", "pct"]].join(alt[["rho", "pct"]], rsuffix="_k", how="inner").dropna()
            assert np.allclose(j.rho, j.rho_k), run_
            pairs.append(j.reset_index().assign(run=run_, k=tag))
            for (pop, cell), x in j.groupby(level=[0, 1]):
                ifn = x[x.index.get_level_values(2).isin(IFN5)]
                rk0, rk1 = x.pct.rank(ascending=False), x.pct_k.rank(ascending=False)
                rows.append(dict(run=run_, k=tag, cell=cell, n_programs=len(x), n_anchors=len(meta[pop]["anchors"]),
                                 n_candidates=meta[pop]["n_candidates"],
                                 antxr2_log10_mean=meta0[pop]["antxr2_log10_mean"],
                                 anchors_range_200=meta0[pop]["anchor_log10_mean_range"],
                                 anchors_range_k=meta[pop]["anchor_log10_mean_range"],
                                 spearman_pct=spearmanr(x.pct, x.pct_k).statistic,
                                 median_abs_shift=float(np.median(np.abs(x.pct - x.pct_k))),
                                 ifn_pct_200=f"{ifn.pct.min():.0f}-{ifn.pct.max():.0f}" if len(ifn) else "",
                                 ifn_pct_k=f"{ifn.pct_k.min():.0f}-{ifn.pct_k.max():.0f}" if len(ifn) else "",
                                 ifn_rank_200=rk0[ifn.index].median() if len(ifn) else np.nan,
                                 ifn_rank_k=rk1[ifn.index].median() if len(ifn) else np.nan))
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "summary.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 100)
    print(s.drop(columns=["anchors_range_200", "anchors_range_k"]).round(3).to_string(index=False))
    print(s.groupby(["run", "k"]).spearman_pct.agg(["min", "median", "max"]).round(3))
    panel(pd.concat(pairs, ignore_index=True))


def panel(p):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import fig2b_landscape as F
    from fig2_fib_scatter import IFN_COL, NEUTRAL
    from scipy.stats import spearmanr
    sets = [("landscape_ref", "fibroblast (pooled)", "IBDverse fibroblasts\n(3 states)"),
            ("landscape_gca_re_ref", "fibroblast (pooled)", "Gut Cell Atlas fibroblasts\n(postnatal)"),
            ("landscape_skin_ref", "fibroblast (pooled)", "Dermal fibroblast atlas\n(pooled)")]
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.55))
    fig.subplots_adjust(left=0.08, right=0.99, bottom=0.2, top=0.8, wspace=0.32)
    for ax, (run_, pop, lab) in zip(axs, sets):
        d = p[(p.run == run_) & (p.k == "1000") & (p.population == pop)]
        ifn = d.unit.isin(IFN5)
        ax.plot([0, 100], [0, 100], color=F.GRID, lw=0.7, zorder=0)
        ax.scatter(d.pct[~ifn], d.pct_k[~ifn], s=5, color=NEUTRAL, lw=0, alpha=0.75)
        ax.scatter(d.pct[ifn], d.pct_k[ifn], s=18, color=IFN_COL, edgecolor=F.SURF, lw=0.4, zorder=3)
        r = spearmanr(d.pct, d.pct_k).statistic
        ax.text(0.03, 0.97, f"Spearman {r:.2f}\n{len(d)} program × state", transform=ax.transAxes, va="top",
                fontsize=5.6, color=F.INK2)
        ax.text(0.5, 1.04, lab, transform=ax.transAxes, ha="center", va="bottom", fontsize=6.3)
        ax.set_xlim(0, 101)
        ax.set_ylim(0, 101)
        ax.set_xticks([0, 50, 100])
        ax.set_yticks([0, 50, 100])
        ax.set_xlabel("percentile, 200 matched genes", fontsize=6.0)
        if ax is axs[0]:
            ax.set_ylabel("percentile, 1000 matched genes", fontsize=6.0)
        for s_ in ("top", "right"):
            ax.spines[s_].set_visible(False)
    h = [plt.Line2D([], [], marker="o", ls="", ms=4.5, mfc=IFN_COL, mec=F.SURF),
         plt.Line2D([], [], marker="o", ls="", ms=3, mfc=NEUTRAL, mec="none")]
    fig.legend(h, ["IFN programs", "other programs"], loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=2,
               fontsize=5.6, handletextpad=0.2)
    png = Path("/data/antxr2/fig2/panels/figED_anchor_sensitivity.png")
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    print(f"wrote {png}")


if __name__ == "__main__":
    {"run": run, "summary": summary}[sys.argv[1]]()
