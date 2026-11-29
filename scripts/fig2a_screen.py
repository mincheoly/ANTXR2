"""Figure 2a: what one test in the program screen computes, drawn on one real case.

Mechanism diagram (user 2026-11-29: "a much better diagram describing our
program-level hypothesis testing"). Top row, left to right, the four steps for
one program in one population x state; every number in it is real, from one
example (IBDverse ileum, pooled fibroblasts, healthy; hallmark IFN-alpha
response), recomputed here with the landscape's own estimator and checked
against landscape_ref/coupling.csv:
  1 cells     the population on the IBDverse UMAP (1.85 M cells, grey)
  2 score     the program's PC1 gene weights (top genes shown) -> one score per
              cell (a random sample of real cells, sorted)
  3 correlate ANTXR2 and its 200 matched genes (genomic span and expression),
              each correlated with the score across cells, noise-corrected
              (memento, the landscape's settings)
  4 compare   the 200 matched genes' rho (histogram) with ANTXR2's marked:
              percentile and excess (rho minus the matched genes' mean)
Bottom band: the three questions every such number is tested against, with the
test and the panel that shows it. Explanations live in the caption
(story/fig2_captions.md), not in the drawing.

    PYTHONPATH=<memento worktree> ANTXR2_LANDSCAPE_RUN=ref python scripts/fig2a_screen.py [--recompute]
    -> /data/antxr2/fig2/panels/fig2a_screen.{svg,png}; example cached in
       /data/antxr2/fig2/tables/2a_example.json
"""
import json
import sys
import warnings
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

import fig2b_landscape as F      # house style
from fig2_fib_scatter import ACCENT, NEUTRAL

warnings.filterwarnings("ignore")
FIG = Path("/data/antxr2/fig2")
CACHE = FIG / "tables/2a_example.json"
UNIT, CELL = "hallmark:INTERFERON_ALPHA_RESPONSE", "fibroblast_pooled@normal"
H5AD = "/data/antxr2/raw/ibdverse/ibdverse.h5ad"
CELLS = Path("/data/antxr2/fig1/cells/ibdverse.parquet")
SEQ = ["#f0efec", "#d9d3f5", "#b3a8ec", "#8c7de2", "#6250d6", "#3f2fa8"]   # violet ramp for the score strip
PANEL_BG = "#f4f3f0"


def compute():
    import memento
    import program_landscape_ref_memento as M
    from program_config import SEED, TARGET
    progs, _, _ = M.setup()
    X, o, genes, anchors = M.load_cell(CELL)
    a = M.memento_adata(X, o, genes)
    W = M.weight_frame(progs, [UNIT], genes)
    r = memento.ht_program_correlation(a, W, [TARGET] + list(anchors), "condition", None, scale=None, num_boot=2,
                                       resample_cells=True, random_state=SEED)
    e = r[(r.kind == "estimate") & (r.statistic == "coef")].set_index("target").coef
    ref = pd.read_csv(M.LANDSCAPE_OUT / "coupling.csv")
    ref = ref[(ref.cell == CELL) & (ref.unit == UNIT) & (ref.scheme == "pc1")].iloc[0]
    assert abs(e[TARGET] - ref.rho) < 1e-4, (e[TARGET], ref.rho)
    w = pd.Series(progs[UNIT]["pc1"], index=progs[UNIT]["genes"]).sort_values(ascending=False)
    # per-cell score: the program's weights on size-factor-normalised counts
    Wd = W.reindex(genes).fillna(0).values
    s = np.asarray(X @ Wd).ravel() / o.memento_size_factor.values
    rng = np.random.default_rng(1)
    sample = np.sort(rng.choice(s, 36, replace=False))
    out = dict(cell=CELL, unit=UNIT, n_cells=int(a.n_obs), n_donors=int(o.donor.nunique()),
               n_genes=len(w), rho=float(e[TARGET]), anchors=[float(e[g]) for g in anchors],
               pct=float(ref.pct), top_weights={g: float(v) for g, v in w.head(6).items()},
               score_sample=[float(v) for v in sample])
    CACHE.write_text(json.dumps(out, indent=1))
    return out


def umap(ax):
    with h5py.File(H5AD, "r") as f:
        um = f["obsm/X_umap"][:]
    c = pd.read_parquet(CELLS, columns=["author_cell_type", "tissue", "disease"])
    sel = (c.author_cell_type.astype(str).str.contains("ibroblast") & c.tissue.astype(str).str.contains("ileum")
           & (c.disease.astype(str) == "normal")).values
    rng = np.random.default_rng(0)
    bg = rng.choice(np.where(~sel)[0], 250_000, replace=False)
    ax.scatter(um[bg, 0], um[bg, 1], s=0.02, color="#d9d7d0", lw=0, rasterized=True)
    ax.scatter(um[sel, 0], um[sel, 1], s=0.15, color=F.INK, lw=0, rasterized=True)
    ax.set_aspect("equal", adjustable="datalim")
    ax.axis("off")


def arrow(L, a, b, label=None, dy=0.02):
    L.add_patch(FancyArrowPatch(a, b, transform=L.transAxes, arrowstyle="-|>", mutation_scale=7, lw=0.7,
                                color=F.INK2, clip_on=False))
    if label:
        L.text((a[0] + b[0]) / 2, max(a[1], b[1]) + dy, label, transform=L.transAxes, ha="center", va="bottom",
               fontsize=5.2, color=F.INK2, style="italic")


def step(L, x, y, n, head):
    L.text(x, y, f"{n}", transform=L.transAxes, fontsize=7, fontweight="bold", color=ACCENT, va="top")
    L.text(x + 0.018, y, head, transform=L.transAxes, fontsize=6.4, fontweight="bold", color=F.INK, va="top")


def note(L, x, y, s, **kw):
    L.text(x, y, s, transform=L.transAxes, fontsize=kw.pop("fontsize", 5.3), color=kw.pop("color", F.INK2),
           linespacing=1.35, **kw)


def main():
    ex = json.loads(CACHE.read_text()) if CACHE.exists() and "--recompute" not in sys.argv else compute()
    anc = np.array(ex["anchors"])
    excess = ex["rho"] - anc.mean()
    fig = plt.figure(figsize=(7.0, 3.0))
    L = fig.add_axes([0, 0, 1, 1])
    L.axis("off")
    L.set_xlim(0, 1)
    L.set_ylim(0, 1)
    top, mid = 0.97, 0.69

    # 1 cells
    step(L, 0.035, top, 1, "Pick cells")
    au = fig.add_axes([0.03, 0.47, 0.16, 0.41])
    umap(au)
    note(L, 0.133, 0.51, "fibroblasts", ha="left", va="center", color=F.INK, fontsize=5.4)
    note(L, 0.11, 0.45, f"one population, one state\n(here: ileal fibroblasts,\nhealthy; {ex['n_cells']:,} cells, "
         f"{ex['n_donors']} donors)", ha="center", va="top")
    arrow(L, (0.2, mid), (0.25, mid), "counts")

    # 2 score a program
    step(L, 0.26, top, 2, "Score a program")
    aw = fig.add_axes([0.315, 0.6, 0.11, 0.25])
    tw = pd.Series(ex["top_weights"])[::-1]
    aw.barh(np.arange(len(tw)), tw.values, height=0.65, color=NEUTRAL, lw=0)
    aw.set_yticks(np.arange(len(tw)))
    aw.set_yticklabels(tw.index, fontsize=5.2)
    aw.tick_params(axis="y", length=0, pad=1.5)
    aw.set_xticks([])
    for s in ("top", "right", "bottom"):
        aw.spines[s].set_visible(False)
    note(L, 0.355, 0.875, f"IFN-α response: {ex['n_genes']} genes,\nPC1 weights (top 6 shown)", ha="center",
         va="bottom")
    arrow(L, (0.355, 0.585), (0.355, 0.5), None)
    note(L, 0.362, 0.543, "weighted sum", va="center", style="italic", fontsize=5.2)
    asc = fig.add_axes([0.265, 0.435, 0.18, 0.05])
    asc.imshow(np.array(ex["score_sample"])[None, :], aspect="auto", cmap=LinearSegmentedColormap.from_list("v", SEQ))
    asc.set_xticks([])
    asc.set_yticks([])
    for s in asc.spines.values():
        s.set_visible(False)
    note(L, 0.355, 0.415, "a score for every cell\n(36 real cells, sorted)", ha="center", va="top")
    arrow(L, (0.455, 0.46), (0.505, mid), "score")

    # 3 correlate
    step(L, 0.51, top, 3, "Correlate genes with it")
    note(L, 0.6, 0.86, "across cells, noise-corrected (memento)", ha="center", va="center", style="italic",
         fontsize=5.2)
    L.add_patch(FancyBboxPatch((0.515, 0.715), 0.17, 0.08, boxstyle="round,pad=0.004,rounding_size=0.01",
                               transform=L.transAxes, fc=F.SURF, ec=ACCENT, lw=1.0))
    L.text(0.525, 0.755, "ANTXR2", transform=L.transAxes, fontsize=6.2, fontweight="bold", color=ACCENT,
           va="center")
    L.text(0.677, 0.755, f"ρ = {ex['rho']:.2f}", transform=L.transAxes, fontsize=6.2, color=ACCENT, va="center",
           ha="right")
    for k in (2, 1, 0):
        L.add_patch(FancyBboxPatch((0.515 + 0.006 * k, 0.545 - 0.02 * k), 0.17, 0.08,
                                   boxstyle="round,pad=0.004,rounding_size=0.01", transform=L.transAxes,
                                   fc=PANEL_BG, ec=NEUTRAL, lw=0.6))
    L.text(0.525, 0.585, "200 matched genes", transform=L.transAxes, fontsize=6.0, color=F.INK, va="center")
    note(L, 0.6, 0.47, "a ρ for each; same genomic\nspan and expression as ANTXR2", ha="center", va="top")
    arrow(L, (0.7, mid), (0.75, mid), "compare")

    # 4 compare
    step(L, 0.76, top, 4, "Place ANTXR2 among them")
    ah = fig.add_axes([0.775, 0.515, 0.205, 0.32])
    bins = np.linspace(min(anc.min(), -0.3), max(anc.max(), ex["rho"]) + 0.02, 26)
    ah.hist(anc, bins=bins, color=NEUTRAL, lw=0)
    ah.axvline(ex["rho"], color=ACCENT, lw=1.3)
    ah.axvline(anc.mean(), color=F.INK2, lw=0.6, ls=(0, (2, 1.5)))
    ymax = ah.get_ylim()[1]
    ah.set_ylim(0, ymax * 1.3)
    ah.text(ex["rho"], ymax * 1.28, " ANTXR2", color=ACCENT, fontsize=5.4, ha="left", va="top")
    ah.text(anc.mean(), ymax * 1.28, "mean ", color=F.INK2, fontsize=5.2, ha="right", va="top")
    ah.annotate("", xy=(ex["rho"], ymax * 1.08), xytext=(anc.mean(), ymax * 1.08),
                arrowprops=dict(arrowstyle="<->", color=F.INK, lw=0.6, shrinkA=0, shrinkB=0))
    ah.text((ex["rho"] + anc.mean()) / 2, ymax * 1.1, "excess", color=F.INK, fontsize=5.2, ha="center", va="bottom")
    ah.set_yticks([])
    for s in ("top", "right", "left"):
        ah.spines[s].set_visible(False)
    ah.tick_params(axis="x", labelsize=5.2, length=2, pad=1)
    ah.set_xlabel("ρ with the score (200 matched genes)", fontsize=5.3, labelpad=1)
    note(L, 0.877, 0.41, f"percentile {ex['pct']:.0f}\nexcess +{excess:.2f} (ρ minus their mean)",
         ha="center", va="top", color=F.INK, fontsize=5.6)

    # bottom band: the three tests
    L.plot([0.03, 0.98], [0.3, 0.3], color=F.GRID, lw=0.6, transform=L.transAxes)
    note(L, 0.035, 0.255, "Repeated for every program\n(118) × population × state;\neach number is tested\n"
         "three ways", va="top", color=F.INK, fontsize=5.6)
    tests = [("Above its matched genes?", "excess > 0,\ndonor bootstrap", "Fig. 2b, 2c"),
             ("Same in another dataset?", "percentile in IBDverse vs\nGut Cell Atlas, skin", "Fig. 2b"),
             ("Changes with inflammation?", "Δρ inflamed − healthy,\ndonor bootstrap", "Fig. 3")]
    for i, (q, how, where) in enumerate(tests):
        x0 = 0.225 + i * 0.255
        L.add_patch(FancyBboxPatch((x0, 0.035), 0.24, 0.215, boxstyle="round,pad=0.004,rounding_size=0.015",
                                   transform=L.transAxes, fc=PANEL_BG, ec=F.GRID, lw=0.6))
        L.text(x0 + 0.012, 0.225, q, transform=L.transAxes, fontsize=6.0, fontweight="bold", color=F.INK, va="top")
        note(L, x0 + 0.012, 0.165, how, va="top", fontsize=5.4)
        L.text(x0 + 0.228, 0.05, where, transform=L.transAxes, fontsize=5.6, color=ACCENT, va="bottom", ha="right",
               fontweight="bold")
    png = FIG / "panels/fig2a_screen.png"
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    print(f"wrote {png}; example rho {ex['rho']:.3f}, anchors mean {anc.mean():.3f} sd {anc.std():.3f}, "
          f"pct {ex['pct']:.1f}, excess {excess:.3f}, cells {ex['n_cells']}, donors {ex['n_donors']}")


if __name__ == "__main__":
    main()
