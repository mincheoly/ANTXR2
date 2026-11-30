"""Figure 2b (right): the raw gene-gene correlations behind the screen.

User 2026-11-30: replace the skin scatter with "a square pairwise heatmap of raw
correlations displaying the interferon coexpression (with ANTXR2 as one of the
row/columns)", one positive (IFN) and one negative/null program, ~30 genes.

Genes: ANTXR2, then the 15 genes with the largest PC1 weight in hallmark IFN-alpha
response (the 2a example program), then the 15 largest in NABA collagens (the
null: ANTXR2's program rho with collagens is -0.07 averaged over the three states,
and collagen is the pathway HFS was attributed to). Only genes above the
landscape's expression floor (FILTER_MEAN_THRESH raw mean) in the population.
Order within a block: PC1 weight, fixed before looking at the correlations.

Value: memento's noise-corrected correlation between two genes across cells,
pooled within donor x subtype groups (the landscape's estimator and settings:
ht_program_correlation with one-gene programs, scale=None), so this is the raw
register (rho), not the matched-gene excess. The estimator is computed both
ways (gene i as target, gene j as program and back) and the two are averaged;
the diagonal is blank.

Population: IBDverse ileum, pooled fibroblasts. --state normal (default, the
2a example: healthy) or pooled (the three states together; donors are disjoint
across states, and the groups stay within donor).

    PYTHONPATH=<memento worktree> ANTXR2_LANDSCAPE_RUN=ref python scripts/fig2b_heatmap.py [--recompute] [--state pooled]
    -> /data/antxr2/fig2/panels/fig2b_heatmap.{svg,png}
       /data/antxr2/fig2/tables/2b_heatmap_<state>.csv (matrix), 2b_heatmap_<state>.json (genes, counts)
"""
import argparse
import json
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import fig2b_landscape as F      # house style
from fig2_fib_scatter import ACCENT

warnings.filterwarnings("ignore")
FIG = Path("/data/antxr2/fig2")
BLOCKS = [("hallmark:INTERFERON_ALPHA_RESPONSE", "IFN-α response"), ("matrisome:NABA_COLLAGENS", "collagens")]
N_PER = 15
CELLS = {"normal": ["fibroblast_pooled@normal"],
         "pooled": ["fibroblast_pooled@normal", "fibroblast_pooled@cd_uninflamed", "fibroblast_pooled@cd_inflamed"]}


def compute(state):
    import memento
    import scipy.sparse as sp
    import program_landscape_ref_memento as M
    from program_config import FILTER_MEAN_THRESH, SEED, TARGET
    progs, _, _ = M.setup()
    parts = [M.load_cell(c, lean=True) for c in CELLS[state]]
    genes = parts[0][2]
    X = sp.vstack([p[0] for p in parts]).tocsr()
    o = pd.concat([p[1] for p in parts], ignore_index=True).assign(condition="fib")
    raw = pd.Series(np.asarray(X.mean(0)).ravel(), index=genes)
    det = pd.Series(np.asarray((X > 0).mean(0)).ravel(), index=genes)
    sel, block = [TARGET], ["ANTXR2"]
    for unit, lab in BLOCKS:
        w = pd.Series(progs[unit]["pc1"], index=progs[unit]["genes"]).sort_values(ascending=False)
        w = w[[g for g in w.index if g in raw.index and raw[g] >= FILTER_MEAN_THRESH and g != TARGET]]
        sel += list(w.index[:N_PER])
        block += [lab] * min(N_PER, len(w))
    a = M.memento_adata(X, o, genes)
    W = pd.DataFrame(np.eye(len(sel)), index=sel, columns=sel)
    r = memento.ht_program_correlation(a, W, sel, "condition", None, scale=None, num_boot=2,
                                       resample_cells=True, random_state=SEED)
    e = r[(r.kind == "estimate") & (r.statistic == "coef")]
    m = e.pivot(index="target", columns="program", values="coef").reindex(index=sel, columns=sel)
    asym = np.nanmax(np.abs(m.values - m.values.T))
    m = (m + m.T) / 2
    m.to_csv(FIG / f"tables/2b_heatmap_{state}.csv")
    meta = dict(state=state, cells=CELLS[state], n_cells=int(a.n_obs), n_donors=int(o.donor.nunique()),
                genes=sel, block=block, max_asymmetry=float(asym),
                raw_mean={g: float(raw[g]) for g in sel}, detection={g: float(det[g]) for g in sel})
    (FIG / f"tables/2b_heatmap_{state}.json").write_text(json.dumps(meta, indent=1))
    return m, meta


def load(state):
    m = pd.read_csv(FIG / f"tables/2b_heatmap_{state}.csv", index_col=0)
    return m, json.loads((FIG / f"tables/2b_heatmap_{state}.json").read_text())


def summary(m, meta):
    b = pd.Series(meta["block"], index=meta["genes"])
    out = {}
    for i in ("ANTXR2", "IFN-α response", "collagens"):
        for j in ("IFN-α response", "collagens"):
            v = m.loc[b.index[b == i], b.index[b == j]].values
            v = v[np.isfinite(v)] if i != j else v[np.triu_indices_from(v, 1)]
            out[f"{i} x {j}"] = f"median {np.median(v):+.2f} (range {v.min():+.2f} to {v.max():+.2f})"
    return out


def draw(m, meta, out):
    genes, block = meta["genes"], meta["block"]
    n = len(genes)
    v = m.values.copy()
    np.fill_diagonal(v, np.nan)
    VMAX = 0.4
    FW, FH, S, LEFT, BOT = 3.5, 3.55, 2.75, 0.43, 0.5     # inches: figure, heatmap side, margins
    fig = plt.figure(figsize=(FW, FH))
    ax = fig.add_axes([LEFT / FW, BOT / FH, S / FW, S / FH])
    ax.imshow(np.clip(v, -VMAX, VMAX), cmap=F.DIV_EVEN, vmin=-VMAX, vmax=VMAX, interpolation="nearest")
    ax.imshow(np.where(np.isnan(v), 1.0, np.nan), cmap=matplotlib.colors.ListedColormap([F.SURF]),
              interpolation="nearest")
    for c in [i + 0.5 for i in range(n - 1) if block[i] != block[i + 1]]:     # gaps between blocks
        ax.axhline(c, color=F.SURF, lw=1.8)
        ax.axvline(c, color=F.SURF, lw=1.8)
    for xy, w_, h_ in (((-0.5, -0.5), n, 1), ((-0.5, -0.5), 1, n)):         # ANTXR2's row and column
        ax.add_patch(plt.Rectangle(xy, w_, h_, fill=False, ec=ACCENT, lw=0.9, zorder=4, clip_on=False))
    ax.set_xticks([])
    ax.set_yticks(range(n))
    ax.set_yticklabels(genes, fontsize=5)
    ax.tick_params(length=0, pad=1.5)
    for t, g in zip(ax.get_yticklabels(), genes):
        if g == "ANTXR2":
            t.set_color(ACCENT)
            t.set_fontweight("bold")
    for s_ in ax.spines.values():
        s_.set_visible(False)
    start = 1                                                            # block brackets along the top
    for i in range(2, n + 1):
        if i == n or block[i] != block[start]:
            ax.plot([start - 0.3, i - 0.7], [-1.1, -1.1], color=F.INK2, lw=0.6, clip_on=False)
            ax.text((start + i - 1) / 2, -1.5, f"{block[start]} ({i - start} genes)", ha="center", va="bottom",
                    fontsize=5.6, color=F.INK)
            start = i
    cax = fig.add_axes([(LEFT + S * 0.25) / FW, 0.2 / FH, S * 0.5 / FW, 0.07 / FH])   # colour bar, below
    sm = matplotlib.cm.ScalarMappable(cmap=F.DIV_EVEN, norm=matplotlib.colors.Normalize(-VMAX, VMAX))
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal", ticks=[-VMAX, -VMAX / 2, 0, VMAX / 2, VMAX])
    cb.ax.set_xticklabels([f"≤ −{VMAX:g}", f"−{VMAX / 2:g}", "0", f"+{VMAX / 2:g}", f"≥ +{VMAX:g}"], fontsize=5)
    cb.ax.tick_params(length=1.5, pad=1)
    cb.outline.set_visible(False)
    cb.ax.set_title("correlation between two genes (ρ)", fontsize=5.6, pad=2)
    fig.savefig(out.with_suffix(".svg"))
    fig.savefig(out, dpi=300)
    print(f"wrote {out}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--state", default="pooled", choices=list(CELLS))
    ap.add_argument("--recompute", action="store_true")
    args = ap.parse_args()
    path = FIG / f"tables/2b_heatmap_{args.state}.csv"
    m, meta = compute(args.state) if args.recompute or not path.exists() else load(args.state)
    print(f"{args.state}: {meta['n_cells']} cells, {meta['n_donors']} donors; max asymmetry "
          f"{meta['max_asymmetry']:.4f}")
    for k, s in summary(m, meta).items():
        print(f"  {k}: {s}")
    print(pd.Series(meta["raw_mean"]).round(2).to_string())
    draw(m, meta, FIG / f"panels/fig2b_heatmap{'' if args.state == 'pooled' else '_' + args.state}.png")


if __name__ == "__main__":
    main()
