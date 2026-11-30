"""Figure 2c (was 2b; user 2026-11-30: b and c swapped, global before specific): the raw
gene-gene correlations behind the screen (illustration).

User 2026-11-30: "a square pairwise heatmap of raw correlations displaying the
interferon coexpression", then: two positive and two negative programs,
alternating; fewer genes per program (no near-duplicate genes); ANTXR2's row
raised above the heatmap, with a border. Then: the four blocks must not look
like two programs split apart (IFN-alpha x IL-6/STAT3 +0.10 and collagens x
cholesterol +0.09 made a checkerboard).

Programs are chosen so the blocks are separate from each other, using the
program genes only (fig2c_heatmap_search.py, 9 positive x 7 negative candidates:
programs with ANTXR2 >= 80th percentile and rho > 0.15 in every state, or
<= 40th and rho < 0, < 20% gene overlap with IFN-alpha / collagens). ANTXR2's
program-level standing in IBDverse fibroblasts (landscape_ref, by state):
  hallmark IFN-alpha response   rho +0.20 to +0.27, 91st-99th percentile (the 2a example)
  NABA collagens                rho -0.15 to  0.00, 13th-22nd (the pathway HFS was attributed to)
  hallmark coagulation          rho +0.22 to +0.24, >= 80th; its fibroblast genes (CFH, C1R,
                                CFD, GSN, A2M) are independent of the IFN genes (+0.02)
                                while forming as tight a block (+0.37 vs +0.38)
  hallmark cholesterol homeo.   rho -0.14 to -0.10,  7th-17th (--set four only)
The low side is one axis in these cells: every candidate negative co-varies
with collagens (EMT +0.28, TGF-beta +0.28, ECM regulators +0.24, myogenesis
+0.23, UPR +0.13); cholesterol is the most separate (+0.09) and its block the
weakest (+0.20). Hence two sets: --set three (IFN-alpha, collagens,
coagulation; Figure 2c) and --set four (adds cholesterol). Genes per program in
Figure 2c: 10 IFN-alpha, 7 collagens, 10 coagulation (user 2026-11-30, after
trying 10 each: collagens run out after one gene per collagen type, the 8th-10th
are sparse or go with coagulation and the collagen block drops from +0.36 to
+0.14). Earlier tries:
complement and IL-6/JAK/STAT3 as the second positive both lean on the IFN genes
(+0.11, +0.10).

Genes: per program, the N_PER genes most correlated with the rest of their own
program in these cells (item-rest rho, same estimator; the library's PC1
weights alone are not fibroblast-specific, e.g. complement's top weights are
myeloid genes that barely vary here, and a variance-share pick favours the most
highly expressed genes), among genes that clear the
landscape's expression floor, belong to none of the other programs shown, and
are the first of their paralog family (family(): COL6A1/COL6A2 -> COL6,
GBP2/GBP4 -> GBP, IFI44/IFI44L -> IFI; so the heatmap has no duplicate rows).
Order within a block: item-rest rho. The pick uses only the program's genes,
never ANTXR2, and is fixed before looking at the correlations.

Value: memento's noise-corrected correlation between two genes across cells,
pooled within donor x subtype groups (the landscape's estimator and settings:
ht_program_correlation with one-gene programs, scale=None): the raw register
(rho), not the matched-gene excess. Computed both ways (i as target, j as
program and back) and averaged; the diagonal is blank. ANTXR2's own row is
drawn as a strip above the square.

Population: IBDverse ileum, pooled fibroblasts, --state pooled (default: the
three states together; donors are disjoint across states and the groups stay
within donor) or normal (healthy only; too noisy at gene level, 867 cells).

    PYTHONPATH=<memento worktree> ANTXR2_LANDSCAPE_RUN=ref python scripts/fig2c_heatmap.py [--set three|four] [--n 10,7,10] [--recompute] [--state normal]
    -> /data/antxr2/fig2/panels/fig2c_heatmap.{svg,png} (default: three programs, 10 / 7 / 10 genes; Figure 2c)
       /data/antxr2/fig2/tables/2c_heatmap_pooled.{csv,json} (matrix; genes, counts)
       other sets / counts: suffixes _four, _n<k>
"""
import argparse
import json
import re
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap, Normalize

import fig2b_landscape as F      # house style
from fig2_fib_scatter import ACCENT

warnings.filterwarnings("ignore")
FIG = Path("/data/antxr2/fig2")
IFN, COL = ("hallmark:INTERFERON_ALPHA_RESPONSE", "IFN-α\nresponse"), ("matrisome:NABA_COLLAGENS", "collagens")
COAG, CHOL = ("hallmark:COAGULATION", "coagulation"), ("hallmark:CHOLESTEROL_HOMEOSTASIS", "cholesterol\nhomeostasis")
SETS = {"three": ([IFN, COL, COAG], {IFN[0]: 10, COL[0]: 7, COAG[0]: 10}),   # Figure 2c (user 2026-11-30)
        "four": ([IFN, COL, COAG, CHOL], 7)}      # (programs in display order, genes per program)
BLOCKS, N_PER = SETS["three"]                    # set in main()
CELLS = {"normal": ["fibroblast_pooled@normal"],
         "pooled": ["fibroblast_pooled@normal", "fibroblast_pooled@cd_uninflamed", "fibroblast_pooled@cd_inflamed"]}
VMAX = 0.4


def family(g):
    """Paralog family by name: COL6A1 -> COL6, HLA-B -> HLA, GBP4 -> GBP, IFI44L -> IFI;
    names that would shrink below 3 letters stay whole (C3, C1S, MX1)."""
    m = re.match(r"^(COL\d+)A\d+$", g)
    if m:
        return m.group(1)
    if g.startswith("HLA-"):
        return "HLA"
    f = re.sub(r"\d+[A-Z]?$", "", re.sub(r"(?<=\d)L$", "", g))
    return f if len(f) >= 3 else g


def item_rest(memento, M, a, progs, cands, genes, seed):
    """Each candidate's noise-corrected rho with the rest of its own program
    (the program's score with that gene's weight set to zero), in these cells."""
    cols, tg = {}, []
    for unit, gs in cands.items():
        w = M.weight_frame(progs, [unit], genes)[unit]
        for g in gs:
            cols[g] = w.where(w.index != g, 0.0)
            tg.append(g)
    W = pd.DataFrame(cols).fillna(0.0)
    r = memento.ht_program_correlation(a, W, tg, "condition", None, scale=None, num_boot=2, resample_cells=True,
                                       random_state=seed)
    e = r[(r.kind == "estimate") & (r.statistic == "coef")]
    e = e[e.program == e.target]
    return e.set_index("target").coef


def pick(cands, ir):
    sel, block, seen = [], [], set()
    for unit, lab in BLOCKS:
        k = 0
        for g in ir.reindex(cands[unit]).sort_values(ascending=False).index:
            if k == (N_PER[unit] if isinstance(N_PER, dict) else N_PER):
                break
            if family(g) in seen:
                continue
            sel.append(g)
            block.append(lab)
            seen.add(family(g))
            k += 1
    return sel, block


def compute(state, tag):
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
    members = {u: set(progs[u]["genes"]) for u, _ in BLOCKS}
    cands = {u: [g for g in progs[u]["genes"] if g in raw.index and raw[g] >= FILTER_MEAN_THRESH and g != TARGET
                 and not any(g in members[v] for v, _ in BLOCKS if v != u)] for u, _ in BLOCKS}
    a = M.memento_adata(X, o, genes)
    ir = item_rest(memento, M, a, progs, cands, genes, SEED)
    sel, block = pick(cands, ir)
    sel, block = [TARGET] + sel, ["ANTXR2"] + block
    W = pd.DataFrame(np.eye(len(sel)), index=sel, columns=sel)
    r = memento.ht_program_correlation(a, W, sel, "condition", None, scale=None, num_boot=2,
                                       resample_cells=True, random_state=SEED)
    e = r[(r.kind == "estimate") & (r.statistic == "coef")]
    m = e.pivot(index="target", columns="program", values="coef").reindex(index=sel, columns=sel)
    asym = np.nanmax(np.abs(m.values - m.values.T))
    m = (m + m.T) / 2
    m.to_csv(FIG / f"tables/2c_heatmap_{tag}.csv")
    meta = dict(state=state, cells=CELLS[state], n_cells=int(a.n_obs), n_donors=int(o.donor.nunique()),
                programs=[u for u, _ in BLOCKS], genes=sel, block=block, max_asymmetry=float(asym),
                raw_mean={g: float(raw[g]) for g in sel}, detection={g: float(det[g]) for g in sel},
                item_rest={g: float(ir[g]) for g in sel[1:]})
    (FIG / f"tables/2c_heatmap_{tag}.json").write_text(json.dumps(meta, indent=1))
    return m, meta


def load(tag):
    m = pd.read_csv(FIG / f"tables/2c_heatmap_{tag}.csv", index_col=0)
    return m, json.loads((FIG / f"tables/2c_heatmap_{tag}.json").read_text())


def summary(m, meta):
    b = pd.Series(meta["block"], index=meta["genes"])
    labs = [lab for _, lab in BLOCKS]
    rows = []
    for i in ["ANTXR2"] + labs:
        for j in labs:
            v = m.loc[b.index[b == i], b.index[b == j]].values
            v = v[np.triu_indices_from(v, 1)] if i == j else v.ravel()
            v = v[np.isfinite(v)]
            rows.append(dict(row=i.replace("\n", " "), col=j.replace("\n", " "), median=np.median(v), lo=v.min(),
                             hi=v.max()))
    return pd.DataFrame(rows)


def draw(m, meta, out):
    genes, block = meta["genes"][1:], meta["block"][1:]          # ANTXR2 goes in the strip
    n = len(genes)
    sq = m.loc[genes, genes].values.copy()
    np.fill_diagonal(sq, np.nan)
    strip = m.loc[["ANTXR2"], genes].values
    cuts = [i + 0.5 for i in range(n - 1) if block[i] != block[i + 1]]
    FW, FH, S, LEFT, BOT = 3.5, 3.55, 2.5, 0.6, 0.5         # inches
    cell = S / n
    fig = plt.figure(figsize=(FW, FH))
    ax = fig.add_axes([LEFT / FW, BOT / FH, S / FW, S / FH])
    top = BOT + S + 0.09                                   # strip sits one gap above the square
    axs = fig.add_axes([LEFT / FW, top / FH, S / FW, cell / FH])
    surf = ListedColormap([F.SURF])
    for a_, v in ((ax, sq), (axs, strip)):
        a_.imshow(np.clip(v, -VMAX, VMAX), cmap=F.DIV_EVEN, vmin=-VMAX, vmax=VMAX, interpolation="nearest",
                  aspect="auto")
        a_.imshow(np.where(np.isnan(v), 1.0, np.nan), cmap=surf, interpolation="nearest", aspect="auto")
        for c in cuts:
            a_.axvline(c, color=F.SURF, lw=2.2)
        a_.set_xticks([])
        for s_ in a_.spines.values():
            s_.set_visible(False)
    for c in cuts:
        ax.axhline(c, color=F.SURF, lw=2.2)
    ax.set_yticks(range(n))
    ax.set_yticklabels(genes, fontsize=5)
    ax.tick_params(length=0, pad=1.5)
    axs.set_yticks([0])
    axs.set_yticklabels(["ANTXR2"], fontsize=5.6, color=ACCENT, fontweight="bold")
    axs.tick_params(length=0, pad=3)
    axs.add_patch(plt.Rectangle((-0.5, -0.5), n, 1, fill=False, ec=ACCENT, lw=1.1, clip_on=False, zorder=5))
    # program labels above the strip, one bracket per block
    start = 0
    for i in range(1, n + 1):
        if i == n or block[i] != block[start]:
            axs.plot([start - 0.35, i - 0.65], [-1.0, -1.0], color=F.INK2, lw=0.6, clip_on=False)
            axs.text((start + i - 1) / 2, -1.35, block[start], ha="center", va="bottom", fontsize=5.6, color=F.INK,
                     linespacing=1.1)
            start = i
    cax = fig.add_axes([(LEFT + S * 0.2) / FW, 0.2 / FH, S * 0.6 / FW, 0.07 / FH])
    sm = matplotlib.cm.ScalarMappable(cmap=F.DIV_EVEN, norm=Normalize(-VMAX, VMAX))
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal", ticks=[-VMAX, -VMAX / 2, 0, VMAX / 2, VMAX])
    cb.ax.set_xticklabels([f"≤ −{VMAX:g}", f"−{VMAX / 2:g}", "0", f"+{VMAX / 2:g}", f"≥ +{VMAX:g}"], fontsize=5)
    cb.ax.tick_params(length=1.5, pad=1)
    cb.outline.set_visible(False)
    cb.ax.set_title("correlation between two genes (ρ)", fontsize=5.6, pad=2)
    fig.savefig(out.with_suffix(".svg"))
    fig.savefig(out, dpi=300)
    print(f"wrote {out}")


def main():
    global BLOCKS, N_PER
    ap = argparse.ArgumentParser()
    ap.add_argument("--state", default="pooled", choices=list(CELLS))
    ap.add_argument("--set", default="three", choices=list(SETS))
    ap.add_argument("--n", default=None, help="genes per program, one number or one per program (10,7,10)")
    ap.add_argument("--recompute", action="store_true")
    args = ap.parse_args()
    BLOCKS, N_PER = SETS[args.set]
    tag = args.state + ("" if args.set == "three" else f"_{args.set}")
    if args.n:
        ns = [int(x) for x in args.n.split(",")]
        N_PER = ns[0] if len(ns) == 1 else {u: k for (u, _), k in zip(BLOCKS, ns)}
        tag += "_n" + "-".join(map(str, ns))
    path = FIG / f"tables/2c_heatmap_{tag}.json"
    fresh = (path.exists() and json.loads(path.read_text()).get("programs") == [u for u, _ in BLOCKS]
             and len(json.loads(path.read_text())["genes"])
             == 1 + (sum(N_PER.values()) if isinstance(N_PER, dict) else N_PER * len(BLOCKS)))
    m, meta = compute(args.state, tag) if args.recompute or not fresh else load(tag)
    print(f"{tag}: {meta['n_cells']} cells, {meta['n_donors']} donors; max asymmetry {meta['max_asymmetry']:.4f}")
    print(summary(m, meta).round(2).to_string(index=False))
    print(" ".join(f"{g}({b.split(chr(10))[0]}, {meta['raw_mean'][g]:.2f})" for g, b in zip(meta["genes"], meta["block"])))
    suffix = tag.replace("pooled", "").replace("__", "_").strip("_")
    draw(m, meta, FIG / f"panels/fig2c_heatmap{'_' + suffix if suffix else ''}.png")


if __name__ == "__main__":
    main()
