"""Figure 2c program search (user 2026-11-30): which second positive and second negative
keep the heatmap blocks separate. Every candidate program gets its 7 item-rest genes (as in
fig2b_heatmap.py); one gene-gene matrix over all of them; between-block medians for every
set. ANTXR2 is in the matrix but not used to choose.

    PYTHONPATH=<memento worktree> ANTXR2_LANDSCAPE_RUN=ref python scripts/fig2b_heatmap_search.py
    -> /data/antxr2/fig2/tables/2b_heatmap_search_matrix.csv; tables printed
"""
import itertools, sys, warnings
sys.path.insert(0, "/home/ubuntu/Github/ANTXR2/scripts")
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, scipy.sparse as sp, memento
import program_landscape_ref_memento as M
from program_config import FILTER_MEAN_THRESH, SEED, TARGET
import fig2b_heatmap as H
progs, _, _ = M.setup()
parts = [M.load_cell(c, lean=True) for c in H.CELLS["pooled"]]
genes = parts[0][2]
X = sp.vstack([p[0] for p in parts]).tocsr()
o = pd.concat([p[1] for p in parts], ignore_index=True).assign(condition="fib")
raw = pd.Series(np.asarray(X.mean(0)).ravel(), index=genes)
a = M.memento_adata(X, o, genes)
IFN, COL = "hallmark:INTERFERON_ALPHA_RESPONSE", "matrisome:NABA_COLLAGENS"
POS = ["cytosig:IL10", "cytosig:LTA", "cytosig:OSM", "cytosig:TNFA", "cytosig:TWEAK", "hallmark:ALLOGRAFT_REJECTION",
       "hallmark:COAGULATION", "hallmark:COMPLEMENT", "hallmark:IL6_JAK_STAT3_SIGNALING"]
NEG = ["hallmark:CHOLESTEROL_HOMEOSTASIS", "hallmark:EPITHELIAL_MESENCHYMAL_TRANSITION", "hallmark:MYOGENESIS",
       "hallmark:UNFOLDED_PROTEIN_RESPONSE", "matrisome:NABA_CORE_MATRISOME", "matrisome:NABA_ECM_REGULATORS", "progeny:TGFb"]
fixed = set(progs[IFN]["genes"]) | set(progs[COL]["genes"])
def ok(g): return g in raw.index and raw[g] >= FILTER_MEAN_THRESH and g != TARGET
cands = {IFN: [g for g in progs[IFN]["genes"] if ok(g) and g not in progs[COL]["genes"]],
         COL: [g for g in progs[COL]["genes"] if ok(g) and g not in progs[IFN]["genes"]]}
for u in POS + NEG:
    cands[u] = [g for g in progs[u]["genes"] if ok(g) and g not in fixed]
# item-rest for every candidate gene of every program; columns keyed by (unit, gene)
cols, tg = {}, []
for u, gs in cands.items():
    w = M.weight_frame(progs, [u], genes)[u]
    for g in gs:
        cols[f"{u}|{g}"] = w.where(w.index != g, 0.0)
        tg.append(g)
W = pd.DataFrame(cols).fillna(0.0)
tg = sorted(set(tg))
r = memento.ht_program_correlation(a, W, tg, "condition", None, scale=None, num_boot=2, resample_cells=True, random_state=SEED)
e = r[(r.kind == "estimate") & (r.statistic == "coef")].copy()
e["unit"], e["g"] = e.program.str.split("|").str[0], e.program.str.split("|").str[1]
e = e[e.g == e.target]
picks = {}
for u in cands:
    ir = e[e.unit == u].set_index("g").coef.sort_values(ascending=False)
    sel, seen = [], set()
    for g in ir.index:
        if len(sel) == 7: break
        if H.family(g) in seen: continue
        sel.append(g); seen.add(H.family(g))
    picks[u] = sel
allg = [TARGET] + sorted(set(g for s in picks.values() for g in s))
Wg = pd.DataFrame(np.eye(len(allg)), index=allg, columns=allg)
r = memento.ht_program_correlation(a, Wg, allg, "condition", None, scale=None, num_boot=2, resample_cells=True, random_state=SEED)
m = r[(r.kind == "estimate") & (r.statistic == "coef")].pivot(index="target", columns="program", values="coef").reindex(index=allg, columns=allg)
m = (m + m.T) / 2
m.to_csv("/data/antxr2/fig2/tables/2b_heatmap_search_matrix.csv")
def med(A, B):
    v = m.loc[A, B].values
    v = v[np.triu_indices_from(v, 1)] if A == B else v.ravel()
    return float(np.nanmedian(v))
within = {u: med(picks[u], picks[u]) for u in picks}
ant = {u: float(np.nanmedian(m.loc[TARGET, picks[u]])) for u in picks}
print("program  within  ANTXR2  genes")
for u in picks: print(f"{u:45s} {within[u]:+.2f} {ant[u]:+.2f}  {' '.join(picks[u])}")
rows = []
for p, n in itertools.product(POS, NEG):
    if set(picks[p]) & set(picks[n]): continue
    blocks = [IFN, COL, p, n]
    btw = {f"{x.split(':')[1][:10]}x{y.split(':')[1][:10]}": med(picks[x], picks[y]) for x, y in itertools.combinations(blocks, 2)}
    rows.append(dict(pos=p, neg=n, max_abs_between=max(abs(v) for v in btw.values()), mean_abs_between=np.mean([abs(v) for v in btw.values()]),
                     min_within=min(within[b] for b in blocks), **{k: round(v, 3) for k, v in btw.items()} if False else {},
                     btw=" ".join(f"{v:+.2f}" for v in btw.values()), ant_pos=ant[p], ant_neg=ant[n]))
t = pd.DataFrame(rows).sort_values("max_abs_between")
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
print("between order: IFNxCOL IFNxPOS IFNxNEG COLxPOS COLxNEG POSxNEG")
print(t.round(3).head(25).to_string(index=False))
