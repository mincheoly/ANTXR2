"""Story A2 item 1: rank modules, not redundant programs, across fibroblast datasets.

Modules: the 118 non-TF programs clustered by how their activity scores move
together in IBDverse fibroblasts (pooled, all states): noise-corrected
correlation of program scores (landscape PC1 weights), pooled within donor x
state groups; average linkage on 1 - r, cut at r = 0.5. Fixed before any
module-level percentile was looked at.

Per dataset, a module's value = mean of its member programs' matched-gene
percentiles (IBDverse: mean over states where active, >= 2 of 3; others: the
single healthy cell). A module enters a pair if >= half its members are
active in both datasets.

Pre-specified bar (2026-11-29, written before the ranks were computed): the
IFN module (the one holding hallmark IFN-alpha response) ranks in the top 3 of
all modules by min(value A, value B) in BOTH pairs -- IBDverse x GCA
re-aligned and IBDverse x dermal atlas -- with permutation p < 0.05 in each
(10,000 shuffles of dataset B's program percentiles; p = share of shuffles in
which the IFN module ranks at least as high).

    -> /data/antxr2/fig2/tables/2_modules.csv, 2_module_ranks.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

import program_landscape as PL
import program_landscape_ref as REF
from program_config import OUT_DIR
from program_scores import Q

FIG = Path("/data/antxr2/fig2/tables")
SD_MIN = 0.2
CUT_R = float(__import__("os").environ.get("MODULE_CUT_R", 0.5))   # 0.5 is the pre-specified cut
IFN_ANCHOR = "hallmark:INTERFERON_ALPHA_RESPONSE"
PAIRS = [("landscape_gca_re_ref", "GCA re-aligned"), ("landscape_skin_ref", "dermal atlas")]
N_PERM = 10_000


def score_corr(units, progs):
    X, Y, sf, obs, genes, groups = PL.load_population("fibroblast (pooled)")
    gpos = pd.Series(np.arange(len(genes)), index=genes)
    rr, cc, vv = [], [], []
    for k, u in enumerate(units):
        p = progs[u]
        m = np.isin(p["genes"], genes)
        rr.append(gpos[p["genes"][m]].values); cc.append(np.full(m.sum(), k)); vv.append(p["pc1"][m] / p["s_ref"][m])
    W = sp.csr_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))), shape=(len(genes), len(units)))
    C = np.zeros((len(units), len(units)))
    for rows in groups.rows:
        S = np.asarray((Y[rows] @ W).todense())
        S -= S.mean(0)
        z = np.asarray(X[rows].T @ (1.0 / sf[rows] ** 2)).ravel()          # per gene sum x / sf^2
        noise = (W.T @ sp.diags(z) @ W).toarray() * (1 - Q)
        C += S.T @ S - noise
    d = np.sqrt(np.clip(np.diag(C), 1e-12, None))
    return C / np.outer(d, d)


def pct_table(run, pop, min_states):
    L = pd.read_csv(OUT_DIR / run / "coupling.csv")
    L = L[(L.scheme == "pc1") & (L.population == pop) & (L.activity_sd >= SD_MIN)]
    g = L.groupby("unit").pct.agg(["mean", "size"])
    return g.loc[g["size"] >= min_states, "mean"]


def module_values(pct, mod):
    m = pd.DataFrame({"pct": pct, "module": mod.reindex(pct.index)}).dropna()
    return m.groupby("module").pct.mean(), m.groupby("module").size()


def main():
    progs = REF.load_programs()
    units = sorted(u for u in progs if not u.startswith("collectri:"))
    R = score_corr(units, progs)
    D = np.clip(1 - R, 0, 2)
    np.fill_diagonal(D, 0)
    lab = fcluster(linkage(squareform((D + D.T) / 2, checks=False), "average"), 1 - CUT_R, "distance")
    mod = pd.Series(lab, index=units, name="module")
    size = mod.value_counts()
    ifn_mod = mod[IFN_ANCHOR]
    members = mod[mod == ifn_mod].index.tolist()
    print(f"{len(units)} programs -> {mod.nunique()} modules ({(size > 1).sum()} with > 1 member); "
          f"IFN module {ifn_mod}: {members}")
    pd.DataFrame({"unit": units, "module": lab}).to_csv(FIG / ("2_modules.csv" if CUT_R == 0.5 else f"2_modules_cut{CUT_R}.csv"), index=False)
    A = pct_table("landscape_ref", "fibroblast (pooled)", 2)
    rng = np.random.default_rng(0)
    out = []
    for run, name in PAIRS:
        B = pct_table(run, "fibroblast (pooled)", 1)
        common = A.index.intersection(B.index)
        a, na = module_values(A[common], mod)
        b, nb = module_values(B[common], mod)
        full = size.reindex(a.index)
        ok = (na >= np.ceil(full / 2)).values
        a, b = a[ok], b[ok]
        lo = np.minimum(a, b)
        rank = lo.rank(ascending=False, method="min")
        obs_rank = rank[ifn_mod]
        # permutation: shuffle B's program percentiles across programs
        Bv = B[common].values
        hits = 0
        for _ in range(N_PERM):
            bp, _n = module_values(pd.Series(rng.permutation(Bv), index=common), mod)
            bp = bp.reindex(a.index)
            r = np.minimum(a, bp).rank(ascending=False, method="min")
            hits += r[ifn_mod] <= obs_rank
        for m_ in lo.sort_values(ascending=False).index:
            out.append(dict(pair=f"IBDverse x {name}", module=m_, rank=int(rank[m_]), n_modules=len(lo),
                            n_members=int(size[m_]), value_ibdverse=a[m_], value_b=b[m_], min_value=lo[m_],
                            members="; ".join(mod[mod == m_].index), ifn=m_ == ifn_mod,
                            perm_p=(hits + 1) / (N_PERM + 1) if m_ == ifn_mod else np.nan))
        print(f"IBDverse x {name}: {len(lo)} modules; IFN module rank {int(obs_rank)}, "
              f"min value {lo[ifn_mod]:.1f}, permutation p {(hits + 1) / (N_PERM + 1):.4f}")
    t = pd.DataFrame(out)
    t.to_csv(FIG / ("2_module_ranks.csv" if CUT_R == 0.5 else f"2_module_ranks_cut{CUT_R}.csv"), index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 120)
    print(t.groupby("pair").head(6)[["pair", "rank", "n_modules", "n_members", "value_ibdverse", "value_b",
                                     "members"]].round(1).to_string(index=False))
    met = all(t[t.ifn & (t.pair == f"IBDverse x {n}")].iloc[0]["rank"] <= 3 and
              t[t.ifn & (t.pair == f"IBDverse x {n}")].iloc[0]["perm_p"] < 0.05 for _, n in PAIRS)
    print("pre-specified bar met:", met)


if __name__ == "__main__":
    main()
