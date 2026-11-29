"""Does the shared composition axis drive the IFN results? (STORY.md "Still owed" 2)

Random genes correlate positively with random positively weighted programs
(bracq_tests.py null): cells differ in the share of reads from long genes vs
mitochondrial / ribosomal genes. Two controls for the headline IFN couplings:

strat    Within each donor, split cells into tertiles of their long-gene share
         (reads from genes > 100 kb / all reads) and make the tertile the
         subtype stratum, so the axis cannot contribute to the pooled
         within-group correlation. Same for mito + ribo share. Re-estimate:
         - IBDverse fibroblasts (pooled), each state: one-sample rho and
           matched-gene excess, donor bootstrap;
         - prog/prec crypt OLFM4lo, top villus, stem MKI67: healthy vs CD
           inflamed (donor bootstrap, D1), rho and excess.
peer     Peer-relative state change (story A1): for the same three
         populations, healthy -> inflamed change in IFN coupling minus the
         median change over every program active in both states, from the
         same bootstrap draws; as is and long-gene stratified.
rank     Within-cell calibration from the landscape tables: each IFN
         program's percentile ranked among all active programs of that cell
         (IBDverse, GCA released and re-aligned, skin).

    -> /data/antxr2/shared_axis/{strat.csv, peer.csv, rank.csv}
Run from scripts/ with PYTHONPATH=<memento worktree> ANTXR2_LANDSCAPE_RUN=ref.
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import norm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import program_landscape_ref_memento as M          # noqa: E402
import program_landscape_ref as REF                # noqa: E402
from program_config import TARGET, SEED, OUT_DIR, gene_spans    # noqa: E402
import memento                                     # noqa: E402

OUT = Path("/data/antxr2/shared_axis")
OUT.mkdir(parents=True, exist_ok=True)
IFN5 = ["hallmark:INTERFERON_ALPHA_RESPONSE", "hallmark:INTERFERON_GAMMA_RESPONSE", "cytosig:IFN1",
        "cytosig:IFNG", "progeny:JAK-STAT"]
EPI = ["Enterocyte_progenitor_precursor_crypt_OLFM4lo", "Enterocyte_top_villus", "Enterocyte_stem_MKI67"]
FIB = "fibroblast_pooled"
STATES = ("normal", "cd_uninflamed", "cd_inflamed")


def axes(X, genes):
    """Per cell: long-gene share and mito + ribo share of raw reads."""
    span = gene_spans()
    s = genes.map(span).values.astype(float)
    tot = np.asarray(X.sum(1)).ravel()
    long_ = np.asarray(X[:, np.where(np.nan_to_num(s) > 1e5)[0]].sum(1)).ravel() / tot
    mr = genes.str.startswith("MT-") | genes.str.match(r"^RP[LS]\d")
    mr = np.asarray(X[:, np.where(mr)[0]].sum(1)).ravel() / tot
    return {"long_gene": long_, "mito_ribo": mr}


def tertile(v, donor):
    r = pd.Series(v).groupby(np.asarray(donor)).rank(pct=True).values
    return np.minimum((r * 3).astype(int), 2) + 1


def load(cells, units):
    progs = REF.load_programs()
    loaded = [M.load_cell(c, lean=True) for c in cells]
    anchors = {c: lo[3] for c, lo in zip(cells, loaded)}
    genes = loaded[0][2]
    X = sp.vstack([lo[0] for lo in loaded]).tocsr()
    obs = pd.concat([lo[1] for lo in loaded]).reset_index(drop=True)
    M._POP.clear()
    ax = axes(X, genes)
    need = set().union(*[set(progs[u]["genes"]) for u in units]) | {TARGET} | set().union(*map(set, anchors.values()))
    keep = np.where(genes.isin(need))[0]
    return X[:, keep], obs, genes[keep], anchors, ax, progs


def weights(progs, units, genes):
    gset = set(genes)
    return pd.DataFrame({u: pd.Series({g: v / s for g, v, s in zip(progs[u]["genes"], progs[u]["pc1"], progs[u]["s_ref"])
                                       if g in gset}) for u in units}).fillna(0.0)


def run(a, W, anchors, contrast, boot, draws=False):
    return memento.ht_program_correlation(a, W, [TARGET], "condition", "donor", contrast=contrast,
                                          references=anchors, scale=None, num_boot=boot, resample_cells=False,
                                          random_state=SEED, backend="gpu", return_draws=draws)


def cmd_strat(args):
    rows = []
    jobs = [([f"{FIB}@{s}"], None) for s in STATES] + \
           [([f"{p}@normal", f"{p}@cd_inflamed"], True) for p in EPI]
    for cells, contrast in jobs:
        X, obs, genes, anchors, ax, progs = load(cells, IFN5)
        W = weights(progs, IFN5, genes)
        print(cells, {k: round(float(np.median(v)), 3) for k, v in ax.items()}, flush=True)
        for tag in ("as_is", "long_gene", "mito_ribo"):
            o = obs if tag == "as_is" else obs.assign(fine=obs.fine.astype(str) + "_t" +
                                                      tertile(ax[tag], obs.donor).astype(str))
            a = M.memento_adata(X, o, genes)
            r = run(a, W, anchors, (cells[-1], cells[0]) if contrast else None, args.boot)
            e = r[r.kind == "estimate"]
            for c in cells:
                for u in IFN5:
                    q = e[(e.condition == c) & (e.program == u)].set_index("statistic")
                    rows.append(dict(cell=c, analysis=tag, program=u, kind="estimate", rho=q.coef["coef"],
                                     rho_p=q.pval["coef"], excess=q.coef["excess"], excess_p=q.pval["excess"]))
            if contrast:
                k = r[r.kind == "contrast"]
                for u in IFN5:
                    q = k[k.program == u].set_index("statistic")
                    rows.append(dict(cell=f"{cells[-1]} - {cells[0]}", analysis=tag, program=u, kind="contrast",
                                     rho=q.coef["coef"], rho_p=q.pval["coef"], excess=q.coef["excess"],
                                     excess_p=q.pval["excess"]))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "strat.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 300)
    print(t.round(3).to_string(index=False))


def cmd_peer(args):
    rows = []
    L = pd.read_csv(OUT_DIR / "landscape_ref" / "coupling.csv")
    L = L[(L.scheme == "pc1") & (L.activity_sd >= 0.2)]
    for p in EPI:
        cells = [f"{p}@normal", f"{p}@cd_inflamed"]
        act = set(L[L.cell == cells[0]].unit) & set(L[L.cell == cells[1]].unit)
        units = sorted(act)
        X, obs, genes, anchors, ax, progs = load(cells, units)
        W = weights(progs, units, genes)
        for tag in ("as_is", "long_gene"):
            o = obs if tag == "as_is" else obs.assign(fine=obs.fine.astype(str) + "_t" +
                                                      tertile(ax[tag], obs.donor).astype(str))
            a = M.memento_adata(X, o, genes)
            r, dr = run(a, W, anchors, None, args.boot, draws=True)
            cols = list(W.columns)
            for stat in ("coef", "excess"):
                d = dr[(cells[1], stat)][:, :, 0] - dr[(cells[0], stat)][:, :, 0]     # (1+B, P)
                med = np.nanmedian(d, axis=1)
                for u in IFN5:
                    if u not in cols:
                        continue
                    rel = d[:, cols.index(u)] - med
                    se = np.nanstd(rel[1:], ddof=1)
                    rows.append(dict(population=p, analysis=tag, stat="rho" if stat == "coef" else "excess",
                                     program=u, n_programs=len(cols), delta=d[0, cols.index(u)],
                                     median_delta_all=med[0], peer_relative=rel[0], se=se,
                                     p=2 * norm.sf(abs(rel[0] / se)),
                                     pct_of_all=(d[0] < d[0, cols.index(u)]).mean() * 100))
            print(p, tag, "done", flush=True)
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "peer.csv", index=False)
    pd.set_option("display.width", 250)
    print(t.round(3).to_string(index=False))


def cmd_rank(args):
    rows = []
    for run_, label in (("landscape_ref", "IBDverse"), ("landscape_gca_ref", "GCA released"),
                        ("landscape_gca_re_ref", "GCA re-aligned"), ("landscape_skin_ref", "skin")):
        L = pd.read_csv(OUT_DIR / run_ / "coupling.csv")
        L = L[(L.scheme == "pc1") & (L.activity_sd >= 0.2) & ~L.unit.str.startswith("collectri:")]
        for c, x in L.groupby("cell"):
            for u in IFN5:
                if u not in set(x.unit):
                    continue
                v = x.set_index("unit").pct
                rows.append(dict(dataset=label, cell=c, program=u, pct=v[u], cell_median_pct=v.median(),
                                 rank_within_cell=(v < v[u]).mean() * 100, n_programs=len(v)))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "rank.csv", index=False)
    s = t.groupby(["dataset", "cell"]).agg(median_pct=("pct", "median"), cell_median=("cell_median_pct", "first"),
                                           ifn_rank_within_cell=("rank_within_cell", "median"),
                                           n=("n_programs", "first")).round(1)
    pd.set_option("display.max_rows", 200)
    print(s[s.index.get_level_values(1).str.contains("Enterocyte|fibroblast|TA@")].to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    for n in ("strat", "peer", "rank"):
        sub.add_parser(n).add_argument("--boot", type=int, default=2000)
    a = ap.parse_args()
    {"strat": cmd_strat, "peer": cmd_peer, "rank": cmd_rank}[a.cmd](a)
