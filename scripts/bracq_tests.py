"""Bracq / growth-axis tests that the memento adapter cannot run as is
(test plan for A8 / A9, fixed 2026-11-29 before any test was run:
`git show acc0062:story/STORY.md`, "Test plan for A8 / A9"; results in
notes/evidence/growth_axis_bracq.md).
Tests 1-3 use program_landscape_ref_memento.py (estimate, compare); test 4
reads the existing three-state runs. This script covers:

robust   test 5: Bracq's WNT_output set in LGR5hi stem cells, all states,
         full / without LGR5 / each gene left out (landscape PC1 weights with
         the dropped gene zeroed). One-sample rho and matched-gene excess,
         donor bootstrap and cells within donor strata, plus the percentile
         among the cell's 200 anchors.
growth   test 6 (A8): in prog/prec crypt OLFM4lo, top villus and stem MKI67,
         healthy vs CD inflamed (donor bootstrap, D1): IFN coupling as is and
         with cells stratified into within-donor growth-score tertiles
         (E2F + MYC V1, each in reference SD units); plus the partial
         correlation rho(ANTXR2, IFN | growth) from the same draws.
fetal    test 7 (A9b): GCA fetal small-intestine epithelium from the
         re-aligned intron-inclusive counts (GeneFull_Ex50pAS). Extracts the
         cells, scores the panel the landscape way (IBDverse weights, sigma
         and reference SDs; 200 span-matched anchors per population), applies
         the gate (ANTXR2 raw mean >= 0.07; YAP_fetal activity SD >= 0.2) and
         runs the one-sample and matched-gene tests where it passes.

Outputs go to /data/antxr2/bracq/. Run from scripts/ with
PYTHONPATH=/home/ubuntu/Github/memento-program-correlation ANTXR2_LANDSCAPE_RUN=ref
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
import program_landscape as PL                     # noqa: E402
from program_config import (TARGET, SEED, FILTER_MEAN_THRESH, N_ANCHORS, gene_spans,  # noqa: E402
                            LANDSCAPE_OUT)
from program_scores import size_factors, make_groups, gene_stats, group_stats, Q  # noqa: E402
import memento                                     # noqa: E402

OUT = Path("/data/antxr2/bracq")
OUT.mkdir(parents=True, exist_ok=True)
STATES = ("normal", "cd_uninflamed", "cd_inflamed")
IFN5 = ["hallmark:INTERFERON_ALPHA_RESPONSE", "hallmark:INTERFERON_GAMMA_RESPONSE", "cytosig:IFN1",
        "cytosig:IFNG", "progeny:JAK-STAT"]
GROWTH = ["hallmark:E2F_TARGETS", "hallmark:MYC_TARGETS_V1"]
PANEL = (["bracq:WNT_output", "hallmark:WNT_BETA_CATENIN_SIGNALING", "bracq:YAP_fetal", "collectri:TEAD1",
          "progeny:WNT", "cytosig:WNT3A", "collectri:TCF7L2", "collectri:LEF1", "collectri:TCF7",
          "collectri:CTNNB1", "hallmark:E2F_TARGETS", "hallmark:MYC_TARGETS_V1",
          "hallmark:MTORC1_SIGNALING", "hallmark:G2M_CHECKPOINT"] + IFN5)


# ------------------------------------------------------------------ shared

def weight_cols(progs, cols, genes):
    """cols: name -> (program, genes to drop). Returns genes x cols of v / s_ref."""
    gset = set(genes)
    rows = {}
    for name, (u, drop) in cols.items():
        p = progs[u]
        rows[name] = pd.Series({g: v / s for g, v, s in zip(p["genes"], p["pc1"], p["s_ref"])
                                if g in gset and g not in drop})
    return pd.DataFrame(rows).fillna(0.0)


def trim(X, genes, keep_genes):
    keep = np.where(genes.isin(set(keep_genes)))[0]
    return X[:, keep], genes[keep]


def corr(a, W, conds, mode, anchors, contrast=None, boot=2000, draws=False):
    return memento.ht_program_correlation(
        a, W, [TARGET], "condition", None if mode == "cells" else "donor", contrast=contrast,
        references=anchors, scale=None, num_boot=boot, resample_cells=mode != "donors",
        random_state=SEED, backend="gpu", return_draws=draws)


def anchor_pct(a, W, anchors):
    """ANTXR2's percentile among its anchors' observed correlations, per condition x program."""
    allanc = sorted(set().union(*map(set, anchors.values())))
    ra = memento.ht_program_correlation(a, W, allanc + [TARGET], "condition", "donor", num_boot=2,
                                        random_state=SEED, backend="gpu")
    e = ra[(ra.kind == "estimate") & (ra.statistic == "coef")]
    out = {}
    for (c, prog), d in e.groupby(["condition", "program"]):
        d = d.set_index("target").coef
        anc = d.reindex(anchors[c]).dropna()
        out[(c, prog)] = (anc < d[TARGET]).mean() * 100 if len(anc) else np.nan
    return out


def tidy(r):
    e = r[r.kind == "estimate"].pivot_table(index=["condition", "program"], columns="statistic",
                                            values=["coef", "se", "pval"])
    e.columns = [f"{a}_{b}" for a, b in e.columns]
    return e.rename(columns={"coef_coef": "rho", "se_coef": "rho_se", "pval_coef": "rho_p",
                             "coef_excess": "excess", "se_excess": "excess_se",
                             "pval_excess": "excess_p"}).reset_index()


# ------------------------------------------------------------------ test 5

def cmd_robust(args):
    progs = REF.load_programs()
    pop = "Enterocyte_stem_OLFM4lo_LGR5hi"
    cells = [f"{pop}@{s}" for s in STATES]
    loaded = [M.load_cell(c, lean=True) for c in cells]
    genes = loaded[0][2]
    anchors = {c: lo[3] for c, lo in zip(cells, loaded)}
    B = list(progs["bracq:WNT_output"]["genes"])
    cols = {"full": ("bracq:WNT_output", ()), "no_LGR5": ("bracq:WNT_output", ("LGR5",))}
    cols.update({f"drop_{g}": ("bracq:WNT_output", (g,)) for g in B if g != "LGR5"})
    need = set(B) | {TARGET} | set().union(*map(set, anchors.values()))
    Xs = []
    for X, _, g, _ in loaded:
        Xt, gt = trim(X, g, need)
        Xs.append(Xt)
    genes = gt
    M._POP.clear()
    W = weight_cols(progs, cols, genes)
    a = M.memento_adata(sp.vstack(Xs), pd.concat([lo[1] for lo in loaded]), genes)
    pct = anchor_pct(a, W, anchors)
    res = []
    for mode in ("donors", "cells"):
        t = tidy(corr(a, W, cells, mode, anchors, boot=args.boot))
        t["mode"] = mode
        res.append(t)
    t = pd.concat(res)
    t["pct"] = [pct[(c, p)] for c, p in zip(t.condition, t.program)]
    t["state"] = t.condition.str.split("@").str[1]
    # the full set must reproduce the landscape's rho
    L = pd.read_csv(LANDSCAPE_OUT / "coupling.csv")
    L = L[(L.scheme == "pc1") & (L.unit == "bracq:WNT_output") & L.cell.isin(cells)].set_index("cell").rho
    f = t[(t.program == "full") & (t["mode"] == "donors")].set_index("condition").rho
    assert np.allclose(f.reindex(L.index), L, atol=1e-4), (f, L)
    t.to_csv(OUT / "test5_robust.csv", index=False)
    show = t.pivot_table(index="program", columns=["mode", "state"], values=["excess", "excess_p"])
    print(t[t["mode"] == "donors"].pivot_table(index="program", columns="state",
                                               values=["rho", "excess", "excess_p", "pct"]).round(3).to_string())
    print(t[t["mode"] == "cells"].pivot_table(index="program", columns="state",
                                              values=["excess_p"]).round(4).to_string())


# ------------------------------------------------------------------ test 6

def noise_corr(Xn, X, msf, groups_rows, w1, w2):
    """Noise-corrected correlation of two scores (Xn @ w), pooled within groups.
    Poisson-type noise enters the variances and, for shared genes, the covariance."""
    s1, s2 = Xn @ w1, Xn @ w2
    v1 = v2 = c12 = 0.0
    n = 0
    for rows in groups_rows:
        a, b = s1[rows] - s1[rows].mean(), s2[rows] - s2[rows].mean()
        z = np.asarray(X[rows].T @ (1.0 / msf[rows] ** 2)).ravel()       # sum x / sf^2 per gene
        v1 += (a ** 2).sum() - (1 - Q) * (w1 ** 2) @ z
        v2 += (b ** 2).sum() - (1 - Q) * (w2 ** 2) @ z
        c12 += (a * b).sum() - (1 - Q) * (w1 * w2) @ z
        n += len(rows)
    return c12 / np.sqrt(v1 * v2)


def cmd_growth(args):
    progs = REF.load_programs()
    pops = ["Enterocyte_progenitor_precursor_crypt_OLFM4lo", "Enterocyte_top_villus", "Enterocyte_stem_MKI67"]
    rows_out, part_out = [], []
    for pop in pops:
        cells = [f"{pop}@normal", f"{pop}@cd_inflamed"]
        loaded = [M.load_cell(c, lean=True) for c in cells]
        anchors = {c: lo[3] for c, lo in zip(cells, loaded)}
        genes0 = loaded[0][2]
        pg = set().union(*[set(progs[u]["genes"]) for u in IFN5 + GROWTH])
        need = pg | {TARGET} | set().union(*map(set, anchors.values()))
        Xs = []
        for X, _, g, _ in loaded:
            Xt, gt = trim(X, g, need)
            Xs.append(Xt)
        genes = gt
        M._POP.clear()
        X = sp.vstack(Xs).tocsr()
        obs = pd.concat([lo[1] for lo in loaded]).reset_index(drop=True)
        W = weight_cols(progs, {u: (u, ()) for u in IFN5 + GROWTH}, genes)
        # composite growth score: E2F + MYC V1, each in its reference SD units
        W["growth"] = sum(W[u] / progs[u]["sigma_pc1"] for u in GROWTH)
        ov = {u: len(set(progs[u]["genes"]) & (set(progs[GROWTH[0]]["genes"]) | set(progs[GROWTH[1]]["genes"])))
              for u in IFN5}
        print(pop, "IFN genes shared with the growth score:", ov, flush=True)
        msf = obs.memento_size_factor.values
        Xn = (sp.diags(1 / msf) @ X).tocsr()
        Wg = W.reindex(genes).fillna(0.0)
        g = Xn @ Wg["growth"].values
        # within-donor tertiles (each donor sits in one state)
        rk = pd.Series(g).groupby(obs.donor.values).rank(pct=True).values
        tert = np.minimum((rk * 3).astype(int), 2) + 1
        base = M.memento_adata(X, obs, genes)
        strat = M.memento_adata(X, obs.assign(fine=obs.fine.astype(str) + "_g" + tert.astype(str)), genes)
        for tag, a in (("as_is", base), ("growth_tertile", strat)):
            r, dr = corr(a, W, cells, "donors", anchors, contrast=(cells[1], cells[0]), boot=args.boot, draws=True)
            e = tidy(r)
            c = r[(r.kind == "contrast")].pivot_table(index="program", columns="statistic",
                                                      values=["coef", "pval"])
            c.columns = [f"d_{a_}_{b_}" for a_, b_ in c.columns]
            for u in list(W.columns):
                d = dict(population=pop, analysis=tag, program=u)
                for cc, s in zip(cells, ("H", "I")):
                    x = e[(e.condition == cc) & (e.program == u)].iloc[0]
                    d.update({f"rho_{s}": x.rho, f"excess_{s}": x.excess, f"rho_p_{s}": x.rho_p})
                d.update(d_rho=c.loc[u, "d_coef_coef"], d_rho_p=c.loc[u, "d_pval_coef"],
                         d_excess=c.loc[u, "d_coef_excess"], d_excess_p=c.loc[u, "d_pval_excess"])
                rows_out.append(d)
            if tag != "as_is":
                continue
            # partial correlation, IFN given growth, from the same draws (score-score r observed)
            cols = list(W.columns)
            for u in IFN5:
                pr = {}
                for cc, s in zip(cells, ("H", "I")):
                    sel = (obs.condition == cc).values
                    gidx = [np.where(sel & (obs.donor == dn).values)[0] for dn in obs.donor[sel].unique()]
                    r_ig = noise_corr(Xn, X, msf, gidx, Wg[u].values, Wg["growth"].values)
                    dd = dr[(cc, "coef")][:, :, 0]
                    rai, rag = dd[:, cols.index(u)], dd[:, cols.index("growth")]
                    pr[s] = (rai - rag * r_ig) / np.sqrt((1 - rag ** 2) * (1 - r_ig ** 2))
                    part_out.append(dict(population=pop, program=u, state=s, r_ifn_growth=r_ig,
                                         rho_A_ifn=rai[0], rho_A_growth=rag[0], partial=pr[s][0],
                                         partial_se=np.nanstd(pr[s][1:], ddof=1)))
                diff = pr["I"] - pr["H"]
                part_out.append(dict(population=pop, program=u, state="I-H", partial=diff[0],
                                     partial_se=np.nanstd(diff[1:], ddof=1),
                                     p=2 * norm.sf(abs(diff[0] / np.nanstd(diff[1:], ddof=1)))))
    t = pd.DataFrame(rows_out)
    t.to_csv(OUT / "test6_growth.csv", index=False)
    pt = pd.DataFrame(part_out)
    pt.to_csv(OUT / "test6_partial.csv", index=False)
    pd.set_option("display.width", 250)
    print(t.round(3).to_string(index=False))
    print(pt.round(3).to_string(index=False))


# ------------------------------------------------------------------ test 7

REALIGN = Path("/data/antxr2/realign")
FETAL_NPZ = OUT / "fetal_si_epithelium.npz"


def cmd_fetal_extract(args):
    o = pd.read_parquet(OUT / "gca_obs.parquet")
    fetal = o.age_unified.astype(str).str.contains("trimester")
    si = o.organ_unified.astype(str).isin(["ileum", "duodenum", "jejunum", "small intestine"])
    o = o[fetal & si & (o.level_1_annot == "Epithelial")]
    span = pd.read_csv("/data/antxr2/annotation/gene_span.csv")
    sym = span.drop_duplicates("gene_id").set_index("gene_id").gene_name
    Xs, obs_rows = [], []
    genes = None
    for s in sorted(o.sampleID.astype(str).unique()):
        f = REALIGN / "libs" / f"{s}.npz"
        if not f.exists():
            continue
        z = np.load(f, allow_pickle=True)
        k = "GeneFull_Ex50pAS"
        X = sp.csr_matrix((z[f"{k}_data"], z[f"{k}_indices"], z[f"{k}_indptr"]), shape=tuple(z["shape"]))
        g = z["genes"].astype(str)
        genes = g if genes is None else genes
        assert (g == genes).all()
        idx = pd.Index([f"{b}-{s}" for b in z["barcodes"].astype(str)])
        sub = o[o.sampleID.astype(str) == s]
        hit = idx.get_indexer(sub.index)
        print(s, f"{(hit >= 0).sum()} of {len(sub)} cells matched", flush=True)
        ok = hit >= 0
        Xs.append(X[hit[ok]].astype(np.float32))
        obs_rows.append(sub[ok])
    X = sp.vstack(Xs).tocsr()
    obs = pd.concat(obs_rows)
    names = pd.Index([sym.get(x, x) for x in genes])
    keep = ~names.duplicated()
    X, names = X[:, np.where(keep)[0]], names[keep]
    np.savez(FETAL_NPZ, data=X.data, indices=X.indices, indptr=X.indptr, shape=X.shape,
             genes=np.asarray(names, str),
             **{k: np.asarray(obs[c].astype(str).values, dtype=str) for k, c in
                (("donor", "donorID_unified"), ("fine", "level_3_annot"), ("study", "study"),
                 ("age", "age_unified"), ("sample", "sampleID"), ("region", "organ_unified"))})
    print(f"{X.shape[0]} cells, {obs.donorID_unified.nunique()} donors -> {FETAL_NPZ}")


def cmd_fetal(args):
    z = np.load(FETAL_NPZ, allow_pickle=False)
    Xall = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))
    genes = pd.Index(z["genes"].astype(str))
    obs_all = pd.DataFrame({k: z[k].astype(str) for k in ("donor", "fine", "study", "age", "sample", "region")})
    progs = REF.load_programs()
    units = [u for u in PANEL if u in progs]
    span = np.log10(gene_spans())
    gate, res = [], []
    for pop, n_pop in obs_all.fine.value_counts().items():
        rows = np.where(obs_all.fine.values == pop)[0]
        X, obs = Xall[rows], obs_all.iloc[rows].reset_index(drop=True)
        obs["cell_type"], obs["mat_bin"] = pop, ""
        groups = make_groups(obs, "fine", {pop: 100})
        nd = groups.donor.nunique()
        rec = dict(population=pop, n_cells=n_pop, n_donors_100=nd)
        if nd < 10:
            gate.append(dict(rec, reason="< 10 donors with a 100-cell group"))
            continue
        sf = size_factors(X, genes)
        Y = (sp.diags(1 / sf) @ X).tocsr().astype(np.float32)
        gr = np.concatenate(groups.rows.values)
        raw_mean, det = gene_stats(X, gr)
        scale = float(Y[gr].sum()) / len(gr) / 1e4
        tix = genes.get_loc(TARGET)
        rec.update(antxr2_raw_mean=raw_mean[tix], antxr2_det=det[tix], scale=scale)
        # activity SD and rho for the panel, the landscape way
        gpos = pd.Series(np.arange(len(genes)), index=genes)
        feats = {pop: pd.DataFrame({"log10_mean": np.log10(raw_mean + 1e-6), "det": det}, index=genes)}
        cand = [set(genes[raw_mean >= REF.LOW_FLOOR])]
        anchors, n_cand = PL.span_matched(feats, cand, span, N_ANCHORS)
        T = gpos[[TARGET] + anchors].values
        rr, cc, vv, sig = [], [], [], []
        for k, u in enumerate(units):
            p = progs[u]
            m = [g in gpos.index for g in p["genes"]]
            rr.append(gpos[p["genes"][m]].values)
            cc.append(np.full(sum(m), k))
            vv.append(p["pc1"][m] / (p["s_ref"][m] * scale))
            sig.append(p["sigma_pc1"])
        Wm = sp.csr_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))),
                           shape=(len(genes), len(units)))
        (n, s_sum, s_sq, s_noise), (t_sum, t_sq, t_noise), ST = group_stats(X, Y, sf, groups, Wm, T)
        N = n.sum()
        vs = (s_sq - s_sum ** 2 / n[:, None] - s_noise).sum(0) / N
        vt = (t_sq - t_sum ** 2 / n[:, None] - t_noise).sum(0) / N
        cov = (ST - s_sum[:, :, None] * t_sum[:, None, :] / n[:, None, None]).sum(0) / N
        with np.errstate(invalid="ignore", divide="ignore"):
            rho = cov / (np.sqrt(np.clip(vs, 1e-30, None))[:, None] * np.sqrt(np.where(vt > 0, vt, np.nan))[None, :])
        act = np.sqrt(np.clip(vs, 0, None)) / np.array(sig)
        member = np.array([[g in set(progs[u]["genes_all"]) for g in [TARGET] + anchors] for u in units])
        rho = np.where(member, np.nan, rho)
        pct = np.nansum(rho[:, 1:] < rho[:, :1], 1) / np.isfinite(rho[:, 1:]).sum(1) * 100
        for k, u in enumerate(units):
            gate.append(dict(rec, unit=u, activity_sd=act[k], rho=rho[k, 0], pct=pct[k]))
        passes = raw_mean[tix] >= FILTER_MEAN_THRESH
        print(f"{pop}: {n_pop} cells, {nd} donors, ANTXR2 raw mean {raw_mean[tix]:.3f}, "
              f"YAP_fetal activity SD {act[units.index('bracq:YAP_fetal')]:.2f}", flush=True)
        if not passes:
            continue
        # tests 1-2 through memento (rho register), both modes
        need = set().union(*[set(progs[u]["genes"]) for u in units]) | {TARGET} | set(anchors)
        Xt, gt = trim(X, genes, need)
        o = pd.DataFrame({"donor": obs.donor.values[gr], "fine": obs.fine.values[gr], "condition": pop,
                          "memento_size_factor": sf[gr] * scale})
        a = M.memento_adata(Xt[gr], o, gt)
        W = weight_cols(progs, {u: (u, ()) for u in units}, gt)
        for mode in ("donors", "cells"):
            t = tidy(corr(a, W, [pop], mode, {pop: anchors}, boot=args.boot))
            t["mode"], t["population"] = mode, pop
            res.append(t)
    G = pd.DataFrame(gate)
    G.to_csv(OUT / "test7_fetal_gate.csv", index=False)
    if res:
        R = pd.concat(res)
        R = R.merge(G[["population", "unit", "activity_sd", "pct"]].rename(columns={"unit": "program"}),
                    on=["population", "program"], how="left")
        R.to_csv(OUT / "test7_fetal_tests.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 400)
    print(G.round(3).to_string(index=False))


# ------------------------------------------------------------------ all genes

WNT_SETS = ["bracq:WNT_output", "hallmark:WNT_BETA_CATENIN_SIGNALING", "progeny:WNT", "cytosig:WNT3A",
            "collectri:TCF7L2"]


def cmd_genes(args):
    """Noise-corrected correlation of EVERY gene above the floor (raw mean >= 0.07)
    with the Wnt sets, pooled within donor groups, the landscape estimator
    (PC1 weights). Members of a set are not scored against it. Marks ANTXR2 and
    its 200 anchors. -> genes_wnt.csv"""
    import json
    progs = REF.load_programs()
    cells = REF.filled_cells().set_index("cell")
    anchors = json.load(open(LANDSCAPE_OUT / "score_meta.json"))
    pops = ["Enterocyte stem OLFM4lo LGR5hi", "Enterocyte stem MKI67", "Enterocyte progenitor crypt OLFM4hi"]
    out = []
    for pop in pops:
        X, Y, sf, obs, genes, groups = PL.load_population(pop)
        gpos = pd.Series(np.arange(len(genes)), index=genes)
        anc = set(anchors[pop]["anchors"])
        for st in STATES:
            c = PL.cell_id(pop, st)
            if c not in cells.index:
                continue
            gc = groups[groups.cell_type == c].reset_index(drop=True)
            gr = np.concatenate(gc.rows.values)
            raw_mean, det = gene_stats(X, gr)
            T = np.where(raw_mean >= FILTER_MEAN_THRESH)[0]
            scale = cells.scale[c]
            rr, cc, vv = [], [], []
            for k, u in enumerate(WNT_SETS):
                p_ = progs[u]
                rr.append(gpos[p_["genes"]].values); cc.append(np.full(len(p_["genes"]), k))
                vv.append(p_["pc1"] / (p_["s_ref"] * scale))
            Wm = sp.csr_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))),
                               shape=(len(genes), len(WNT_SETS)))
            (n, s_sum, s_sq, s_noise), (t_sum, t_sq, t_noise), ST = group_stats(X, Y, sf, gc, Wm, T)
            N = n.sum()
            vs = (s_sq - s_sum ** 2 / n[:, None] - s_noise).sum(0) / N
            vt = (t_sq - t_sum ** 2 / n[:, None] - t_noise).sum(0) / N
            cov = (ST - s_sum[:, :, None] * t_sum[:, None, :] / n[:, None, None]).sum(0) / N
            with np.errstate(invalid="ignore", divide="ignore"):
                rho = cov / (np.sqrt(vs)[:, None] * np.sqrt(np.where(vt > 0, vt, np.nan))[None, :])
            g = genes[T]
            for k, u in enumerate(WNT_SETS):
                mem = g.isin(set(progs[u]["genes_all"]))
                out.append(pd.DataFrame(dict(population=pop, state=st, program=u, gene=g, raw_mean=raw_mean[T],
                                             det=det[T], rho=np.where(mem, np.nan, rho[k]),
                                             anchor=g.isin(anc), member=mem)))
            print(f"{c}: {len(T)} genes", flush=True)
    t = pd.concat(out, ignore_index=True)
    t.to_csv(OUT / "genes_wnt.csv", index=False)


# ------------------------------------------------------------------ null

def cmd_null(args):
    """What does ANTXR2-style coupling look like for random genes and random
    programs? Per cell (healthy ileum), 2000 random target genes above the floor
    against (a) every library program with the landscape's PC1 weights,
    (b) random gene sets of 10 / 50 / 200 genes with equal positive weights,
    (c) random sets of 50 with random signs. Weights in reference SD units, the
    same estimator as the landscape (noise-corrected, pooled within donor
    groups). Also: each random positive set's within-group correlation with
    log total UMI. -> null_rho.csv, null_umi.csv"""
    rng = np.random.default_rng(SEED)
    progs = REF.load_programs()
    sref = pd.read_csv(LANDSCAPE_OUT / "gene_ref.csv", index_col=0).s_ref
    cells = REF.filled_cells().set_index("cell")
    pops = ["Enterocyte stem OLFM4lo LGR5hi", "Enterocyte stem MKI67", "Enterocyte progenitor crypt OLFM4hi",
            "Enterocyte top villus", "fibroblast (pooled)"]
    span = gene_spans()
    out, umi = [], []
    for pop in pops:
        X, Y, sf, obs, genes, groups = PL.load_population(pop)
        gpos = pd.Series(np.arange(len(genes)), index=genes)
        c = PL.cell_id(pop, "normal")
        gc = groups[groups.cell_type == c].reset_index(drop=True)
        gr = np.concatenate(gc.rows.values)
        raw_mean, det = gene_stats(X, gr)
        scale = cells.scale[c]
        ok = genes[(raw_mean >= FILTER_MEAN_THRESH)]
        pool = np.array([g for g in ok if g in sref.index and g != TARGET])
        T = gpos[rng.choice(pool, 2000, replace=False)].values
        cols, kinds = [], []
        rr, cc, vv = [], [], []
        def add(gl, v, kind):
            k = len(cols)
            rr.append(gpos[gl].values); cc.append(np.full(len(gl), k))
            vv.append(v / (sref[gl].values * scale)); cols.append(gl); kinds.append(kind)
        for u, p_ in progs.items():
            m = np.isin(p_["genes"], genes)
            add(p_["genes"][m], p_["pc1"][m], "library (PC1)")
        for n in (10, 50, 200):
            for _ in range(100):
                gl = rng.choice(pool, n, replace=False)
                add(gl, np.full(n, 1 / np.sqrt(n)), f"random +, {n} genes")
        for _ in range(100):
            gl = rng.choice(pool, 50, replace=False)
            add(gl, rng.choice([-1.0, 1.0], 50) / np.sqrt(50), "random ±, 50 genes")
        Wm = sp.csr_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))),
                           shape=(len(genes), len(cols)))
        (n_, s_sum, s_sq, s_noise), (t_sum, t_sq, t_noise), ST = group_stats(X, Y, sf, gc, Wm, T)
        N = n_.sum()
        vs = (s_sq - s_sum ** 2 / n_[:, None] - s_noise).sum(0) / N
        vt = (t_sq - t_sum ** 2 / n_[:, None] - t_noise).sum(0) / N
        cov = (ST - s_sum[:, :, None] * t_sum[:, None, :] / n_[:, None, None]).sum(0) / N
        with np.errstate(invalid="ignore", divide="ignore"):
            rho = cov / (np.sqrt(np.where(vs > 0, vs, np.nan))[:, None] * np.sqrt(np.where(vt > 0, vt, np.nan))[None, :])
        tg = genes[T]
        for k, (gl, kind) in enumerate(zip(cols, kinds)):
            r = np.where(np.isin(tg, gl), np.nan, rho[k])
            out.append(pd.DataFrame(dict(population=pop, kind=kind, program=k, gene=tg, rho=r,
                                         raw_mean=raw_mean[T], span=tg.map(span).values)))
        # random positive sets vs log total UMI, pooled within groups
        lt = np.log10(np.asarray(X.sum(1)).ravel())
        for k, kind in enumerate(kinds):
            if not kind.startswith("random +"):
                continue
            w = Wm[:, k].toarray().ravel()
            num = den1 = den2 = 0.0
            for rows in gc.rows:
                sc = np.asarray(Y[rows] @ w).ravel(); a = sc - sc.mean(); b = lt[rows] - lt[rows].mean()
                num += (a * b).sum(); den1 += (a ** 2).sum(); den2 += (b ** 2).sum()
            umi.append(dict(population=pop, kind=kind, r_logumi=num / np.sqrt(den1 * den2)))
        print(f"{c}: {len(cols)} programs x {len(T)} genes", flush=True)
    pd.concat(out, ignore_index=True).to_csv(OUT / "null_rho.csv", index=False)
    pd.DataFrame(umi).to_csv(OUT / "null_umi.csv", index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("robust", "growth", "fetal_extract", "fetal", "genes", "null"):
        p = sub.add_parser(name)
        p.add_argument("--boot", type=int, default=2000)
    a = ap.parse_args()
    {"robust": cmd_robust, "growth": cmd_growth, "fetal_extract": cmd_fetal_extract, "fetal": cmd_fetal, "genes": cmd_genes, "null": cmd_null}[a.cmd](a)
