"""Reference-scaled coupling tests through memento.ht_program_correlation
(memento branch feature/program-correlation): the same estimator as
program_landscape_ref.score, with memento's bootstrap over donors (default),
over donors and cells within each donor x subtype group, or over cells only
(--mode). Supersedes program_landscape_ref_test.py, whose donor-only numbers
it reproduces.

Each population x state cell becomes one memento condition. Its size factors
are multiplied by the cell's per-10k `scale`, so one weight matrix
(v / s_ref) serves every condition; `scale=` is the reference sigma, and the
population's anchors are the `references` (statistic `excess`).

compare     A vs B                 -> LANDSCAPE_OUT/test_memento/{A}__vs__{B}.csv
calibrate   random donor halves of one cell against each other (truth = 0)
                                   -> LANDSCAPE_OUT/test_memento/calibration.csv

Usage (memento worktree first on PYTHONPATH):
    PYTHONPATH=/home/ubuntu/Github/memento-program-correlation ANTXR2_LANDSCAPE_RUN=ref \
        python program_landscape_ref_memento.py compare --a CELL --b CELL [--mode donors|both|cells] [--backend cpu]
"""
import argparse
import json
import os
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from program_config import LANDSCAPE_OUT, SEED, TARGET  # noqa: E402
import program_landscape as PL                     # noqa: E402
import program_landscape_ref as REF                # noqa: E402
from program_scores import Q                       # noqa: E402
import memento                                     # noqa: E402

assert hasattr(memento, "ht_program_correlation"), "put the memento program-correlation worktree on PYTHONPATH"
OUT = LANDSCAPE_OUT / "test_memento"
OUT.mkdir(parents=True, exist_ok=True)
N_BOOT = 2000
SCHEME = "pc1"
MIN_ACTIVITY_SD = 0.2


def setup():
    progs = REF.load_programs()
    units = list(progs)
    sigma = pd.Series([progs[u][f"sigma_{SCHEME}"] for u in units], index=units)
    return progs, units, sigma


_POP = {}


def load_cell(cell, lean=False):
    """Counts, obs (donor, fine, condition) and adjusted size factors of one filled cell.
    lean: load the population once for both sides of a compare and skip its
    normalised copy (memory; results unchanged -- verified against a full run)."""
    cells = REF.filled_cells().set_index("cell")
    pop, scale = cells.population[cell], cells.scale[cell]
    if lean:
        if pop not in _POP:
            _POP.clear()
            X, _, sf, obs, genes, groups = PL.load_population(pop, normalised=False)
            _POP[pop] = (X, sf, obs, genes, groups)
        X, sf, obs, genes, groups = _POP[pop]
    else:
        X, Y, sf, obs, genes, groups = PL.load_population(pop)
    gc = groups[groups.cell_type == cell]
    rows = np.concatenate(gc.rows.values)
    o = pd.DataFrame({"donor": obs.donor.values[rows], "fine": obs.fine.values[rows], "condition": cell,
                      "memento_size_factor": sf[rows] * scale})
    anchors = json.load(open(LANDSCAPE_OUT / "score_meta.json"))[pop]["anchors"]
    return X[rows], o, genes, anchors


def weight_frame(progs, units, genes):
    """genes x programs weights v / s_ref (the per-10k scale lives in the size factors)."""
    gpos = pd.Series(np.arange(len(genes)), index=genes)
    rr = np.concatenate([gpos[progs[u]["genes"]].values for u in units])
    cc = np.concatenate([np.full(len(progs[u]["genes"]), k) for k, u in enumerate(units)])
    vv = np.concatenate([progs[u][SCHEME] / progs[u]["s_ref"] for u in units])
    W = sp.csc_matrix((vv, (rr, cc)), shape=(len(genes), len(units)))
    used = np.unique(rr)
    return pd.DataFrame.sparse.from_spmatrix(W[used], index=genes[used], columns=units).sparse.to_dense()


def memento_adata(X, obs, genes):
    """AnnData carrying the fields ht_program_correlation reads, with our size
    factors, constant q and donor x condition x subtype groups (floors already applied)."""
    obs = obs.reset_index(drop=True)
    obs.index = [f"c{i}" for i in range(len(obs))]
    a = ad.AnnData(X=sp.csr_matrix(X), obs=obs, var=pd.DataFrame(index=genes))
    labels = ["donor", "condition", "fine"]
    a.obs["memento_group"] = "sg^" + obs.donor.astype(str) + "^" + obs.condition + "^" + obs.fine.astype(str)
    groups = a.obs.memento_group.drop_duplicates().tolist()
    code = a.obs.memento_group.values
    a.uns["memento"] = dict(label_columns=labels, label_delimiter="^", groups=groups,
                            group_cells={g: a.X[code == g].tocsc() for g in groups},
                            group_q=dict.fromkeys(groups, Q), estimator_type="hyper_relative")
    return a


def test(a, W, sigma, refs, contrast, args, seed=SEED):
    # stat "rho": scale=None makes memento report the correlation itself, so
    # coef = rho and excess = rho - mean anchor rho (the correlation contrast);
    # default "beta" = rho x activity spread (reference-scaled coupling).
    r = memento.ht_program_correlation(
        a, W, [TARGET], "condition", None if args.mode == "cells" else "donor", contrast=contrast,
        references=refs, scale=None if getattr(args, "stat", "beta") == "rho" else sigma,
        num_boot=args.boot, resample_cells=args.mode != "donors", random_state=seed, backend=args.backend)
    return r


def bh(p):
    p = np.asarray(p, dtype=float)
    q = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    o = np.argsort(p[ok])
    r = p[ok][o] * ok.sum() / np.arange(1, ok.sum() + 1)
    q[np.where(ok)[0][o]] = np.minimum.accumulate(r[::-1])[::-1].clip(max=1)
    return q


def active(cell, units):
    full = pd.read_csv(LANDSCAPE_OUT / "coupling.csv")
    full = full[(full.scheme == SCHEME) & (full.cell == cell)].set_index("unit").reindex(units)
    return full.activity_sd.values >= MIN_ACTIVITY_SD, full


def wide(r, kind, condition):
    x = r[(r.kind == kind) & (r.condition == condition)]
    return x.pivot(index="program", columns="statistic", values=["coef", "se", "ci_lo", "ci_hi", "pval"])


def cmd_compare(args):
    progs, units, sigma = setup()
    Xa, oa, genes, anc_a = load_cell(args.a, args.lean)
    Xb, ob, gb, anc_b = load_cell(args.b, args.lean)
    assert genes.equals(gb)
    if args.lean:   # keep only genes the estimate reads: program genes, ANTXR2, both anchor sets
        _POP.clear()
        need = set(weight_frame(progs, units, genes).index) | {TARGET} | set(anc_a) | set(anc_b)
        keep = np.where(genes.isin(need))[0]
        Xa, Xb, genes = Xa[:, keep], Xb[:, keep], genes[keep]
    if args.shared:   # donors as strata: keep only donors that carry both cells
        both = set(oa.donor) & set(ob.donor)
        ka, kb = oa.donor.isin(both).values, ob.donor.isin(both).values
        Xa, oa, Xb, ob = Xa[ka], oa[ka], Xb[kb], ob[kb]
    a = memento_adata(sp.vstack([Xa, Xb]), pd.concat([oa, ob]), genes)
    t0 = time.time()
    r = test(a, weight_frame(progs, units, genes), sigma, {args.a: anc_a, args.b: anc_b}, (args.a, args.b), args)
    secs = time.time() - t0
    rho = args.stat == "rho"
    raw, rel = ("rho", "contrast") if rho else ("beta", "excess")   # column names in the output
    out = pd.DataFrame({"unit": units})
    for cell, tag in ((args.a, "a"), (args.b, "b")):
        act, full = active(cell, units)
        w = wide(r, "estimate", cell).reindex(units)
        # the observed row must reproduce the scored coupling (rho or beta)
        assert args.shared or np.allclose(w[("coef", "coef")].values, full[raw].values, rtol=1e-4, atol=1e-6,
                                          equal_nan=True), cell
        out[f"active_{tag}"] = act
        out[f"{raw}_{tag}"], out[f"{rel}_{tag}"] = w[("coef", "coef")].values, w[("coef", "excess")].values
    w = wide(r, "contrast", f"{args.a} - {args.b}").reindex(units)
    for stat, name in (("coef", f"d_{raw}"), ("excess", f"d_{rel}")):
        out[name] = w[("coef", stat)].values
        for k in ("se", "ci_lo", "ci_hi", "pval"):
            out[f"{name}_{k}"] = w[(k, stat)].values
        out[f"{name}_q"] = bh(out[f"{name}_pval"])
    tag = (("__shared" if args.shared else "") + ("" if args.mode == "donors" else f"__{args.mode}")
           + ("__rho" if rho else ""))  # donors-mode beta files keep the bare name
    path = OUT / f"{args.a}__vs__{args.b}{tag}.csv"
    out.to_csv(path, index=False)
    either = out[out.active_a | out.active_b]
    print(f"{args.a} vs {args.b}: {a.n_obs} cells, {len(a.uns['memento']['groups'])} groups, "
          f"{r.attrs['memento']['n_replicates']} replicates, {args.boot} draws, resampled: {args.mode}, "
          f"{args.backend}, {secs:.0f}s -> {path}")
    for k in (f"d_{raw}", f"d_{rel}"):
        print(f"{k}: {len(either)} programs active in either; q < 0.05: {(either[f'{k}_q'] < 0.05).sum()}, "
              f"p < 0.05: {(either[f'{k}_pval'] < 0.05).sum()}; median se {either[f'{k}_se'].median():.4f}")


def cmd_anova(args):
    """Three-state test of one population (healthy, CD uninflamed, CD inflamed)
    from ONE donor-bootstrap run, so all three estimates share draws (user
    2026-11-24: an ANOVA-style test may have more power than pairwise ones):
      omnibus  Wald test that the three state means are equal: d = (U-H, I-U),
               W = d' S^-1 d with S the bootstrap covariance of d, chi2 2 df;
      trend    precision-weighted slope on ordered scores H=0, U=1, I=2 (1 df;
               U enters with weight in proportion to its precision), normal p;
      pairwise I-H, I-U, U-H from the same draws, for a like-for-like power
               comparison.
    For the raw statistic (rho, or beta with --stat beta) and the peer-relative
    one (rho - anchor rho, or excess). -> test_memento/{pop}__anova3[__rho].csv"""
    from scipy.stats import chi2, norm
    progs, units, sigma = setup()
    states = ("normal", "cd_uninflamed", "cd_inflamed")
    cells = [f"{args.pop}@{s}" for s in states]
    loaded = [load_cell(c, args.lean) for c in cells]
    genes = loaded[0][2]
    assert all(lo[2].equals(genes) for lo in loaded)
    Xs, obs = [lo[0] for lo in loaded], [lo[1] for lo in loaded]
    anc = {c: lo[3] for c, lo in zip(cells, loaded)}
    if args.lean:
        _POP.clear()
        need = set(weight_frame(progs, units, genes).index) | {TARGET} | set().union(*map(set, anc.values()))
        keep = np.where(genes.isin(need))[0]
        Xs, genes = [X[:, keep] for X in Xs], genes[keep]
    a = memento_adata(sp.vstack(Xs), pd.concat(obs), genes)
    W = weight_frame(progs, units, genes)
    rho = args.stat == "rho"
    raw, rel = ("rho", "contrast") if rho else ("beta", "excess")
    t0 = time.time()
    r, draws = memento.ht_program_correlation(
        a, W, [TARGET], "condition", "donor", references=anc, scale=None if rho else sigma,
        num_boot=args.boot, resample_cells=args.mode == "both", random_state=SEED, backend=args.backend,
        return_draws=True)
    secs = time.time() - t0
    assert list(W.columns) == list(units)
    out = pd.DataFrame({"unit": units})
    out["active_all"] = np.column_stack([active(c, units)[0] for c in cells]).all(1)
    for c in cells:   # the observed row must reproduce the scored coupling
        assert np.allclose(draws[(c, "coef")][0, :, 0], active(c, units)[1][raw].values, rtol=1e-4,
                           atol=1e-6, equal_nan=True), c
    x = np.array([0.0, 1.0, 2.0])
    C = np.array([[-1.0, 1.0, 0.0], [0.0, -1.0, 1.0]])
    for stat, name in (("coef", raw), ("excess", rel)):
        th = np.stack([draws[(c, stat)][:, :, 0] for c in cells], axis=-1)    # (1+B, P, 3)
        ob, bs = th[0], th[1:]
        for k, s in enumerate("HUI"):
            out[f"{name}_{s}"] = ob[:, k]
            out[f"{name}_{s}_se"] = np.nanstd(bs[:, :, k], axis=0, ddof=1)
        d_ob, d_bs = ob @ C.T, bs @ C.T                                        # (P, 2), (B, P, 2)
        wald = np.full(len(units), np.nan)
        for j in range(len(units)):
            z = d_bs[:, j, :]
            z = z[np.isfinite(z).all(1)]
            if len(z) < 100 or not np.isfinite(d_ob[j]).all():
                continue
            try:
                wald[j] = d_ob[j] @ np.linalg.solve(np.cov(z, rowvar=False), d_ob[j])
            except np.linalg.LinAlgError:
                pass
        out[f"{name}_wald"] = wald
        out[f"{name}_p_omnibus"] = chi2.sf(wald, 2)
        w = 1 / np.nanvar(bs, axis=0, ddof=1)                                  # (P, 3) precisions
        xbar = (w * x).sum(1) / w.sum(1)
        cw = w * (x[None, :] - xbar[:, None])
        den = (cw * (x[None, :] - xbar[:, None])).sum(1)
        slope = (cw * ob).sum(1) / den
        slope_bs = (cw[None] * bs).sum(2) / den[None]
        se = np.nanstd(slope_bs, axis=0, ddof=1)
        out[f"{name}_trend"], out[f"{name}_trend_se"] = slope, se
        out[f"{name}_p_trend"] = 2 * norm.sf(np.abs(slope / se))
        for (i, j), tag in (((2, 0), "IH"), ((2, 1), "IU"), ((1, 0), "UH")):
            dd, ds = ob[:, i] - ob[:, j], bs[:, :, i] - bs[:, :, j]
            out[f"{name}_d_{tag}"] = dd
            out[f"{name}_p_{tag}"] = 2 * norm.sf(np.abs(dd / np.nanstd(ds, axis=0, ddof=1)))
    path = OUT / f"{args.pop}__anova3{'__rho' if rho else ''}.csv"
    out.to_csv(path, index=False)
    act = out[out.active_all]
    print(f"{args.pop} anova3 ({raw}): {a.n_obs} cells, {len(a.uns['memento']['groups'])} groups, "
          f"{r.attrs['memento']['n_replicates']} replicates, {args.boot} draws, {args.backend}, {secs:.0f}s -> {path}")
    for t in ("p_omnibus", "p_trend", "p_IH", "p_IU"):
        print(f"  {raw}_{t}: {len(act)} programs active in all states; p < 0.05: {(act[f'{raw}_{t}'] < 0.05).sum()}")


def cmd_estimate(args):
    """One cell: coupling and excess over its anchors, with bootstrap SE and p."""
    progs, units, sigma = setup()
    if args.units:   # a pre-specified subset; q is then over this subset
        units = [u for u in units if u in set(args.units)]
        sigma = sigma[units]
    X, o, genes, anchors = load_cell(args.cell)
    a = memento_adata(X, o, genes)
    r = test(a, weight_frame(progs, units, genes), sigma, anchors, None, args)
    act, full = active(args.cell, units)
    w = wide(r, "estimate", args.cell).reindex(units)
    assert np.allclose(w[("coef", "coef")].values, full.beta.values, rtol=1e-4, atol=1e-6, equal_nan=True)
    out = pd.DataFrame({"unit": units, "active": act, "activity_sd": full.activity_sd.values,
                        "activity_mean": full.activity_mean.values, "rho": full.rho.values, "pct": full.pct.values})
    for stat, name in (("coef", "beta"), ("excess", "excess")):
        out[name] = w[("coef", stat)].values
        for k in ("se", "pval"):
            out[f"{name}_{k}"] = w[(k, stat)].values
        out[f"{name}_q"] = np.nan
        out.loc[act, f"{name}_q"] = bh(out.loc[act, f"{name}_pval"])
    path = OUT / f"{args.cell}__estimate{'__' + args.tag if args.tag else ''}__{args.mode}.csv"
    out.to_csv(path, index=False)
    e = out[out.active]
    print(f"{args.cell}: {a.n_obs} cells, {o.donor.nunique()} donors, {len(e)} active programs; excess q<0.05 "
          f"{(e.excess_q < .05).sum()}, beta q<0.05 {(e.beta_q < .05).sum()}, median se {e.excess_se.median():.4f}, "
          f"var(excess)/mean se^2 {e.excess.var() / (e.excess_se ** 2).mean():.2f} -> {path}")


COLLAGENS = None   # filled from the matrisome collagen program


def cmd_genes(args):
    """ANTXR2 vs individual genes (default: matrisome collagens) in one cell:
    noise-corrected correlation pooled within donor x subtype, its excess over
    the cell's 200 matched anchors (each anchor's own correlation with the same
    gene), ANTXR2's percentile among them, cell-bootstrap SE and p."""
    from program_config import FILTER_MEAN_THRESH
    from program_scores import load_library
    lib = load_library()
    genes_req = args.genes or sorted(g for g in lib[lib.program_id == "matrisome:NABA_COLLAGENS"].gene
                                     if not g.startswith("COMPLEX:"))
    X, o, genes, anchors = load_cell(args.cell)
    raw = np.asarray(X.mean(0)).ravel()
    det = np.asarray((X > 0).mean(0)).ravel()
    gpos = pd.Series(np.arange(len(genes)), index=genes)
    have = [g for g in genes_req if g in gpos.index]
    keep = [g for g in have if raw[gpos[g]] >= FILTER_MEAN_THRESH]
    W = pd.DataFrame(np.eye(len(keep)), index=keep, columns=keep)
    a = memento_adata(X, o, genes)
    rep = None if args.mode == "cells" else "donor"
    r = memento.ht_program_correlation(a, W, [TARGET], "condition", rep, references=list(anchors),
                                       num_boot=args.boot, resample_cells=args.mode != "donors",
                                       random_state=SEED, backend=args.backend)
    # the anchors' own correlations with each gene (observed values only)
    ra = memento.ht_program_correlation(a, W, list(anchors), "condition", rep, num_boot=2,
                                        resample_cells=args.mode != "donors", random_state=SEED,
                                        backend=args.backend)
    e = r[r.kind == "estimate"]
    t = e.pivot(index="program", columns="statistic", values=["coef", "se", "pval"]).reindex(keep)
    anc = ra[ra.kind == "estimate"].pivot(index="program", columns="target", values="coef").reindex(keep)
    corr = pd.DataFrame({TARGET: t[("coef", "coef")].values}, index=keep)
    out = pd.DataFrame({
        "gene": keep, "raw_mean": raw[gpos[keep]], "det": det[gpos[keep]],
        "corr": t[("coef", "coef")].values, "corr_se": t[("se", "coef")].values, "corr_p": t[("pval", "coef")].values,
        "anchor_mean": anc.mean(1).values, "anchor_sd": anc.std(1).values,
        "excess": t[("coef", "excess")].values, "excess_se": t[("se", "excess")].values,
        "excess_p": t[("pval", "excess")].values,
        "pct": ((anc.values < corr[[TARGET]].values).sum(1) / np.isfinite(anc.values).sum(1) * 100)})
    out["corr_q"], out["excess_q"] = bh(out.corr_p), bh(out.excess_p)
    path = OUT / f"{args.cell}__genes__{args.mode}.csv"
    out.to_csv(path, index=False)
    print(f"{args.cell}: {a.n_obs} cells, {o.donor.nunique()} donors, ANTXR2 raw mean {raw[gpos[TARGET]]:.3f}; "
          f"{len(keep)} of {len(have)} genes clear the floor -> {path}")
    print(out.round(4).to_string(index=False))


def cmd_calibrate(args):
    progs, units, sigma = setup()
    rng = np.random.default_rng(SEED)
    rows = []
    for cell in args.cells:
        X, o, genes, anchors = load_cell(cell)
        W = weight_frame(progs, units, genes)
        act, _ = active(cell, units)
        donors = np.array(sorted(o.donor.unique()))
        for i in range(args.splits):
            half = set(rng.permutation(donors)[: len(donors) // 2])
            oo = o.assign(condition=np.where(o.donor.isin(half), "h1", "h2"))
            r = test(memento_adata(X, oo, genes), W, sigma, anchors, ("h1", "h2"), args, seed=SEED + i)
            w = wide(r, "contrast", "h1 - h2").reindex(units)[act]
            rec = dict(cell=cell, split=i, donors=len(donors), programs=int(act.sum()),
                       mode=args.mode)
            for stat, name in (("coef", "d_beta"), ("excess", "d_excess")):
                p, est, se = w[("pval", stat)], w[("coef", stat)], w[("se", stat)]
                rec.update({f"{name}_p05": (p < 0.05).mean(), f"{name}_p01": (p < 0.01).mean(),
                            f"{name}_q05": (bh(p) < 0.05).mean(), f"{name}_z_sd": (est / se).std(),
                            f"{name}_se": se.median()})
            rows.append(rec)
        d = pd.DataFrame([x for x in rows if x["cell"] == cell])
        print(cell, d.drop(columns=["cell", "split"]).median(numeric_only=True).round(4).to_dict(),
              "max p05:", d.d_excess_p05.max().round(3), flush=True)
    out = pd.DataFrame(rows)
    path = OUT / "calibration.csv"
    if path.exists():
        old = pd.read_csv(path)
        same = old.cell.isin(args.cells) & (old["mode"] == args.mode)
        out = pd.concat([old[~same], out], ignore_index=True)
    out.to_csv(path, index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("compare")
    c.add_argument("--a", required=True)
    c.add_argument("--b", required=True)
    c.add_argument("--shared", action="store_true", help="keep only donors present in both cells")
    c.add_argument("--stat", choices=["beta", "rho"], default="beta",
                   help="beta: reference-scaled coupling (rho x activity spread); rho: the correlation itself "
                        "(memento scale=None); its 'excess' is then rho - mean anchor rho")
    c.add_argument("--lean", action="store_true",
                   help="low memory: one population load, no normalised copy, only genes the estimate reads")
    an = sub.add_parser("anova")
    an.add_argument("--pop", required=True, help="population slug, e.g. Enterocyte_stem_MKI67")
    an.add_argument("--stat", choices=["beta", "rho"], default="rho")
    an.add_argument("--lean", action="store_true")
    e = sub.add_parser("estimate")
    e.add_argument("--cell", required=True)
    e.add_argument("--units", nargs="*", help="only these programs (q over them)")
    e.add_argument("--tag", default="", help="file-name tag for a --units run")
    gn = sub.add_parser("genes")
    gn.add_argument("--cell", required=True)
    gn.add_argument("--genes", nargs="*")
    k = sub.add_parser("calibrate")
    k.add_argument("--cells", nargs="+", required=True)
    k.add_argument("--splits", type=int, default=20)
    for p in (c, k, e, gn, an):
        p.add_argument("--boot", type=int, default=N_BOOT)
        p.add_argument("--mode", default="cells", choices=["donors", "both", "cells"],
                       help="what is resampled: cells within donor x subtype strata, all donors (default, agreed 2026-11-15), donors, or both")
        p.add_argument("--backend", default="gpu", choices=["gpu", "cpu"])
    a = ap.parse_args()
    {"compare": cmd_compare, "anova": cmd_anova, "calibrate": cmd_calibrate, "estimate": cmd_estimate,
     "genes": cmd_genes}[a.cmd](a)
