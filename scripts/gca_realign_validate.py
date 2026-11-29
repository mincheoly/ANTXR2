"""Do the measured intron-counting factors (gca_realign_factors.py) explain the
cross-atlas excess?

Genome-wide pseudobulks (pooled UMIs) for two matched groups in each atlas:
  Fibroblast     TS 10x 3' v3 stromal fibroblasts | GCA adult level_2 Fibroblast |
                 IBDverse normal fibroblasts
  GutEpithelial  TS 10x 3' v3 small/large-intestine epithelium | GCA adult
                 intestinal epithelium | IBDverse normal stem/enterocyte/
                 colonocyte/secretory
GCA is split by chemistry (3' v2, 3' v3). For each intron-inclusive atlas vs
GCA, per gene: observed = log2 library-share ratio; predicted = lf_share for
the same group (mean over re-aligned 3' samples). Reported: Spearman(observed,
predicted), OLS slope, and the span correlation before and after subtracting
the prediction; ANTXR2's observed, predicted and residual.

    -> /data/antxr2/realign/validate/{pseudobulk.parquet, comparison.csv, genes.parquet}
Usage: python gca_realign_validate.py [--rebuild]
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from program_config import gene_spans

V = Path("/data/antxr2/realign/validate")
V.mkdir(parents=True, exist_ok=True)
CELLS = Path("/data/antxr2/fig1/cells")
RAW = {"tabula_sapiens": "/data/antxr2/raw/tabula_sapiens/1c88f927-bcbb-4bb1-9881-281842945a2d.h5ad",
       "gca_healthy": "/data/antxr2/raw/gut_cell_atlas/healthy_reference.h5ad",
       "ibdverse": "/data/antxr2/raw/ibdverse/ibdverse.h5ad"}
ADULT = {"18-34", "35-54", "47-80", "55-74", "75+"}
MIN_UMI = 20
SAMPLE_CHEM = {"WTDAtest7770719": "3' v2 sigmoid", "WTDAtest7770716": "3' v2 sigmoid",
               "GSM5005046": "3' v3 gingiva"}


def labels(atlas):
    """Group label per cell ('' = not used), in h5ad row order."""
    if atlas == "tabula_sapiens":
        o = pd.read_parquet(CELLS / f"{atlas}.parquet", columns=["assay", "compartment", "cell_type",
                                                                   "tissue_in_publication"]).astype(str)
        v3 = o.assay == "10x 3' v3"
        fib = v3 & (o.compartment == "Stromal") & o.cell_type.str.contains("fibroblast")
        epi = v3 & (o.compartment == "Epithelium") & o.tissue_in_publication.isin(["Small_Intestine", "Large_Intestine"])
        lab = np.where(fib, "Fibroblast|10x 3' v3", np.where(epi, "GutEpithelial|10x 3' v3", ""))
    elif atlas == "gca_healthy":
        o = pd.read_parquet(CELLS / f"{atlas}.parquet", columns=["assay", "age_unified", "level_1_annot",
                                                                   "level_2_annot", "organ_groups"]).astype(str)
        ok = o.age_unified.isin(ADULT) & o.assay.isin(["10x 3' v2", "10x 3' v3"])
        fib = ok & (o.level_2_annot == "Fibroblast")
        epi = ok & (o.level_1_annot == "Epithelial") & o.organ_groups.isin(["Small_intestine", "Large_intestine"])
        lab = np.where(fib, "Fibroblast|" + o.assay, np.where(epi, "GutEpithelial|" + o.assay, ""))
    else:
        o = pd.read_parquet(CELLS / f"{atlas}.parquet", columns=["disease", "tissue", "author_cell_type_category",
                                                                   "author_cell_type"]).astype(str)
        ok = (o.disease == "normal") & (o.tissue != "blood")
        fib = ok & (o.author_cell_type_category == "Mesenchymal") & o.author_cell_type.str.contains("ibroblast")
        epi = ok & o.author_cell_type_category.isin(["Stem", "Enterocyte", "Colonocyte", "Secretory"])
        lab = np.where(fib, "Fibroblast|10x 3' v3", np.where(epi, "GutEpithelial|10x 3' v3", ""))
    return np.asarray(lab)


def pseudobulk(atlas, target_nnz=8_000_000):
    lab = labels(atlas)
    cats = sorted(set(lab) - {""})
    code = pd.Series(range(len(cats)), index=cats).reindex(lab).fillna(-1).astype(int).values
    with h5py.File(RAW[atlas], "r") as f:
        X = f["raw/X"]
        ng = int(X.attrs["shape"][1])
        genes = np.array([x.decode() for x in f["raw/var"][f["raw/var"].attrs["_index"]][:]])
        indptr = X["indptr"][:]
        n = len(indptr) - 1
        S = np.zeros(len(cats) * ng)
        s = 0
        while s < n:
            e = min(max(int(np.searchsorted(indptr, indptr[s] + target_nnz, side="right")) - 1, s + 1), n)
            c = code[s:e]
            if (c >= 0).any():
                a, b = int(indptr[s]), int(indptr[e])
                rows = np.repeat(c, np.diff(indptr[s:e + 1]))
                m = rows >= 0
                S += np.bincount(rows[m].astype(np.int64) * ng + X["indices"][a:b][m],
                                 weights=X["data"][a:b][m].astype(np.float64), minlength=len(cats) * ng)
            s = e
    S = S.reshape(len(cats), ng)
    out = pd.DataFrame(S.T, index=genes, columns=[f"{atlas}|{c}" for c in cats])
    ncell = pd.Series(lab).value_counts()
    print(f"{atlas}: " + ", ".join(f"{c} {ncell[c]} cells" for c in cats), flush=True)
    return out


def main():
    pb_path = V / "pseudobulk.parquet"
    if pb_path.exists() and "--rebuild" not in sys.argv:
        pb = pd.read_parquet(pb_path)
    else:
        pb = pd.concat([pseudobulk(a) for a in RAW], axis=1).fillna(0)
        pb.to_parquet(pb_path)
    share = pb / pb.sum(0)
    fac = pd.read_parquet(Path("/data/antxr2/realign/factors/factors.parquet"))
    # Factor source per library. Before 2026-11-29 only the three pre-queue
    # samples in SAMPLE_CHEM had a source, and every other library silently
    # became NaN and was dropped by the groupby below -- so the whole comparison
    # rested on 2 fibroblast and 1 epithelial sample. The queue now gives 103
    # libraries, so key them by their own chemistry and compare each GCA arm
    # against factors measured on that same chemistry. The legacy labels are
    # kept as separate rows: they are a cross-check on the matched estimate,
    # not an input to it.
    assay = pd.read_csv(Path("/data/antxr2/realign/libraries_inscope.csv")).set_index("sampleID").assay
    fac = fac[fac.group.isin(["Fibroblast", "Epithelial"])].assign(
        group=lambda d: d.group.replace({"Epithelial": "GutEpithelial"}),
        source=lambda d: d["sample"].map(assay).fillna(d["sample"].map(SAMPLE_CHEM)))
    # gingival epithelium is keratinocyte, not gut: no GutEpithelial factor from it
    fac = fac[~((fac.group == "GutEpithelial") & (fac.source == "3' v3 gingiva"))]
    if fac.source.isna().any():
        raise RuntimeError(f"no factor source for {sorted(fac.loc[fac.source.isna(), 'sample'].unique())}")
    # log2(0) where GeneFull_Ex50pAS assigns a gene nothing although the exon-only
    # count clears MIN_UMI (overlapping-gene resolution can do this). 3 rows of
    # 2.3M, one gene; dropped so a single -inf cannot poison a 50-sample mean.
    nonfinite = ~np.isfinite(fac.lf_share.values)
    if nonfinite.any():
        print(f"dropping {nonfinite.sum()} non-finite lf_share rows "
              f"({fac.loc[nonfinite, 'gene'].nunique()} gene(s))", flush=True)
        fac = fac[~nonfinite]
    pred = fac.groupby(["source", "group", "gene_id"]).agg(lf=("lf_share", "mean"), gene=("gene", "first"),
                                                          n_samples=("sample", "nunique")).reset_index()
    span = np.log10(gene_spans())
    span = span[~span.index.duplicated()]
    rows, keep = [], []
    for (src, grp), p in pred.groupby(["source", "group"]):
        nsamp = int(p.n_samples.max())
        p = p.set_index("gene_id")
        for gca_chem in ["10x 3' v2", "10x 3' v3"]:
            # A chemistry-labelled source only predicts its own GCA arm; 5'
            # libraries predict neither, since the arms compared are both 3'.
            if src.startswith("10x ") and src != gca_chem:
                continue
            ref = f"gca_healthy|{grp}|{gca_chem}"
            for atl in ["tabula_sapiens", "ibdverse"]:
                col = f"{atl}|{grp}|10x 3' v3"
                if ref not in pb or col not in pb:
                    continue
                ok = (pb[ref] >= MIN_UMI) & (pb[col] >= MIN_UMI)
                g = p.index.intersection(pb.index[ok])
                obs = np.log2(share.loc[g, col] / share.loc[g, ref])
                prd = p.loc[g, "lf"]
                res = obs - prd
                sym = p.loc[g, "gene"]
                on = sym.isin(span.index).values
                sp = span[sym[on]].values
                slope = np.polyfit(prd, obs, 1)[0]
                a = np.where(sym.values == "ANTXR2")[0]
                rows.append(dict(factor_source=src, n_factor_samples=nsamp, group=grp, atlas=atl, gca_chemistry=gca_chem, n_genes=len(g),
                                 rho_obs_pred=spearmanr(obs, prd)[0], slope=slope,
                                 rho_span_obs=spearmanr(obs[on], sp)[0], rho_span_resid=spearmanr(res[on], sp)[0],
                                 antxr2_obs=obs.iloc[a[0]] if len(a) else np.nan,
                                 antxr2_pred=prd.iloc[a[0]] if len(a) else np.nan,
                                 antxr2_resid=res.iloc[a[0]] if len(a) else np.nan,
                                 antxr2_resid_pct=(res < res.iloc[a[0]]).mean() * 100 if len(a) else np.nan))
                keep.append(pd.DataFrame({"factor_source": src, "group": grp, "atlas": atl, "gca_chemistry": gca_chem, "gene_id": g,
                                          "gene": sym.values, "observed": obs.values, "predicted": prd.values}))
    t = pd.DataFrame(rows)
    t.to_csv(V / "comparison.csv", index=False)
    pd.concat(keep).to_parquet(V / "genes.parquet", index=False)
    pd.set_option("display.width", 220)
    print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
