"""Story A1b: does ANTXR2 rise with inflammation within the same patient?

Paired biopsies from one patient, inflamed vs neighbouring uninflamed (GCA
Extended+ sample_category "Inflamed" vs "Neighbouring_inflamed"), compared
within donor (D1). Three studies:
  Martin 2019  Crohn's ileum resections, 11 patients; counts from the
               re-aligned reads (GeneFull_Ex50pAS, intron-inclusive; 10 of 11
               patients re-aligned) and, as a check, the released counts
  Kong 2023    Crohn's ileum / colon biopsies, released counts (exon-only; no
               public reads), pairs within the same organ
  Parikh 2019  UC colon biopsies, released counts, 3 patients
Counting mode is the same on both sides of every pair, so within-patient
ratios are comparable across studies.

Per study x organ x population x patient x state: pooled CP10k (sum UMI / sum
library size x 1e4) of ANTXR2 and of an ISG score (MX1, ISG15, IFIT1, IFIT3,
IFI6, IFI44L, STAT1, IRF7 summed), cells >= MIN_CELLS in both states. Statistic:
log2(inflamed / uninflamed) per patient; Wilcoxon signed-rank (exact) per
population, per study and over all patients. Populations: epithelial
level_3_annot and level_2 Fibroblast (scope: epithelium and fibroblasts).

    -> /data/antxr2/a1b/{martin_realigned_cells.parquet, paired_donors.csv, paired_tests.csv}
"""
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import wilcoxon

OUT = Path("/data/antxr2/a1b")
OUT.mkdir(parents=True, exist_ok=True)
LIBS = Path("/data/antxr2/realign/libs")
EXT_CELLS = Path("/data/antxr2/fig1/cells/gca_extended.parquet")
EXT_OBS = Path("/data/antxr2/raw/gut_cell_atlas/extended_plus.h5ad")
SPAN = Path("/data/antxr2/annotation/gene_span.csv")
ISG = ["MX1", "ISG15", "IFIT1", "IFIT3", "IFI6", "IFI44L", "STAT1", "IRF7"]
GENES = ["ANTXR2"] + ISG
STATE = {"Inflamed": "I", "Neighbouring_inflamed": "U"}
MIN_CELLS = 20
KEEP = ["donorID_unified", "sampleID", "study", "sample_category", "organ_unified", "level_1_annot",
        "level_2_annot", "level_3_annot"]


def martin_realigned():
    path = OUT / "martin_realigned_cells.parquet"
    if path.exists():
        return pd.read_parquet(path)
    import anndata as ad
    o = ad.read_h5ad(EXT_OBS, backed="r").obs
    o = o[(o.study == "Martin2019") & o.sample_category.isin(list(STATE))]
    sym = pd.read_csv(SPAN).drop_duplicates("gene_id").set_index("gene_id").gene_name
    rows = []
    for s in sorted(o.sampleID.astype(str).unique()):
        f = LIBS / f"{s}.npz"
        if not f.exists():
            continue
        z = np.load(f, allow_pickle=True)
        names = pd.Index([sym.get(g, g) for g in z["genes"].astype(str)])
        idx = pd.Index([f"{b}-{s}" for b in z["barcodes"].astype(str)])
        sub = o[o.sampleID.astype(str) == s]
        hit = idx.get_indexer(sub.index)
        ok = hit >= 0
        for mode, tag in (("GeneFull_Ex50pAS", "realigned"), ("Gene", "realigned_exon")):
            X = sp.csr_matrix((z[f"{mode}_data"], z[f"{mode}_indices"], z[f"{mode}_indptr"]),
                              shape=tuple(z["shape"]))[hit[ok]]
            df = sub[ok][KEEP].astype(str).reset_index(drop=True)
            df["source"] = tag
            df["total"] = np.asarray(X.sum(1)).ravel()
            for g in GENES:
                df[g] = X[:, int(np.where(names == g)[0][0])].toarray().ravel()
            rows.append(df)
        print(s, f"{ok.sum()} of {len(sub)} cells", flush=True)
    d = pd.concat(rows, ignore_index=True)
    d.to_parquet(path, index=False)
    return d


def released():
    d = pd.read_parquet(EXT_CELLS, columns=KEEP + ["total"] + GENES)
    d = d[d.study.isin(["Martin2019", "Kong2023", "Parikh2019"]) & d.sample_category.isin(list(STATE))]
    d = d.astype({c: str for c in KEEP})
    return d.assign(source="released")


def per_donor(d):
    d = d.assign(state=d.sample_category.map(STATE),
                 pop=np.where(d.level_1_annot == "Epithelial", d.level_3_annot,
                              np.where(d.level_2_annot == "Fibroblast", "Fibroblast", "")),
                 isg=d[ISG].sum(1))
    d = d[d["pop"] != ""]
    g = d.groupby(["source", "study", "organ_unified", "pop", "donorID_unified", "state"])
    t = g.agg(n=("total", "size"), total=("total", "sum"), antxr2=("ANTXR2", "sum"), isg=("isg", "sum")).reset_index()
    for c in ("antxr2", "isg"):
        t[c + "_cp10k"] = t[c] / t.total * 1e4
    w = t.pivot_table(index=["source", "study", "organ_unified", "pop", "donorID_unified"], columns="state",
                      values=["n", "antxr2_cp10k", "isg_cp10k", "antxr2"]).dropna()
    w.columns = [f"{a}_{b}" for a, b in w.columns]
    w = w[(w.n_I >= MIN_CELLS) & (w.n_U >= MIN_CELLS)].reset_index()
    for c in ("antxr2", "isg"):
        with np.errstate(divide="ignore"):
            w[f"lfc_{c}"] = np.log2(w[f"{c}_cp10k_I"] / w[f"{c}_cp10k_U"])
    return w.replace([np.inf, -np.inf], np.nan)


def tests(w):
    rows = []

    def one(x, key):
        for c in ("antxr2", "isg"):
            v = x[f"lfc_{c}"].dropna()
            if len(v) < 3:
                continue
            rows.append(dict(**key, readout=c, donors=len(v), mean_lfc=v.mean(), median_lfc=v.median(),
                             n_up=int((v > 0).sum()), p=wilcoxon(v).pvalue))
    for (src, study, organ, pop), x in w.groupby(["source", "study", "organ_unified", "pop"]):
        one(x, dict(source=src, study=study, organ=organ, pop=pop))
    # combined: every patient once per population (released + Martin re-aligned for Martin)
    comb = pd.concat([w[(w.source == "released") & (w.study != "Martin2019")], w[w.source == "realigned"]])
    comb = comb.assign(site=np.where(comb.organ_unified == "ileum", "ileum", "colon"))
    for (site, pop), x in comb.groupby(["site", "pop"]):
        one(x, dict(source="combined", study="all", organ=site, pop=pop))
    return pd.DataFrame(rows)


def main():
    d = pd.concat([released(), martin_realigned()], ignore_index=True)
    w = per_donor(d)
    w.to_csv(OUT / "paired_donors.csv", index=False)
    t = tests(w)
    t.to_csv(OUT / "paired_tests.csv", index=False)
    pd.set_option("display.width", 220)
    pd.set_option("display.max_rows", 200)
    print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
