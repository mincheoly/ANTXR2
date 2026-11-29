"""Cell-type-dependent induction: which TF activities mark the responding cell
types? (user 2026-11-29: "bring back TF regulons"; overlap with the enhancer
search in mechanism_enhancers.py is the goal.)

Responders vs non-responders within one experiment, at baseline (unstimulated),
so dose, donors and platform are shared:
  Kang 2018 PBMC (GSE96583): CD14+ monocytes, dendritic cells (up) vs
      FCGR3A+ monocytes, B, CD4 T, CD8 T cells (not up). Same lineage control:
      CD14+ vs FCGR3A+ monocytes.
  HTEC (GSE274751): ciliated (up) vs basal, club (not up), control samples.
TF activity: decoupler ULM on pseudobulk log-CPM per cell type x donor with
CollecTRI regulons (signed; genesets/programs_long.csv). A TF is a responder
marker in an experiment if its mean activity is higher in EVERY responder
type than in EVERY non-responder type; ranked by the smallest such margin.

    -> /data/antxr2/mechanism/{tf_kang.csv, tf_htec.csv, tf_candidates.csv}
"""
from pathlib import Path

import decoupler as dc
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

import program_htec_ifn as H

OUT = Path("/data/antxr2/mechanism")
KANG = Path("/data/antxr2/raw/kang_gse96583")
LIB = Path(__file__).resolve().parents[1] / "genesets" / "programs_long.csv"


def net():
    lib = pd.read_csv(LIB)
    n = lib[lib.collection == "collectri"][["program", "gene", "sign"]]
    return n.rename(columns={"program": "source", "gene": "target", "sign": "weight"}).drop_duplicates(["source", "target"])


def pseudobulk(X, genes, keys):
    """sum counts per group -> log1p CPM, groups x genes DataFrame."""
    k = pd.Series(keys)
    codes, uniq = pd.factorize(k)
    G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
    S = np.asarray((G @ X).todense())
    cpm = S / S.sum(1, keepdims=True) * 1e6
    return pd.DataFrame(np.log1p(cpm), index=uniq, columns=genes)


def kang():
    genes = pd.read_csv(KANG / "GSE96583_batch2.genes.tsv.gz", sep="\t", header=None)[1].values
    meta = pd.read_csv(KANG / "GSE96583_batch2.total.tsne.df.tsv.gz", sep="\t")
    X = sp.csr_matrix(scipy.io.mmread(KANG / "GSM2560248_2.1.mtx.gz").T)
    b = pd.read_csv(KANG / "GSM2560248_barcodes.tsv.gz", header=None)[0].values
    m = meta[(meta.stim == "ctrl") & (meta.multiplets == "singlet")]
    m = m.loc[m.index.intersection(b)]
    X = X[pd.Series(np.arange(len(b)), index=b)[m.index].values]
    keys = (m.cell + "|" + m.ind.astype(str)).values
    n = pd.Series(keys).value_counts()
    keep = np.isin(keys, n[n >= 20].index)
    pb = pseudobulk(X[keep], pd.Index(genes), keys[keep])
    pb = pb.loc[:, ~pb.columns.duplicated()]
    return pb


def htec():
    X, o, genes = H.load()
    m = (o.stim == "control").values
    X, o = X[m], o[m]
    keys = (o.ct + "|" + o.donor).values
    pb = pseudobulk(X, pd.Index(genes), keys)
    return pb.loc[:, ~pb.columns.duplicated()]


def activity(pb, n):
    import anndata as ad
    a = ad.AnnData(pb)
    dc.mt.ulm(a, n, tmin=10)
    act = a.obsm["score_ulm"]
    act.index = pb.index
    return act


def markers(act, up, down):
    ct = act.index.str.split("|").str[0]
    mean = act.groupby(ct.values).mean()
    margin = mean.loc[up].min() - mean.loc[down].max()
    out = pd.DataFrame({"margin": margin, **{f"mean_{c}": mean.loc[c] for c in up + down}})
    return out.sort_values("margin", ascending=False)


def main():
    n = net()
    k = markers(activity(kang(), n), ["CD14+ Monocytes", "Dendritic cells"],
                ["FCGR3A+ Monocytes", "B cells", "CD4 T cells", "CD8 T cells"])
    k.to_csv(OUT / "tf_kang.csv")
    h = markers(activity(htec(), n), ["ciliated"], ["basal", "club"])
    h.to_csv(OUT / "tf_htec.csv")
    both = k[["margin"]].join(h[["margin"]], lsuffix="_kang", rsuffix="_htec", how="inner")
    both = both[(both.margin_kang > 0) & (both.margin_htec > 0)]
    both["score"] = both.min(1)
    both = both.sort_values("score", ascending=False)
    both.to_csv(OUT / "tf_candidates.csv")
    print("Kang responder markers:", (k.margin > 0).sum(), "of", len(k), "| HTEC:", (h.margin > 0).sum(), "of", len(h),
          "| both:", len(both))
    pd.set_option("display.width", 200)
    print(both.head(40).round(2).to_string())


if __name__ == "__main__":
    main()
