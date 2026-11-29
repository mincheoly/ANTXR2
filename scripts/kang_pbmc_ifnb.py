"""Figure 3 (means only, user 2026-11-29): does type I IFN raise ANTXR2 in immune
cells? Kang et al. 2018 (GEO GSE96583, batch 2): PBMCs from 8 lupus patients,
pooled, unstimulated vs IFN-beta 6 h, 10x 3' v2 (Cell Ranger 1.x, exon-only);
donors demultiplexed by genotype (demuxlet), author cell-type labels. All cell
types are stimulated side by side at the same dose in the same donors, so cell
type is the only thing that differs between them.

Per cell type x donor x condition: pooled ANTXR2 per 10k (sum UMI / sum library
size), singlets only, >= MIN_CELLS cells in both conditions. log2(stim / ctrl)
per donor; mean, donors up, paired Wilcoxon (exact) and paired t over donors.
ISG scale: the same for MX1, ISG15, IFIT1, and the ANTXR2 / MX1 log-ratio.

    -> /data/antxr2/kang/{donor.csv, summary.csv}
"""
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from scipy.stats import ttest_rel, wilcoxon

RAW = Path("/data/antxr2/raw/kang_gse96583")
OUT = Path("/data/antxr2/kang")
OUT.mkdir(parents=True, exist_ok=True)
GENES = ["ANTXR2", "MX1", "ISG15", "IFIT1"]
MIN_CELLS = 20


def load():
    genes = pd.read_csv(RAW / "GSE96583_batch2.genes.tsv.gz", sep="\t", header=None)[1].values
    meta = pd.read_csv(RAW / "GSE96583_batch2.total.tsne.df.tsv.gz", sep="\t")
    parts = []
    for mtx, bc, stim in (("GSM2560248_2.1.mtx.gz", "GSM2560248_barcodes.tsv.gz", "ctrl"),
                          ("GSM2560249_2.2.mtx.gz", "GSM2560249_barcodes.tsv.gz", "stim")):
        X = sp.csr_matrix(scipy.io.mmread(RAW / mtx).T)
        b = pd.read_csv(RAW / bc, header=None)[0].values
        m = meta[meta.stim == stim].copy()
        m = m.loc[m.index.intersection(b)]
        pos = pd.Series(np.arange(len(b)), index=b)[m.index].values
        Xs = X[pos]
        d = m[["ind", "stim", "cell", "multiplets"]].reset_index(names="barcode")
        d["total"] = np.asarray(Xs.sum(1)).ravel()
        for g in GENES:
            d[g] = Xs[:, int(np.where(genes == g)[0][0])].toarray().ravel()
        parts.append(d)
    return pd.concat(parts, ignore_index=True)


def main():
    c = load()
    c = c[c.multiplets == "singlet"]
    g = c.groupby(["cell", "ind", "stim"])
    t = g.agg(n=("total", "size"), total=("total", "sum"), **{g_: (g_, "sum") for g_ in GENES}).reset_index()
    for g_ in GENES:
        t[f"{g_}_per10k"] = t[g_] / t.total * 1e4
    w = t.pivot_table(index=["cell", "ind"], columns="stim",
                      values=["n", "ANTXR2"] + [f"{g_}_per10k" for g_ in GENES]).dropna()
    w.columns = [f"{a}_{b}" for a, b in w.columns]
    w = w[(w.n_ctrl >= MIN_CELLS) & (w.n_stim >= MIN_CELLS)].reset_index()
    for g_ in GENES:
        with np.errstate(divide="ignore"):
            w[f"lfc_{g_}"] = np.log2(w[f"{g_}_per10k_stim"] / w[f"{g_}_per10k_ctrl"])
    w = w.replace([np.inf, -np.inf], np.nan)
    w.to_csv(OUT / "donor.csv", index=False)
    rows = []
    for cell, x in w.groupby("cell"):
        v = x.lfc_ANTXR2.dropna()
        rows.append(dict(cell=cell, donors=len(v), cells_ctrl=int(x.n_ctrl.sum()), cells_stim=int(x.n_stim.sum()),
                         antxr2_umis_ctrl=int(x.ANTXR2_ctrl.sum()), antxr2_umis_stim=int(x.ANTXR2_stim.sum()),
                         antxr2_per10k_ctrl=x.ANTXR2_per10k_ctrl.mean(), mean_lfc_antxr2=v.mean(),
                         fold=2 ** v.mean(), up=int((v > 0).sum()),
                         p_wilcoxon=wilcoxon(v).pvalue if len(v) >= 5 else np.nan,
                         p_t=ttest_rel(np.log2(x.ANTXR2_per10k_stim.clip(1e-3)),
                                       np.log2(x.ANTXR2_per10k_ctrl.clip(1e-3))).pvalue if len(v) >= 3 else np.nan,
                         mean_lfc_MX1=x.lfc_MX1.mean(), mean_lfc_ISG15=x.lfc_ISG15.mean(),
                         antxr2_over_mx1=v.mean() / x.lfc_MX1.mean()))
    s = pd.DataFrame(rows).sort_values("mean_lfc_antxr2", ascending=False)
    s.to_csv(OUT / "summary.csv", index=False)
    pd.set_option("display.width", 250)
    print(s.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
