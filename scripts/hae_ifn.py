"""Second airway IFN-beta experiment: Bejjani et al. 2026 (bioRxiv 10.64898/2026.05.09.724010;
GEO GSE330155 scRNA, GSE330156 snATAC, GSE330157 multiome). Primary human tracheobronchial
epithelium at air-liquid interface, 1 nM IFN-beta basolateral, 0 / 2 / 6 h; scRNA 4 donors
(A, B, C, E), snATAC 3 donors, multiome 2. Uses the authors' pseudobulk count workbooks
(raw counts per cell type x time x donor), not re-called cells.

1. Means (Figure 3 cell-type tally): ANTXR2 CP10k per cell type x time x donor, with
   column totals as library size; log2(t / 0 h) within donor; MX1 / ISG15 / IFIT1 as the
   ISG scale. RNA is 10x 5' (Cell Ranger 5, exon-only): within-experiment ratios only.
2. Mechanism: accessibility of the candidate elements (mechanism_scatac.REGIONS: r9
   +56 kb STAT element, r26 -69 kb, canonical promoter) per cell type x time, as counts
   in overlapping peaks per million in-peak counts (snATAC and multiome separately).
   Prediction from the blood result: r9 more open in ciliated than in basal / secretory
   cells, which would explain the HTEC responder split.

    python scripts/hae_ifn.py -> /data/antxr2/hae_ifn/{rna_means,rna_ratios,atac_regions}.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

RAW = Path("/data/antxr2/raw/hae_ifn")
OUT = Path("/data/antxr2/hae_ifn")
GENES = ["ANTXR2", "MX1", "ISG15", "IFIT1"]
REGIONS = {"r9 (+56 kb intron)": (80017397, 80017805), "r26 (-69 kb)": (80142354, 80142735),
           "canonical promoter": (80071962, 80073544)}


def split_cols(cols, order):
    """'Basal_0_A' (scRNA / snATAC: type_time_donor) or 'Basal_B_0' (multiome: type_donor_time)."""
    rows = []
    for c in cols:
        parts = c.rsplit("_", 2)
        t, a, b = parts
        time, donor = (a, b) if order == "td" else (b, a)
        rows.append(dict(col=c, cell_type=t, time=int(time), donor=donor))
    return pd.DataFrame(rows)


def rna():
    X = pd.read_excel(RAW / "GSE330155_scRNA_HAEifn_pseudobulk.xlsx", sheet_name="major cell types", index_col=0)
    meta = split_cols(X.columns, "td")
    tot = X.sum(0)
    rows = []
    for _, m in meta.iterrows():
        d = m.to_dict()
        d["umi_total"] = tot[m.col]
        for g in GENES:
            d[f"{g}_umi"] = X.at[g, m.col]
            d[f"{g}_cp10k"] = X.at[g, m.col] / tot[m.col] * 1e4
        rows.append(d)
    M = pd.DataFrame(rows).drop(columns="col")
    M.to_csv(OUT / "rna_means.csv", index=False)
    base = M[M.time == 0].set_index(["cell_type", "donor"])
    R = []
    for _, r in M[M.time > 0].iterrows():
        k = (r.cell_type, r.donor)
        if k not in base.index:
            continue
        b = base.loc[k]
        d = dict(cell_type=r.cell_type, donor=r.donor, time=r.time,
                 antxr2_umi_0h=b.ANTXR2_umi, antxr2_umi_t=r.ANTXR2_umi)
        for g in GENES:
            d[f"log2_{g}"] = np.log2((r[f"{g}_cp10k"] + 1e-3) / (b[f"{g}_cp10k"] + 1e-3))
        R.append(d)
    R = pd.DataFrame(R)
    R.to_csv(OUT / "rna_ratios.csv", index=False)
    pd.set_option("display.width", 220)
    print("ANTXR2 CP10k at 0 h (mean over donors) and UMI:")
    print(M[M.time == 0].groupby("cell_type")[["ANTXR2_cp10k", "ANTXR2_umi", "umi_total"]].mean().round(3))
    s = (R.groupby(["cell_type", "time"])
          .agg(n=("donor", "size"), antxr2_umi_0h=("antxr2_umi_0h", "median"),
               log2_ANTXR2=("log2_ANTXR2", "mean"), up=("log2_ANTXR2", lambda v: int((v > 0).sum())),
               log2_MX1=("log2_MX1", "mean"), log2_ISG15=("log2_ISG15", "mean")))
    print(s.round(2))
    return M, R


def atac():
    out = []
    for f, sheet, order, assay in [
            ("GSE330156_snATAC_HAEifn_pseudobulk.xlsx", "scatac_IFN_bulk_major_group_raw", "td", "snATAC"),
            ("GSE330157_snMultiome_HAEifn_ATAC_pseudobulk.xlsx", "multiome_counts_bulk_raw", "dt", "multiome")]:
        X = pd.read_excel(RAW / f, sheet_name=sheet, index_col=0)
        pk = X.index.to_series().str.replace("chr", "", regex=False).str.split("-", expand=True)
        pk.columns = ["chrom", "start", "end"]
        pk[["start", "end"]] = pk[["start", "end"]].astype(int)
        tot = X.sum(0)
        meta = split_cols(X.columns, order)
        for name, (s, e) in REGIONS.items():
            hit = (pk.chrom == "4") & (pk.start <= e) & (pk.end >= s)
            peaks = ";".join(X.index[hit])
            cnt = X[hit.values].sum(0)
            for _, m in meta.iterrows():
                out.append(dict(assay=assay, region=name, peaks=peaks, cell_type=m.cell_type, time=m.time,
                                donor=m.donor, counts=cnt[m.col], in_peak_total=tot[m.col],
                                per_million=cnt[m.col] / tot[m.col] * 1e6))
    A = pd.DataFrame(out)
    A.to_csv(OUT / "atac_regions.csv", index=False)
    pd.set_option("display.width", 220)
    for assay in ("snATAC", "multiome"):
        a = A[A.assay == assay]
        print(f"\n{assay}: peaks per region:", a.groupby("region").peaks.first().to_dict())
        print(a.pivot_table(index=["region", "cell_type"], columns="time", values="per_million", aggfunc="mean").round(1))
    return A


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    rna()
    atac()
