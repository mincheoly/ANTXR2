"""Is the +56 kb STAT element (r9) open in the responding blood cell types only?
10x Genomics PBMC multiome (granulocyte-sorted 10k; RNA + ATAC in the same
cells, public), so accessibility is read per annotated cell type in one sample.

Cell types from the RNA: k-means clusters (k = 30) on 30 PCs, labelled by marker means (CD14+
monocytes, FCGR3A+ monocytes, cDC, pDC, B, CD4 T, CD8 T, NK). Responders in
Kang 2018: CD14+ monocytes and DCs; non-responders: FCGR3A+ monocytes, B, T.

Accessibility per cell type x region: Tn5 fragments overlapping the region per
million fragments of those cells (from the remote tabix-indexed fragment file),
and the share of cells with >= 1 fragment. Regions: r9 (+56 kb intron), r26
(-69 kb), the canonical promoter (r15, open everywhere: a positive control),
and a 1 kb gene-desert window as background.

    -> /data/antxr2/mechanism/scatac_pbmc.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import scanpy as sc

RAW = Path("/data/antxr2/raw/pbmc_multiome")
URL = ("https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_granulocyte_sorted_10k/"
       "pbmc_granulocyte_sorted_10k_atac_fragments.tsv.gz")
OUT = Path("/data/antxr2/mechanism")
REGIONS = {"r9 (+56 kb intron)": (80017397, 80017805), "r26 (-69 kb)": (80142354, 80142735),
           "r15 canonical promoter": (80071962, 80073544), "background (chr4 desert)": (95000000, 95001000)}
MARKERS = {"CD14+ monocytes": ["CD14", "LYZ", "S100A8", "VCAN"], "FCGR3A+ monocytes": ["FCGR3A", "MS4A7", "CDKN1C"],
           "cDC": ["FCER1A", "CLEC10A", "CD1C"], "pDC": ["LILRA4", "IL3RA", "CLEC4C"],
           "B": ["MS4A1", "CD79A", "BANK1"], "CD4 T": ["CD3E", "IL7R", "CD4"], "CD8 T": ["CD3E", "CD8A", "CD8B"],
           "NK": ["NKG7", "GNLY", "KLRD1"]}


def annotate():
    a = sc.read_10x_h5(RAW / "pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5")
    a.var_names_make_unique()
    a = a[:, a.var.feature_types == "Gene Expression"].copy() if "feature_types" in a.var else a
    sc.pp.filter_cells(a, min_genes=300)
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    raw = a.copy()
    sc.pp.highly_variable_genes(a, n_top_genes=2000)
    a = a[:, a.var.highly_variable].copy()
    sc.pp.scale(a, max_value=10)
    sc.tl.pca(a, n_comps=30)
    # k-means on PCA (scanpy's neighbor graph fails with this scipy version)
    from sklearn.cluster import KMeans
    a.obs["leiden"] = KMeans(n_clusters=30, n_init=10, random_state=0).fit_predict(a.obsm["X_pca"]).astype(str)
    score = pd.DataFrame({ct: np.asarray(raw[:, [g for g in gs if g in raw.var_names]].X.mean(1)).ravel()
                          for ct, gs in MARKERS.items()}, index=raw.obs_names)
    z = (score - score.mean()) / score.std()
    lab = z.groupby(a.obs.leiden.values).mean().idxmax(1)
    cl = pd.Series(lab.reindex(a.obs.leiden.values).values, index=a.obs_names)
    # CD4 vs CD8 T: decide per cluster by CD8A vs CD4 mean
    return cl


def main():
    cl = annotate()
    m = pd.read_csv(RAW / "pbmc_granulocyte_sorted_10k_per_barcode_metrics.csv")
    m = m.set_index("gex_barcode")
    tot = m.atac_fragments.reindex(cl.index)
    bc_type = cl.to_dict()
    tbx = pysam.TabixFile(URL, index=str(RAW / "pbmc_granulocyte_sorted_10k_atac_fragments.tsv.gz.tbi"))
    rows = []
    for name, (s, e) in REGIONS.items():
        per_cell = {}
        for frag in tbx.fetch("chr4", s, e):
            bc = frag.split("\t")[3]
            if bc in bc_type:
                per_cell[bc] = per_cell.get(bc, 0) + 1
        pc = pd.Series(per_cell, dtype=float).reindex(cl.index).fillna(0)
        for ct, idx in cl.groupby(cl).groups.items():
            rows.append(dict(region=name, cell_type=ct, cells=len(idx), fragments=int(pc[idx].sum()),
                             per_million=pc[idx].sum() / tot[idx].sum() * 1e6,
                             cells_with_fragment_pct=(pc[idx] > 0).mean() * 100))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "scatac_pbmc.csv", index=False)
    pd.set_option("display.width", 200)
    print(t.pivot_table(index="cell_type", columns="region", values="per_million").round(1).to_string())
    print(t.pivot_table(index="cell_type", columns="region", values="cells_with_fragment_pct").round(1).to_string())
    print(t.groupby("cell_type").cells.first().to_string())


if __name__ == "__main__":
    main()
