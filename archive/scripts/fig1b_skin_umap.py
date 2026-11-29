"""Integrated UMAP for the dermal fibroblast atlas (108k cells). The file's stored
X_umap is a 5 x 5 grid of separate per-study embeddings (range 0-6 x -5-1, 25
studies), so it cannot carry a feature plot.

Raw counts (raw/X, read directly: the file's X is stored dense, ~8 GB) ->
normalise to 1e4, log1p -> 3,000 HVGs (scanpy 'seurat', batch = study) ->
ComBat by study (scanpy built-in; harmonypy is not installed on this host) ->
scale (max 10) -> PCA 50 -> kNN (15) -> UMAP.

    -> /data/antxr2/fig1/skin_umap.npy   (cells x 2, same order as the h5ad)
"""
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from anndata.experimental import sparse_dataset

H5 = "/data/antxr2/raw/skin/dermal_fibroblast_atlas.h5ad"
OUT = Path("/data/antxr2/fig1/skin_umap.npy")
STUDY = "Author"

with h5py.File(H5, "r") as f:
    X = sparse_dataset(f["raw/X"])[:]
    g = f["raw/var"]
    genes = [x.decode() for x in g[g.attrs["_index"]][:]]
    o = f["obs"]
    c = o[STUDY]
    cats = np.array([x.decode() for x in c["categories"][:]])
    study = cats[c["codes"][:]]
a = ad.AnnData(X=X.astype(np.float32), obs=pd.DataFrame({"study": study}), var=pd.DataFrame(index=genes))
print(a, a.obs.study.nunique(), "studies", flush=True)
sc.pp.normalize_total(a, target_sum=1e4)
sc.pp.log1p(a)
sc.pp.highly_variable_genes(a, n_top_genes=3000, flavor="seurat", batch_key="study")   # seurat_v3 needs skmisc
a = a[:, a.var.highly_variable].copy()
sc.pp.combat(a, key="study")
sc.pp.scale(a, max_value=10)
sc.tl.pca(a, n_comps=50)
sc.pp.neighbors(a, n_neighbors=15, n_pcs=50)
sc.tl.umap(a, random_state=0)
np.save(OUT, a.obsm["X_umap"])
print(f"-> {OUT}", flush=True)
