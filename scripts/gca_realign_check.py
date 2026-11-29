"""Check re-aligned libraries (gca_realign_queue.py) against the released GCA
Extended+ counts for the same cells: the exon-only (Gene) re-count should
reproduce them (released counts are STARsolo Gene after CellBender; Kong-style
author matrices are not in the queue). Also reports each library's library-size
gain and ANTXR2 shift when intronic reads are counted.

    python gca_realign_check.py [sampleID ...]   (default: all done libraries)
    -> /data/antxr2/realign/libs_check.csv
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr

R = Path("/data/antxr2/realign")
GCA = Path("/data/antxr2/raw/gut_cell_atlas/extended_plus.h5ad")
FEATURES = ["Gene", "GeneFull_Ex50pAS", "GeneFull"]


def load_lib(lib):
    z = np.load(R / "libs" / f"{lib}.npz", allow_pickle=True)
    shape = tuple(z["shape"])
    mats = {f: sp.csr_matrix((z[f"{f}_data"], z[f"{f}_indices"], z[f"{f}_indptr"]), shape=shape) for f in FEATURES}
    return z["barcodes"], z["genes"], mats


def released(lib, barcodes):
    with h5py.File(GCA, "r") as f:
        g = f["obs"]
        c = g["sampleID"]
        cats = np.array([x.decode() for x in c["categories"][:]])
        rows = np.where(c["codes"][:] == np.where(cats == lib)[0][0])[0]
        idx = np.array([x.decode().split("-")[0] for x in g[g.attrs["_index"]][rows]])
        pos = pd.Series(rows, index=idx)
        rows = pos[barcodes].values
        X = f["raw/X"]
        ip = X["indptr"]
        genes = np.array([x.decode() for x in f["raw/var"][f["raw/var"].attrs["_index"]][:]])
        data, ind, ptr = [], [], [0]
        for r in rows:
            a, b = ip[r], ip[r + 1]
            data.append(X["data"][a:b]); ind.append(X["indices"][a:b]); ptr.append(ptr[-1] + b - a)
    return sp.csr_matrix((np.concatenate(data), np.concatenate(ind), ptr), shape=(len(rows), len(genes))), genes


def check(lib):
    bc, genes, m = load_lib(lib)
    rel, rgenes = released(lib, bc)
    rpos = pd.Series(np.arange(len(rgenes)), index=rgenes)
    common = [i for i, g in enumerate(genes) if g in rpos.index]
    e = np.asarray(m["Gene"][:, common].sum(0)).ravel()
    r = np.asarray(rel[:, rpos[genes[common]].values].sum(0)).ravel()
    ok = (e + r) > 0
    te, tr = np.asarray(m["Gene"][:, common].sum(1)).ravel(), np.asarray(rel.sum(1)).ravel()
    tf = np.asarray(m["GeneFull_Ex50pAS"].sum(1)).ravel()
    gi = np.where(genes == "ENSG00000163297")[0]  # ANTXR2
    a_e = m["Gene"][:, gi].sum() / te.sum() if len(gi) else np.nan
    a_f = m["GeneFull_Ex50pAS"][:, gi].sum() / tf.sum() if len(gi) else np.nan
    return dict(sampleID=lib, cells=len(bc), gene_spearman=spearmanr(e[ok], r[ok])[0],
                cell_total_spearman=spearmanr(te, tr)[0], median_released_over_recount=np.median(tr / np.maximum(te, 1)),
                library_gain=tf.sum() / m["Gene"].sum(), antxr2_log2_share_shift=np.log2(a_f / a_e) if a_e else np.nan)


if __name__ == "__main__":
    libs = sys.argv[1:] or sorted(p.stem for p in (R / "libs").glob("*.npz"))
    t = pd.DataFrame([check(l) for l in libs])
    p = R / "libs_check.csv"
    if p.exists():
        old = pd.read_csv(p)
        t = pd.concat([old[~old.sampleID.isin(t.sampleID)], t])
    t.to_csv(p, index=False)
    print(t.round(3).to_string(index=False))
