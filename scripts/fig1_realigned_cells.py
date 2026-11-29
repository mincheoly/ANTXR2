"""Figure 1 inputs from the GCA re-alignment: the same per-cell panel table as
fig1_extract.py writes for gca_healthy, but counted from the re-aligned reads
(gca_realign_queue.py -> /data/antxr2/realign/libs/<sample>.npz).

Libraries: every queue npz, plus the one pre-queue library with a full STARsolo
tree (GSM5005046, Williams 2021 gingiva, 10x 3' v3; audit 2026-11-29: its
re-aligned counts exist, so they replace its released counts).

Cells are the GCA healthy-reference cells of each re-aligned library (obs index
"<barcode>-<sampleID>"), with the healthy reference's annotations. Two atlases:
  gca_realigned       STARsolo GeneFull_Ex50pAS: intron-inclusive, the counting
                      mode of Tabula Sapiens and IBDverse (Cell Ranger >= 7)
  gca_realigned_exon  STARsolo Gene: exon-only, the released GCA mode (a check
                      that the re-count reproduces the released values)
total = UMI sum over all genes in that mode. No CellBender (the released GCA
counts are CellBender-corrected), so ambient RNA is not removed here.

    -> /data/antxr2/fig1/cells/{gca_realigned, gca_realigned_exon}.{parquet, meta.json}
Usage: python fig1_realigned_cells.py
"""
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from fig1_extract import PANEL

LIBS = Path("/data/antxr2/realign/libs")
GCA = Path("/data/antxr2/raw/gut_cell_atlas/healthy_reference.h5ad")
SPAN = Path("/data/antxr2/annotation/gene_span.csv")
OUT = Path("/data/antxr2/fig1/cells")
MODES = {"gca_realigned": "GeneFull_Ex50pAS", "gca_realigned_exon": "Gene"}
PRE_QUEUE = ["GSM5005046"]
SOLO = Path("/data/antxr2/realign/out")


def libraries():
    """(sample, barcodes, gene ids, {mode: cells x genes CSR}) for each re-aligned library."""
    for f in sorted(LIBS.glob("*.npz")):
        z = np.load(f, allow_pickle=True)
        shape = tuple(z["shape"])
        yield f.stem, z["barcodes"].astype(str), z["genes"].astype(str), {
            m: sp.csr_matrix((z[f"{m}_data"], z[f"{m}_indices"], z[f"{m}_indptr"]), shape=shape)
            for m in MODES.values()}
    import scipy.io
    for s in PRE_QUEUE:
        mats, bc, gid = {}, None, None
        for m in MODES.values():
            d = SOLO / s / "full" / "Solo.out" / m / "raw"
            b = pd.read_csv(d / "barcodes.tsv", header=None)[0].values.astype(str)
            g = pd.read_csv(d / "features.tsv", header=None, sep="\t")[0].values.astype(str)
            assert bc is None or (np.array_equal(b, bc) and np.array_equal(g, gid)), s
            bc, gid = b, g
            mats[m] = sp.csr_matrix(scipy.io.mmread(d / "matrix.mtx.gz").T)
        yield s, bc, gid, mats


def main():
    obs = ad.read_h5ad(GCA, backed="r").obs
    obs = obs[[c for c in obs.columns if obs[c].dtype.name == "category" or obs[c].dtype == object]].copy()
    sym = pd.read_csv(SPAN).drop_duplicates("gene_id").set_index("gene_id").gene_name
    parts = {m: [] for m in MODES}
    genes_used = None
    n_lib = n_hit = 0
    for s, barcodes, gids, mats in libraries():
        idx = pd.Index([f"{b}-{s}" for b in barcodes])
        hit = idx.isin(obs.index)
        if not hit.any():
            continue
        n_lib += 1
        n_hit += int(hit.sum())
        names = pd.Index([sym.get(g, g) for g in gids])
        col = {g: int(np.where(names == g)[0][0]) for g in PANEL if (names == g).any()}
        genes_used = list(col) if genes_used is None else genes_used
        o = obs.loc[idx[hit]].reset_index(names="cell_id")
        for atlas, mode in MODES.items():
            X = mats[mode][np.where(hit)[0]]
            df = o.copy()
            df["total"] = np.asarray(X.sum(1)).ravel()
            df["n_genes"] = np.asarray((X > 0).sum(1)).ravel()
            Xp = X[:, [col[g] for g in genes_used]].toarray()
            for k, g in enumerate(genes_used):
                df[g] = Xp[:, k]
            parts[atlas].append(df)
    for atlas, mode in MODES.items():
        df = pd.concat(parts[atlas], ignore_index=True)
        for c in df.columns:
            if df[c].dtype == object:
                df[c] = df[c].astype("category")
        df.to_parquet(OUT / f"{atlas}.parquet", index=False)
        (OUT / f"{atlas}.meta.json").write_text(json.dumps(dict(
            atlas=atlas, source=str(LIBS), starsolo_feature=mode, annotations=str(GCA), n_libraries=n_lib,
            n_cells=len(df), genes=genes_used, missing=[g for g in PANEL if g not in genes_used]), indent=1))
        print(f"{atlas} ({mode}): {n_lib} libraries, {len(df)} cells -> {OUT / atlas}.parquet", flush=True)


if __name__ == "__main__":
    main()
