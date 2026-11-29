"""Figure 1 inputs from the GCA re-alignment: the same per-cell panel table as
fig1_extract.py writes for gca_healthy, but counted from the re-aligned reads
(gca_realign_queue.py -> /data/antxr2/realign/libs/<sample>.npz).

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


def main():
    obs = ad.read_h5ad(GCA, backed="r").obs
    obs = obs[[c for c in obs.columns if obs[c].dtype.name == "category" or obs[c].dtype == object]].copy()
    sym = pd.read_csv(SPAN).drop_duplicates("gene_id").set_index("gene_id").gene_name
    parts = {m: [] for m in MODES}
    genes_used = None
    n_lib = n_hit = 0
    for f in sorted(LIBS.glob("*.npz")):
        s = f.stem
        z = np.load(f, allow_pickle=True)
        idx = pd.Index([f"{b}-{s}" for b in z["barcodes"].astype(str)])
        hit = idx.isin(obs.index)
        if not hit.any():
            continue
        n_lib += 1
        n_hit += int(hit.sum())
        names = pd.Index([sym.get(g, g) for g in z["genes"].astype(str)])
        col = {g: int(np.where(names == g)[0][0]) for g in PANEL if (names == g).any()}
        genes_used = list(col) if genes_used is None else genes_used
        o = obs.loc[idx[hit]].reset_index(names="cell_id")
        for atlas, mode in MODES.items():
            X = sp.csr_matrix((z[f"{mode}_data"], z[f"{mode}_indices"], z[f"{mode}_indptr"]),
                              shape=tuple(z["shape"]))[np.where(hit)[0]]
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
