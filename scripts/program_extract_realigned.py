"""GCA landscape cells from the re-aligned reads (intron-inclusive), so the GCA
replication arm counts reads the way IBDverse does (story A2, item 2).

Same cell selection as program_extract.py's gca_landscape / gca_fetal_fib
adapters (GCA Extended+ obs: postnatal small intestine, level_3_annot in
GCA_LANDSCAPE_POPS, plus level_2 Fibroblast pooled; fetal small-intestine
fibroblasts; and their union), restricted to cells whose library was
re-aligned (gca_realign_queue.py). Counts are STARsolo GeneFull_Ex50pAS from
/data/antxr2/realign/libs/<sample>.npz, genes renamed Ensembl -> symbol (first
occurrence kept). No CellBender (the released counts were CellBender-corrected).
Lymphocyte populations are not extracted (out of scope).

    -> CELLS_DIR/landscape_gca_re/cells_<population>.npz   (program_extract format)
Then: ANTXR2_LANDSCAPE=gca_re ANTXR2_LANDSCAPE_RUN=ref python program_landscape_ref.py all
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from program_config import (CELLS_DIR, GCA_FIB_ALL, GCA_FIB_FETAL, GCA_FIB_LEVEL2, GCA_LINEAGES,  # noqa: E402
                            LANDSCAPE_FIB, pop_slug)

LIBS = Path("/data/antxr2/realign/libs")
OBS = Path("/data/antxr2/raw/gut_cell_atlas/extended_plus.h5ad")
SPAN = Path("/data/antxr2/annotation/gene_span.csv")
OUT = CELLS_DIR / "landscape_gca_re"
EPI = GCA_LINEAGES["epithelial"]


def populations(o):
    si = (o.organ_groups == "Small_intestine").values
    fetal = o.age_unified.astype(str).str.contains("trimester").values
    fib = (o.level_2_annot == GCA_FIB_LEVEL2).values
    pop = np.full(len(o), "", dtype=object)
    epi = si & ~fetal & o.level_3_annot.isin(EPI).values
    pop[epi] = o.level_3_annot.values[epi]
    pop[si & ~fetal & fib] = LANDSCAPE_FIB
    pop[si & fetal & fib] = GCA_FIB_FETAL
    return pop


def main():
    import anndata as ad
    o = ad.read_h5ad(OBS, backed="r").obs
    o = o.assign(pop=populations(o))
    o = o[o["pop"] != ""]
    sym = pd.read_csv(SPAN).drop_duplicates("gene_id").set_index("gene_id").gene_name
    parts, genes, keep = {}, None, None
    for f in sorted(LIBS.glob("*.npz")):
        s = f.stem
        sub = o[o.sampleID.astype(str) == s]
        if sub.empty:
            continue
        z = np.load(f, allow_pickle=True)
        if genes is None:
            names = pd.Index([sym.get(g, g) for g in z["genes"].astype(str)])
            keep = np.where(~names.duplicated())[0]
            genes = np.asarray(names[keep], dtype=str)
        idx = pd.Index([f"{b}-{s}" for b in z["barcodes"].astype(str)])
        hit = idx.get_indexer(sub.index)
        ok = hit >= 0
        k = "GeneFull_Ex50pAS"
        X = sp.csr_matrix((z[f"{k}_data"], z[f"{k}_indices"], z[f"{k}_indptr"]), shape=tuple(z["shape"]))
        X = X[hit[ok]][:, keep].astype(np.float32)
        sub = sub[ok]
        for p in sub["pop"].unique():
            m = (sub["pop"] == p).values
            parts.setdefault(p, []).append((X[m], sub[m]))
        print(s, f"{ok.sum()} of {len(ok)} cells", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)

    def write(p, items):
        X = sp.vstack([x for x, _ in items]).tocsr()
        ob = pd.concat([b for _, b in items])
        cols = dict(cell_type=np.full(X.shape[0], p), donor=ob.donorID_unified, fine=ob.level_3_annot,
                    study=ob.study, age=ob.age_unified, region=ob.organ_unified, assay=ob.assay,
                    disease=ob.disease)
        path = OUT / f"cells_{pop_slug(p)}.npz"
        np.savez(path, data=X.data.astype(np.float32), indices=X.indices.astype(np.int32),
                 indptr=X.indptr.astype(np.int64), shape=np.array(X.shape, dtype=np.int64), genes=genes,
                 total_counts=np.asarray(X.sum(1)).ravel().astype(np.float64),
                 **{c: np.asarray(pd.Series(v).astype(str).values, dtype=str) for c, v in cols.items()})
        print(f"wrote {path}: {X.shape[0]} cells, {ob.donorID_unified.nunique()} donors", flush=True)

    for p, items in parts.items():
        write(p, items)
    write(GCA_FIB_ALL, [(x, b) for p in (LANDSCAPE_FIB, GCA_FIB_FETAL) for x, b in parts.get(p, [])])


if __name__ == "__main__":
    main()
