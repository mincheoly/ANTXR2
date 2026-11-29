"""Intron-counting inflation measured on the same reads (gca_realign.sh output).

For each re-aligned GCA library, cells are the GCA healthy-reference cells of
that sample (obs index "<barcode>-<sampleID>"), with GCA annotations. Per group
(level_1_annot; fibroblasts as level_2 "Fibroblast") and gene:
  lf_raw   = log2(GeneFull_Ex50pAS UMIs / Gene UMIs)                (pooled)
  lf_share = log2 of the same ratio after each matrix is scaled to its own
             library size, i.e. the shift a CP10k value takes when intronic
             reads are counted (what the Figure 1 comparisons need).
Genes need >= MIN_UMI exon-only UMIs in the group. Also: unspliced fraction
per group (Velocyto), and a check that the exon-only counts reproduce the
released GCA counts for the same cells (released counts are post-CellBender).

    -> /data/antxr2/realign/factors/{factors.parquet, groups.csv, check_released.csv}
Usage: python gca_realign_factors.py <sample> [<sample> ...]
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from scipy.stats import spearmanr

from program_config import gene_spans

R = Path("/data/antxr2/realign")
OUT = R / "factors"
OUT.mkdir(exist_ok=True)
GCA = Path("/data/antxr2/raw/gut_cell_atlas/healthy_reference.h5ad")
FEATURES = {"exon": "Gene", "full": "GeneFull_Ex50pAS", "full_any": "GeneFull"}
MIN_UMI = 20


# The queue (gca_realign_queue.py) writes one npz per library instead of the
# Solo.out tree gca_realign.sh produced, so prefer the npz and fall back to
# Solo.out for the three samples that predate the queue. Added 2026-11-29.
FEATURES_TSV = R / "out" / "GSM5005046" / "full" / "Solo.out" / "Gene" / "raw" / "features.tsv"
_SYMBOLS = None


def gene_symbols():
    """gene_id -> symbol, from the shared STAR reference (npz stores IDs only)."""
    global _SYMBOLS
    if _SYMBOLS is None:
        ft = pd.read_csv(FEATURES_TSV, header=None, sep="\t")
        _SYMBOLS = pd.Series(ft[1].values, index=ft[0].values)
    return _SYMBOLS


def read_npz(sample, feature):
    z = np.load(R / "libs" / f"{sample}.npz", allow_pickle=True)
    shape = tuple(z["shape"])
    X = sp.csr_matrix((z[f"{feature}_data"], z[f"{feature}_indices"], z[f"{feature}_indptr"]), shape=shape)
    gid = np.asarray(z["genes"], dtype=object)
    sym = gene_symbols().reindex(gid).values
    return X, np.asarray(z["barcodes"], dtype=object), gid, sym


def read_solo(sample, feature):
    if (R / "libs" / f"{sample}.npz").exists():
        return read_npz(sample, feature)
    d = R / "out" / sample / "full" / "Solo.out" / feature / "raw"
    mtx = d / "matrix.mtx.gz" if (d / "matrix.mtx.gz").exists() else d / "matrix.mtx"
    X = sp.csr_matrix(scipy.io.mmread(mtx).T)  # cells x genes
    bc = pd.read_csv(d / "barcodes.tsv", header=None)[0].values
    ft = pd.read_csv(d / "features.tsv", header=None, sep="\t")
    return X, bc, ft[0].values, ft[1].values


def read_velocyto(sample):
    """Spliced/unspliced counts, or None: the queue does not run Velocyto, so
    unspliced_frac is only available for the pre-queue Solo.out samples."""
    d = R / "out" / sample / "full" / "Solo.out" / "Velocyto" / "raw"
    if not d.exists():
        return None
    out = {}
    for k in ("spliced", "unspliced", "ambiguous"):
        p = d / f"{k}.mtx.gz" if (d / f"{k}.mtx.gz").exists() else d / f"{k}.mtx"
        out[k] = sp.csr_matrix(scipy.io.mmread(p).T)
    return out


def gca_cells(sample):
    """obs rows of this sample: barcode, annotations, row index into raw/X."""
    with h5py.File(GCA, "r") as f:
        g = f["obs"]

        def col(k):
            c = g[k]
            cats = np.array([x.decode() for x in c["categories"][:]])
            return cats[c["codes"][:]]
        sid = col("sampleID")
        rows = np.where(sid == sample)[0]
        if len(rows) == 0:
            return None, None, None  # not in the healthy reference (17 of the 122 are extended_plus only)
        idx = np.array([x.decode() for x in g[g.attrs["_index"]][rows]])
        obs = pd.DataFrame({"row": rows, "barcode": [i.split("-")[0] for i in idx],
                            "level_1": col("level_1_annot")[rows], "level_2": col("level_2_annot")[rows],
                            "level_3": col("level_3_annot")[rows], "assay": col("assay")[rows]})
        X = f["raw/X"]
        indptr = X["indptr"]
        genes = np.array([x.decode() for x in f["raw/var"][f["raw/var"].attrs["_index"]][:]])
        data, ind, ptr = [], [], [0]
        for r in rows:
            a, b = indptr[r], indptr[r + 1]
            data.append(X["data"][a:b])
            ind.append(X["indices"][a:b])
            ptr.append(ptr[-1] + b - a)
        rel = sp.csr_matrix((np.concatenate(data), np.concatenate(ind), ptr), shape=(len(rows), len(genes)))
    return obs, rel, genes


def groups_of(obs):
    g = {k: (obs.level_1 == k).values for k in obs.level_1.unique()}
    g["Fibroblast"] = (obs.level_2 == "Fibroblast").values
    return {k: v for k, v in g.items() if v.sum() >= 30}


def run(sample):
    obs, rel, rel_genes = gca_cells(sample)
    if obs is None:
        print(f"{sample}: no cells in the healthy reference, skipped", flush=True)
        return None
    mats, keep, pos = {}, None, None
    for key, feat in FEATURES.items():
        X, bc, gid, sym = read_solo(sample, feat)
        p = pd.Series(np.arange(len(bc)), index=bc)
        k = obs.barcode.isin(p.index).values
        # all three features must share one barcode axis, or the matrices below
        # would be row-misaligned against each other and against obs/rel
        if keep is None:
            keep, pos = k, p
        elif not np.array_equal(k, keep):
            raise RuntimeError(f"{sample}: {feat} barcode set differs from {list(FEATURES.values())[0]}")
        mats[key] = X[pos[obs.barcode[keep]].values]
    obs = obs[keep].reset_index(drop=True)
    rel = rel[np.where(keep)[0]]
    if keep.sum() == 0:
        print(f"{sample}: none of {len(keep)} GCA cells found in the re-count, skipped", flush=True)
        return None
    raw_vel = read_velocyto(sample)
    vel = {k: v[pos[obs.barcode].values] for k, v in raw_vel.items()} if raw_vel else None
    print(f"{sample}: {keep.sum()} of {len(keep)} GCA cells found; assay {obs.assay.iloc[0]}", flush=True)

    # check: exon-only re-count vs released counts, same cells and genes
    rpos = pd.Series(np.arange(len(rel_genes)), index=rel_genes)
    common = [i for i, g in enumerate(gid) if g in rpos.index]
    e = np.asarray(mats["exon"][:, common].sum(0)).ravel()
    r_ = np.asarray(rel[:, rpos[gid[common]].values].sum(0)).ravel()
    ok = (e + r_) > 0
    tot_e, tot_r = np.asarray(mats["exon"].sum(1)).ravel(), np.asarray(rel.sum(1)).ravel()
    chk = dict(sample=sample, cells=len(obs), gene_spearman=spearmanr(e[ok], r_[ok])[0],
               cell_total_spearman=spearmanr(tot_e, tot_r)[0], median_total_ratio=np.median(tot_r / np.maximum(tot_e, 1)))

    span = np.log10(gene_spans())
    span = span[~span.index.duplicated()]
    groups = groups_of(obs)
    if not groups:
        print(f"{sample}: no group reaches 30 cells ({len(obs)} in-scope cells), skipped", flush=True)
        return None
    rows, grows = [], []
    for gname, m in groups.items():
        pooled = {k: np.asarray(v[m].sum(0)).ravel() for k, v in mats.items()}
        tot = {k: v.sum() for k, v in pooled.items()}
        sel = pooled["exon"] >= MIN_UMI
        lf_raw = np.log2(pooled["full"][sel] / pooled["exon"][sel])
        lf_share = lf_raw - np.log2(tot["full"] / tot["exon"])
        df = pd.DataFrame({"sample": sample, "group": gname, "gene_id": gid[sel], "gene": sym[sel],
                           "exon_umi": pooled["exon"][sel], "full_umi": pooled["full"][sel],
                           "full_any_umi": pooled["full_any"][sel], "lf_raw": lf_raw, "lf_share": lf_share})
        rows.append(df)
        v = {k: float(x[m].sum()) for k, x in vel.items()} if vel else None
        s = df.set_index("gene").lf_share
        s = s[~s.index.duplicated()]
        on = s.index.isin(span.index)
        a2 = s.get("ANTXR2", np.nan)
        grows.append(dict(sample=sample, group=gname, cells=int(m.sum()), n_genes=int(sel.sum()),
                          library_gain=tot["full"] / tot["exon"],
                          unspliced_frac=(v["unspliced"] / sum(v.values())) if v else np.nan,
                          rho_span=spearmanr(s[on], span[s.index[on]])[0],
                          antxr2_lf_share=a2, antxr2_pct=(s < a2).mean() * 100 if np.isfinite(a2) else np.nan))
    return pd.concat(rows), pd.DataFrame(grows), chk


if __name__ == "__main__":
    res = [r for r in (run(s) for s in sys.argv[1:]) if r is not None]
    if not res:
        sys.exit("no sample produced factors")
    print(f"\n{len(res)} of {len(sys.argv) - 1} samples produced factors", flush=True)
    fac = pd.concat([r[0] for r in res])
    grp = pd.concat([r[1] for r in res])
    chk = pd.DataFrame([r[2] for r in res])
    # merge with previous samples' outputs
    for name, new, key in [("factors.parquet", fac, ["sample", "group", "gene_id"]),
                           ("groups.csv", grp, ["sample", "group"]), ("check_released.csv", chk, ["sample"])]:
        p = OUT / name
        if p.exists():
            old = pd.read_parquet(p) if name.endswith("parquet") else pd.read_csv(p)
            new = pd.concat([old[~old["sample"].isin(new["sample"])], new])
        (new.to_parquet(p, index=False) if name.endswith("parquet") else new.to_csv(p, index=False))
    pd.set_option("display.width", 200)
    print(chk.round(3).to_string(index=False))
    print(grp.round(3).to_string(index=False))
