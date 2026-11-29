"""Where in the ANTXR2 locus could a cell-type-dependent IFN response come from?
(user 2026-11-29; rank 1 = enhancer search, rank 2 = TF regulons, overlap wanted)

Inputs, written by the steps logged in story/STORY.md §4 "Mechanism":
  chipatlas_regions.csv   STAT1 / STAT2 / IRF9 / IRF1 ChIP-Atlas peaks (q < 1e-5)
                          in chr4:79.85-80.20 Mb, merged into regions
  encode_accessibility.csv  ENCODE DNase-seq peak overlap of each region, per
                          primary cell type (up to 5 experiments each)
  tf_kang.csv, tf_htec.csv  mechanism_tf.py: regulon activity margin, responder
                          vs non-responder cell types at baseline
Steps here:
1. Candidate elements: regions bound by IFN TFs and accessible in responder
   cell types (fibroblasts, CD14+ monocytes, bronchial epithelium) but mostly
   closed in non-responders (T, B, NK). Fraction open per cell type.
2. JASPAR 2024 CORE vertebrate motifs scanned in each candidate (+-200 bp
   around the ChIP region; log-odds PWM, relative score >= 0.85, both strands).
3. Overlap: TFs with a motif in a candidate AND a positive responder margin in
   Kang (and HTEC where the TF is detected).

    -> /data/antxr2/mechanism/{candidates.csv, motif_hits.csv, overlap.csv}
"""
import json
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

D = Path("/data/antxr2/mechanism")
RESP = ["fibroblast of dermis", "foreskin fibroblast", "fibroblast of lung", "CD14-positive monocyte",
        "bronchial epithelial cell"]
NONRESP = ["T-cell", "CD4-positive, alpha-beta T cell", "CD8-positive, alpha-beta T cell", "B cell",
           "natural killer cell"]
REL = 0.85


def candidates():
    acc = pd.read_csv(D / "encode_accessibility.csv")
    frac = acc.groupby("cell")[[c for c in acc.columns if c.startswith("r")]].mean()
    reg = pd.read_csv(D / "chipatlas_regions.csv", index_col=0)
    rows = []
    for c in frac.columns:
        r = int(c[1:])
        rows.append(dict(region=r, start=reg.loc[r, "start"], end=reg.loc[r, "end"], n_chip=reg.loc[r, "n_exp"],
                         tfs=reg.loc[r, "tfs"], typeI_exp=reg.loc[r, "typeI_exp"],
                         kb_into_gene=reg.loc[r, "kb_from_canonical_TSS"],
                         open_resp_min=frac.loc[RESP, c].min(), open_nonresp_max=frac.loc[NONRESP, c].max(),
                         open_mono=frac.loc["CD14-positive monocyte", c],
                         open_keratinocyte=frac.loc["keratinocyte", c]))
    t = pd.DataFrame(rows)
    t["specificity"] = t.open_resp_min - t.open_nonresp_max
    return t.sort_values("specificity", ascending=False)


def jaspar():
    mats, name, rows = {}, None, []
    for line in open(D / "jaspar.txt"):
        line = line.strip()
        if line.startswith(">"):
            if name:
                mats[name] = np.array(rows, float)
            name, rows = line[1:], []
        elif line:
            rows.append([float(x) for x in line.split("[")[1].split("]")[0].split()])
    mats[name] = np.array(rows, float)
    out = {}
    for k, m in mats.items():          # rows A C G T x positions
        p = (m + 0.8 * 0.25) / (m.sum(0) + 0.8)
        lo = np.log2(p / 0.25)
        out[k] = (lo, lo.min(0).sum(), lo.max(0).sum())
    return out


def scan(seq, pwms):
    idx = {"A": 0, "C": 1, "G": 2, "T": 3}
    comp = str.maketrans("ACGT", "TGCA")
    hits = []
    for strand, s in (("+", seq), ("-", seq.translate(comp)[::-1])):
        x = np.array([idx.get(ch, -1) for ch in s])
        for name, (lo, mn, mx) in pwms.items():
            w = lo.shape[1]
            if len(x) < w:
                continue
            win = np.lib.stride_tricks.sliding_window_view(x, w)
            ok = (win >= 0).all(1)
            sc = np.where(ok, lo[np.clip(win, 0, 3), np.arange(w)].sum(1), -np.inf)
            rel = (sc - mn) / (mx - mn)
            for i in np.where(rel >= REL)[0]:
                pos = i if strand == "+" else len(s) - i - w
                hits.append(dict(motif=name, strand=strand, pos=int(pos), rel=float(rel[i])))
    return hits


def main():
    t = candidates()
    t.to_csv(D / "candidates.csv", index=False)
    pd.set_option("display.width", 230)
    print(t.round(2).to_string(index=False))
    # r9 is the only element passing specificity >= 0.5; r26 (STAT-bound in monocytes, open in
    # monocytes and bronchial epithelium) is kept as a secondary candidate
    cand = t[((t.specificity >= 0.5) | ((t.open_mono == 1) & (t.specificity > 0))) & (t.n_chip >= 5)]
    pwms = jaspar()
    hits = []
    for r in cand.itertuples():
        a, b = int(r.start) - 200, int(r.end) + 200
        url = f"https://rest.ensembl.org/sequence/region/human/4:{a}..{b}:1?content-type=text/plain"
        seq = urllib.request.urlopen(url, timeout=60).read().decode().strip().upper()
        for h in scan(seq, pwms):
            h.update(region=r.region, genomic=a + h["pos"])
            hits.append(h)
    hits = pd.DataFrame(hits)
    hits["tf"] = hits.motif.astype(str).str.split(n=1).str[1].str.upper()
    hits.to_csv(D / "motif_hits.csv", index=False)
    k = pd.read_csv(D / "tf_kang.csv", index_col=0).margin
    h = pd.read_csv(D / "tf_htec.csv", index_col=0).margin
    rows = []
    for (reg, tf), x in hits.groupby(["region", "tf"]):
        parts = tf.split("::")
        mk = max((k.get(p, np.nan) for p in parts), key=lambda v: -np.inf if np.isnan(v) else v)
        mh = max((h.get(p, np.nan) for p in parts), key=lambda v: -np.inf if np.isnan(v) else v)
        rows.append(dict(region=reg, tf=tf, n_sites=len(x), best_rel=x.rel.max(), margin_kang=mk, margin_htec=mh))
    o = pd.DataFrame(rows)
    o["overlap"] = (o.margin_kang > 0) & ~(o.margin_htec < 0)
    o = o.sort_values(["overlap", "margin_kang"], ascending=False)
    o.to_csv(D / "overlap.csv", index=False)
    ifn = hits[hits.tf.str.contains("STAT|IRF")].groupby(["region", "tf"]).rel.max().round(3)
    print("IFN-family motifs in candidates:\n", ifn.to_string())
    print(o[o.overlap].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
