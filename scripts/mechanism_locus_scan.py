"""Locus-wide search for an element whose accessibility matches the responder pattern
in BOTH blood and airway (user 2026-11-29: r9 is weak because ciliated cells go against it).

Elements: every snATAC peak of Bejjani 2026 (GSE330156 pseudobulk peak set) in
chr4:79,850,000-80,200,000 (ANTXR2 plus ~50 kb each side; the same window as the
ChIP-Atlas search). An element can only explain the airway responder if it is a
peak in airway cells, so the airway peak set is the candidate list.

Accessibility:
- airway: counts in the peak per million in-peak counts, per cell type x time x
  donor (snATAC 3 donors, 0 / 2 / 6 h; multiome 2 donors, 0 / 6 h, its own peak set,
  overlap-matched);
- blood: 10x PBMC multiome 10k (one donor, unstimulated), Tn5 fragments in the peak
  per million fragments of each RNA-annotated cell type (mechanism_scatac.annotate),
  and cells with >= 1 fragment.

Responders (means, Figure 3): ciliated (airway, both experiments), CD14+ monocytes,
cDC. Non-responders: secretory (airway, both experiments), FCGR3A+ monocytes,
B, CD4 T, CD8 T, NK. Airway basal cells are excluded (the two experiments disagree).

Criteria, fixed 2026-11-29 before any per-peak value was looked at:
  A  airway: ciliated > secretory in every snATAC donor, at 0 h (baseline) or at 6 h
     (IFN-beta); reported separately. Multiome is replication only.
  B  blood: CD14+ > FCGR3A+ monocytes (Fisher on cells with a fragment, one-sided
     p < 0.05) AND cDC > each of B, CD4 T, CD8 T, NK AND CD14+ > each of them
     (per million).
  A candidate passes A and B. Annotations, not criteria: ChIP-Atlas STAT1 / STAT2 /
  IRF9 / IRF1 binding (any experiment; type I count), and opening under IFN in
  ciliated cells (6 h / 0 h, every donor).
The null for "how many pass by chance" is the pass rate among all locus peaks,
reported alongside.

    python scripts/mechanism_locus_scan.py -> /data/antxr2/mechanism/locus_scan.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from scipy.stats import fisher_exact

import mechanism_scatac as MS

RAW = Path("/data/antxr2/raw/hae_ifn")
OUT = Path("/data/antxr2/mechanism")
LO, HI = 79_850_000, 80_200_000
CANON_TSS = 80_073_500          # canonical promoter (r15) end; gene on the minus strand
LYMPH = ["B", "CD4 T", "CD8 T", "NK"]


def peaks_of(X):
    pk = X.index.to_series().str.replace("chr", "", regex=False).str.split("-", expand=True)
    pk.columns = ["chrom", "start", "end"]
    pk[["start", "end"]] = pk[["start", "end"]].astype(int)
    return pk


def airway():
    X = pd.read_excel(RAW / "GSE330156_snATAC_HAEifn_pseudobulk.xlsx",
                      sheet_name="scatac_IFN_bulk_major_group_raw", index_col=0)
    tot = X.sum(0)
    pk = peaks_of(X)
    sel = (pk.chrom == "4") & (pk.end >= LO) & (pk.start <= HI)
    P = (X[sel.values] / tot * 1e6)
    P.index = [f"{s}-{e}" for s, e in zip(pk.start[sel], pk.end[sel])]
    M = pd.read_excel(RAW / "GSE330157_snMultiome_HAEifn_ATAC_pseudobulk.xlsx",
                      sheet_name="multiome_counts_bulk_raw", index_col=0)
    mt = M.sum(0)
    mp = peaks_of(M)
    msel = (mp.chrom == "4") & (mp.end >= LO) & (mp.start <= HI)
    MP = M[msel.values] / mt * 1e6
    return P, pk[sel], MP, mp[msel]


def blood(elements):
    cl = MS.annotate()
    m = pd.read_csv(MS.RAW / "pbmc_granulocyte_sorted_10k_per_barcode_metrics.csv").set_index("gex_barcode")
    tot = m.atac_fragments.reindex(cl.index)
    bc = cl.to_dict()
    tbx = pysam.TabixFile(MS.URL, index=str(MS.RAW / "pbmc_granulocyte_sorted_10k_atac_fragments.tsv.gz.tbi"))
    per_million, frac, ncell = {}, {}, {}
    groups = cl.groupby(cl).groups
    for name, (s, e) in elements.items():
        per = {}
        for frag in tbx.fetch("chr4", s, e):
            b = frag.split("\t")[3]
            if b in bc:
                per[b] = per.get(b, 0) + 1
        pc = pd.Series(per, dtype=float).reindex(cl.index).fillna(0)
        per_million[name] = {ct: pc[i].sum() / tot[i].sum() * 1e6 for ct, i in groups.items()}
        frac[name] = {ct: int((pc[i] > 0).sum()) for ct, i in groups.items()}
    ncell = {ct: len(i) for ct, i in groups.items()}
    return pd.DataFrame(per_million).T, pd.DataFrame(frac).T, ncell


def chip(elements):
    c = pd.read_csv(OUT / "chipatlas_peaks.csv")
    rows = {}
    for name, (s, e) in elements.items():
        h = c[(c.start <= e) & (c.end >= s)]
        rows[name] = dict(chip_tfs=",".join(sorted(h.tf.unique())), chip_n=len(h), chip_typeI=int(h.typeI.sum()))
    return pd.DataFrame(rows).T


def main():
    P, pk, MP, mp = airway()
    elements = {n: (int(s), int(e)) for n, s, e in zip(P.index, pk.start, pk.end)}
    cols = pd.Series(P.columns).str.rsplit("_", n=2, expand=True)
    cols.columns = ["cell_type", "time", "donor"]
    cols.index = P.columns
    donors = sorted(cols.donor.unique())

    def get(ct, t):
        c = cols[(cols.cell_type == ct) & (cols.time == str(t))]
        return P[c.index].rename(columns=dict(zip(c.index, c.donor)))[donors]

    res = pd.DataFrame(index=P.index)
    res["start"], res["end"] = pk.start.values, pk.end.values
    res["kb_from_canonical_tss"] = (CANON_TSS - (res.start + res.end) / 2) / 1e3   # + = into the gene
    for t in (0, 6):
        cil, sec = get("Ciliated", t), get("Secretory", t)
        res[f"cil_{t}h"], res[f"sec_{t}h"] = cil.mean(1), sec.mean(1)
        res[f"A_{t}h"] = (cil > sec).all(1) & (cil.sum(1) > 0)
    res["A"] = res.A_0h | res.A_6h
    c0, c6 = get("Ciliated", 0), get("Ciliated", 6)
    res["cil_opens_ifn"] = (c6 > c0).all(1)
    res["cil_6v0"] = (c6.mean(1) + 0.05) / (c0.mean(1) + 0.05)
    res["sec_6v0"] = (get("Secretory", 6).mean(1) + 0.05) / (get("Secretory", 0).mean(1) + 0.05)

    # multiome replication (overlap-matched peaks; donors B, E)
    mcols = pd.Series(MP.columns).str.rsplit("_", n=2, expand=True)
    mcols.columns = ["cell_type", "donor", "time"]
    mcols.index = MP.columns
    for name, (s, e) in elements.items():
        hit = (mp.start.values <= e) & (mp.end.values >= s)
        v = MP[hit].sum(0)
        for t in ("0", "6"):
            ci = v[mcols[(mcols.cell_type == "Ciliated") & (mcols.time == t)].index]
            se = v[mcols[(mcols.cell_type == "Secretory") & (mcols.time == t)].index]
            res.loc[name, f"mo_cil_{t}h"], res.loc[name, f"mo_sec_{t}h"] = ci.mean(), se.mean()

    pm, nfrag, ncell = blood(elements)
    for ct in pm.columns:
        res[f"pbmc_{ct}"] = pm[ct]
    p = []
    for name in res.index:
        a, b = nfrag.loc[name, "CD14+ monocytes"], nfrag.loc[name, "FCGR3A+ monocytes"]
        tab = [[a, ncell["CD14+ monocytes"] - a], [b, ncell["FCGR3A+ monocytes"] - b]]
        p.append(fisher_exact(tab, alternative="greater").pvalue)
    res["p_cd14_vs_fcgr3a"] = p
    res["B"] = ((res.p_cd14_vs_fcgr3a < 0.05)
                & (res["pbmc_cDC"] > res[[f"pbmc_{c}" for c in LYMPH]].max(1))
                & (res["pbmc_CD14+ monocytes"] > res[[f"pbmc_{c}" for c in LYMPH]].max(1)))
    res = res.join(chip(elements))
    res["candidate"] = res.A & res.B
    res.to_csv(OUT / "locus_scan.csv")

    n = len(res)
    print(f"{n} airway peaks in the locus; donors {donors}")
    print(f"A (airway) baseline {res.A_0h.sum()}, IFN 6 h {res.A_6h.sum()}, either {res.A.sum()}; "
          f"B (blood) {res.B.sum()}; both {res.candidate.sum()} "
          f"(expected if independent {res.A.mean() * res.B.mean() * n:.1f})")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    show = ["kb_from_canonical_tss", "cil_0h", "sec_0h", "cil_6h", "sec_6h", "A_0h", "A_6h", "mo_cil_0h", "mo_sec_0h",
            "pbmc_CD14+ monocytes", "pbmc_FCGR3A+ monocytes", "pbmc_cDC", "pbmc_CD4 T", "pbmc_B", "pbmc_NK",
            "p_cd14_vs_fcgr3a", "B", "cil_opens_ifn", "cil_6v0", "chip_tfs", "chip_typeI"]
    print(res[res.A | res.B][show].round(2).to_string())


if __name__ == "__main__":
    main()
