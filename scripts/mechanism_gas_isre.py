"""GAF (GAS) vs ISGF3 (ISRE) elements in the ANTXR2 locus (user, 2026-12-03: "a last
quick check for ISGF3 vs GAS binding site in ChIP/ATAC data"). Follows the CytoSig result
(A14, notes/evidence/cytosig_bulk.md): IFN-gamma raises ANTXR2 in monocytes / macrophages
and fibroblasts, not in keratinocytes or airway epithelium.

Reuses data already on disk (notes/evidence/mechanism.md): ChIP-Atlas STAT1 / STAT2 /
IRF9 / IRF1 peaks in chr4:79.85-80.20 Mb merged into regions; ENCODE DNase overlap per
primary cell type; airway snATAC and PBMC scATAC per cell type (locus_scan.csv). New
here: the treatment of the GSE43036 human macrophage ChIPs (Qiao et al. 2013; CD14+
monocytes in M-CSF: A untreated, B IFN-gamma 24 h, C LPS 3 h, D IFN-gamma then LPS;
STAT1 rep1 A-D, rep2 B and D; IRF1 B, E = LPS 6 h, F = IFN-gamma then LPS), read from
GEO, and motif classes per element.

Element classes:
  GAF-bound   STAT1 peak in both IFN-gamma macrophage replicates (B), none in untreated (A)
  ISGF3-bound STAT2 or IRF9 peak in a type I experiment (any cell)
Motifs (+-200 bp, as mechanism_enhancers.py): JASPAR STAT1 (MA0137.4, GAS) and
STAT1::STAT2 (MA0517.2, ISRE) at relative score >= 0.85; consensus GAS TTCnnnGAA and
ISRE core GAAAnnGAAA, either strand.

GAS-route criterion, fixed before tabulating accessibility for the new classes (the
candidate table's monocyte and keratinocyte columns had been seen on 2026-11-29):
GAF-bound, a GAS motif, ENCODE open >= 0.5 in CD14+ monocytes and in fibroblasts
(dermis, foreskin, lung pooled), and < 0.5 in keratinocytes and bronchial epithelium.

    python -I mechanism_gas_isre.py   -> /data/antxr2/mechanism/gas_isre.csv
"""
import re
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mechanism_enhancers import jaspar, scan  # noqa: E402

D = Path("/data/antxr2/mechanism")
MAC = {"SRX212647": "A", "SRX212648": "B1", "SRX212649": "C", "SRX212650": "D1",
       "SRX212651": "B2", "SRX212652": "D2"}                     # STAT1, GSE43036
MAC_IRF1 = {"SRX212662": "B", "SRX212663": "E", "SRX212664": "F"}
FIB = ["fibroblast of dermis", "foreskin fibroblast", "fibroblast of lung"]
LYM = ["T-cell", "CD4-positive, alpha-beta T cell", "CD8-positive, alpha-beta T cell", "B cell",
       "natural killer cell"]
FLANK = 200


def seq(a, b):
    f = D / f"seq_{a}..{b}.txt"
    if not f.exists():
        url = f"https://rest.ensembl.org/sequence/region/human/4:{a}..{b}:1?content-type=text/plain"
        f.write_text(urllib.request.urlopen(url, timeout=60).read().decode())
        time.sleep(0.2)
    return f.read_text().strip().upper()


def consensus(s):
    rc = s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    gas = len(re.findall(r"(?=TTC[ACGT]{3}GAA)", s))           # palindrome: one strand suffices
    isre = len(re.findall(r"(?=GAAA[ACGT]{2}GAAA)", s)) + len(re.findall(r"(?=GAAA[ACGT]{2}GAAA)", rc))
    return gas, isre


def main():
    pk = pd.read_csv(D / "chipatlas_peaks.csv")
    reg = pd.read_csv(D / "chipatlas_regions.csv", index_col=0)
    pk["gamma"] = pk.gamma | pk.title.str.contains("IFNγ|IFN-?g(amma)?\\b", regex=True)
    mac = pk[pk.srx.isin(MAC)].assign(c=lambda x: x.srx.map(MAC))
    m = mac.groupby("region").c.apply(set)
    irf = pk[pk.srx.isin(MAC_IRF1)].assign(c=lambda x: x.srx.map(MAC_IRF1)).groupby("region").c.apply(set)
    isgf3 = pk[pk.typeI & pk.tf.isin(["STAT2", "IRF9"])].groupby("region").name.apply(lambda s: sorted(set(s)))
    acc = pd.read_csv(D / "encode_accessibility.csv")
    acc["grp"] = np.where(acc.cell.isin(FIB), "fibroblast", np.where(acc.cell.isin(LYM), "lymphocyte", acc.cell))
    frac = acc.groupby("grp")[[c for c in acc.columns if re.fullmatch(r"r\d+", c)]].mean()
    ls = pd.read_csv(D / "locus_scan.csv")
    pwms = {k: v for k, v in jaspar().items() if k.split("\t")[-1] in ("STAT1", "STAT1::STAT2")}

    rows = []
    for r, g in reg.iterrows():
        cm = m.get(r, set())
        a, b = int(g.start) - FLANK, int(g.end) + FLANK
        s = seq(a, b)
        hits = pd.DataFrame(scan(s, pwms))
        jas = hits.motif.str.split("\t").str[-1].value_counts() if len(hits) else pd.Series(dtype=int)
        gas_c, isre_c = consensus(s)
        ov = ls[(ls.end >= g.start) & (ls.start <= g.end)]
        col = f"r{r}"
        row = dict(region=r, start=g.start, end=g.end, kb_from_tss=g.kb_from_canonical_TSS,
                   mac_ctrl="A" in cm, mac_ifng_reps=len(cm & {"B1", "B2"}), mac_lps="C" in cm,
                   mac_irf1=",".join(sorted(irf.get(r, set()))),
                   gaf_bound=len(cm & {"B1", "B2"}) == 2 and "A" not in cm,
                   isgf3_bound=r in isgf3.index, isgf3_cells="; ".join(isgf3.get(r, [])),
                   gas_jaspar=int(jas.get("STAT1", 0)), isre_jaspar=int(jas.get("STAT1::STAT2", 0)),
                   gas_consensus=gas_c, isre_consensus=isre_c)
        if col in frac.columns:
            for grp, name in [("CD14-positive monocyte", "mono"), ("fibroblast", "fib"), ("keratinocyte", "kera"),
                              ("bronchial epithelial cell", "bronch"), ("lymphocyte", "lymph"),
                              ("dendritic cell", "dc")]:
                row[f"open_{name}"] = frac.loc[grp, col]
        if len(ov):
            o = ov.iloc[0]
            row.update(airway_cil_0h=o.cil_0h, airway_sec_0h=o.sec_0h, pbmc_cd14=o["pbmc_CD14+ monocytes"],
                       pbmc_fcgr3a=o["pbmc_FCGR3A+ monocytes"], pbmc_cd4t=o["pbmc_CD4 T"], pbmc_b=o.pbmc_B)
        rows.append(row)
    t = pd.DataFrame(rows)
    t["gas_motif"] = (t.gas_jaspar > 0) | (t.gas_consensus > 0)
    t["isre_motif"] = (t.isre_jaspar > 0) | (t.isre_consensus > 0)
    t["gas_route"] = (t.gaf_bound & t.gas_motif & (t.open_mono >= 0.5) & (t.open_fib >= 0.5)
                      & (t.open_kera < 0.5) & (t.open_bronch < 0.5))
    t.to_csv(D / "gas_isre.csv", index=False)

    pd.set_option("display.width", 250, "display.max_columns", 40)
    show = ["region", "kb_from_tss", "mac_ctrl", "mac_ifng_reps", "mac_lps", "mac_irf1", "gaf_bound", "isgf3_bound",
            "gas_jaspar", "gas_consensus", "isre_jaspar", "isre_consensus", "open_mono", "open_fib", "open_dc",
            "open_kera", "open_bronch", "open_lymph", "gas_route"]
    bound = t[(t.mac_ifng_reps > 0) | t.mac_ctrl | t.isgf3_bound | (t.mac_irf1 != "")]
    print(bound[show].round(2).to_string(index=False))
    print("\nairway snATAC / PBMC scATAC per million (elements in the airway peak set):")
    print(bound[["region", "kb_from_tss", "airway_cil_0h", "airway_sec_0h", "pbmc_cd14", "pbmc_fcgr3a", "pbmc_cd4t",
                 "pbmc_b"]].dropna(subset=["airway_cil_0h"]).round(2).to_string(index=False))
    print("\nISGF3-bound cells:"); print(t[t.isgf3_bound][["region", "isgf3_cells"]].to_string(index=False))
    print("\nGAS-route passers:", t[t.gas_route].region.tolist())
    return 0


if __name__ == "__main__":
    sys.exit(main())
