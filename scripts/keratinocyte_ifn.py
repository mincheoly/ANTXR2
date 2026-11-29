"""Story A7: a second human type I vs IFN-gamma stimulation, so "type I-specific"
does not rest on 2 HTEC donors. Primary human keratinocytes, 3 donors,
untreated vs IFN-alpha vs IFN-gamma (Swindell et al. 2012, GEO GSE36287,
Affymetrix HG-U133 Plus 2, RMA log2). Paired within donor (D1).

Readouts per probe: log2(treated / untreated) per donor, mean, and a paired
t-test over the 3 donors. ANTXR2 probes: 225524_at, 228573_at, 238050_at,
1555536_at (the ones above background are flagged). Positive controls: type I
ISGs (MX1, IFIT1, ISG15, RSAD2) and IFN-gamma genes (CXCL10, GBP1, IRF1, CIITA).

    -> /data/antxr2/keratinocyte_ifn/lfc.csv
"""
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_rel

RAW = Path("/data/antxr2/raw/gse36287")
OUT = Path("/data/antxr2/keratinocyte_ifn")
OUT.mkdir(parents=True, exist_ok=True)
PROBES = {"225524_at": "ANTXR2", "228573_at": "ANTXR2", "238050_at": "ANTXR2", "1555536_at": "ANTXR2",
          "202086_at": "MX1", "203153_at": "IFIT1", "205483_s_at": "ISG15", "213797_at": "RSAD2",
          "204533_at": "CXCL10", "202270_at": "GBP1", "202531_at": "IRF1", "205101_at": "CIITA",
          "AFFX-HSAC07/X00351_3_at": "ACTB"}


def load():
    with gzip.open(RAW / "GSE36287_series_matrix.txt.gz", "rt") as f:
        lines = f.read().splitlines()
    titles = next(l for l in lines if l.startswith("!Sample_title")).split("\t")[1:]
    titles = [t.strip('"') for t in titles]
    i0 = lines.index("!series_matrix_table_begin") + 1
    i1 = lines.index("!series_matrix_table_end")
    rows = [l.split("\t") for l in lines[i0:i1]]
    m = pd.DataFrame([r[1:] for r in rows[1:]], index=[r[0].strip('"') for r in rows[1:]],
                     columns=titles).astype(float)
    return m


def main():
    m = load()
    groups = {"untreated": [f"Keratinocytes_untreated_subject{i}" for i in (1, 2, 3)],
              "IFNa": [f"Keratinocytes_IFNa_subject{i}" for i in (1, 2, 3)],
              "IFNg": [f"Keratinocytes_IFNg_subject{i}" for i in (1, 2, 3)]}
    expr_median = m.median(1)
    rows = []
    for p, g in PROBES.items():
        if p not in m.index:
            continue
        base = m.loc[p, groups["untreated"]].values
        for stim in ("IFNa", "IFNg"):
            v = m.loc[p, groups[stim]].values
            d = v - base
            rows.append(dict(probe=p, gene=g, stim=stim, mean_untreated=base.mean(),
                             probe_pct_of_array=(expr_median < base.mean()).mean() * 100,
                             lfc_donors=", ".join(f"{x:+.2f}" for x in d), mean_lfc=d.mean(),
                             fold=2 ** d.mean(), p_paired=ttest_rel(v, base).pvalue))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "lfc.csv", index=False)
    pd.set_option("display.width", 220)
    print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
