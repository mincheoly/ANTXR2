"""Does ANTXR2 induction by a type I IFN-inducing stimulus follow the great-ape
pattern? (user 2026-11-29: include the r9 species result only if great-ape data
exist and support it.)

Hawash et al. 2021 (PNAS; GEO GSE155918): whole blood from humans, common
chimpanzees, rhesus macaques and olive baboons, stimulated with gardiquimod
(TLR7/8 agonist: viral mimic, strong type I IFN response), LPS, or a water
control (NC), white blood cells profiled at 4 and 24 h. Each species is
quantified against its own Ensembl annotation (kallisto estimated counts).

Per sample: CPM of ANTXR2 and of ISG15 (IFN scale; one-to-one ortholog in all
four species). Per individual: log2(stim / NC) at the same time point.
Prediction from the r9 STAT1::STAT2 site: human and chimpanzee up, rhesus and
baboon not. Caveat: whole blood is a cell mixture and stimulation shifts its
composition; this tests the direction across species, not the element.

    -> /data/antxr2/hawash/{samples.csv, paired.csv, summary.csv}
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_1samp

RAW = Path("/data/antxr2/raw/hawash_gse155918")
OUT = Path("/data/antxr2/hawash")
OUT.mkdir(parents=True, exist_ok=True)
GENES = {"ANTXR2": {"Homo sapiens": "ENSG00000163297", "Pan troglodytes": "ENSPTRG00000016207",
                    "Macaca mulatta": "ENSMMUG00000003333", "Papio anubis": "ENSPANG00000005128"},
         "ISG15": {"Homo sapiens": "ENSG00000187608", "Pan troglodytes": "ENSPTRG00000023135",
                   "Macaca mulatta": "ENSMMUG00000050757", "Papio anubis": "ENSPANG00000030246"}}


def meta():
    rows, cur = [], {}
    for line in open(RAW / "gsm.txt"):
        line = line.rstrip("\n")
        if line.startswith("^SAMPLE"):
            if cur:
                rows.append(cur)
            cur = {"gsm": line.split("= ")[1]}
        elif line.startswith("!Sample_organism_ch1"):
            cur["species"] = line.split("= ")[1]
        elif line.startswith("!Sample_characteristics_ch1"):
            k, v = line.split("= ")[1].split(": ", 1)
            cur[k] = v
    rows.append(cur)
    return pd.DataFrame(rows)


def main():
    m = meta()
    files = {f.name.split("_")[0]: f for f in (RAW / "counts").glob("GSM*")}
    rec = []
    for _, r in m.iterrows():
        x = pd.read_csv(files[r.gsm], sep="\t", index_col=0).iloc[:, 0]
        lib = x.sum()
        d = dict(gsm=r.gsm, species=r.species, treatment=r["treatment"], time=int(r["time points"]),
                 individual=r["individual id"], lib=lib)
        for g, ids in GENES.items():
            d[f"{g}_cpm"] = x.get(ids[r.species], np.nan) / lib * 1e6
        rec.append(d)
    s = pd.DataFrame(rec)
    s.to_csv(OUT / "samples.csv", index=False)
    nc = s[s.treatment == "NC"].set_index(["species", "individual", "time"])
    p = []
    for r in s[s.treatment != "NC"].itertuples():
        k = (r.species, r.individual, r.time)
        if k not in nc.index:
            continue
        b = nc.loc[k]
        b = b.iloc[0] if isinstance(b, pd.DataFrame) else b
        p.append(dict(species=r.species, individual=r.individual, treatment=r.treatment, time=r.time,
                      lfc_ANTXR2=np.log2(r.ANTXR2_cpm / b.ANTXR2_cpm), lfc_ISG15=np.log2(r.ISG15_cpm / b.ISG15_cpm),
                      antxr2_cpm_nc=b.ANTXR2_cpm))
    p = pd.DataFrame(p)
    p.to_csv(OUT / "paired.csv", index=False)
    order = ["Homo sapiens", "Pan troglodytes", "Macaca mulatta", "Papio anubis"]
    rows = []
    for (sp, tr, t), x in p.groupby(["species", "treatment", "time"]):
        v = x.lfc_ANTXR2.dropna()
        rows.append(dict(species=sp, treatment=tr, time=t, n=len(v), antxr2_cpm_nc=x.antxr2_cpm_nc.mean(),
                         mean_lfc_ANTXR2=v.mean(), up=int((v > 0).sum()),
                         p=ttest_1samp(v, 0).pvalue if len(v) >= 3 else np.nan,
                         mean_lfc_ISG15=x.lfc_ISG15.mean()))
    t = pd.DataFrame(rows)
    t["species"] = pd.Categorical(t.species, order)
    t = t.sort_values(["treatment", "time", "species"])
    t.to_csv(OUT / "summary.csv", index=False)
    pd.set_option("display.width", 200)
    print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
