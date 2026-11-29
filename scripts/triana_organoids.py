"""Story A5: gut type I bridge. Human ileal organoids infected with astrovirus
(Triana et al. 2021, GSE171620): the epithelium mounts its own interferon
response (astrovirus induces type III and type I IFN), so this links Figure 2's
gut epithelium to Figure 3's exogenous stimulation.

Four experiment series (N, Sort, Ns, Rev), each with mock and 4 h and/or 16 h
post infection, 10x 3' (Cell Ranger, exon-only). Infected cells carry
astrovirus reads (HAstVgp1). Per cell: ANTXR2 and an ISG score (MX1, ISG15,
IFIT1, IFIT3, IFI6, IFI44L, STAT1, IRF7), per 10k.

1. Infected culture vs mock, within series: log2 ratio of pooled ANTXR2 and
   ISG per 10k (all cells; bystanders only, i.e. no viral read).
2. Within infected cultures: cells split into ISG-score thirds within sample
   (bystanders only, so viral transcription does not drive it); ANTXR2 per
   10k by third. Does ANTXR2 follow the endogenous IFN response cell by cell?
3. Infected vs bystander cells within the same culture.
Cells: >= 1,000 UMI, < 25% mitochondrial reads.

    -> /data/antxr2/triana/{samples.csv, thirds.csv}
"""
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

RAW = Path("/data/antxr2/raw/triana_gse171620")
OUT = Path("/data/antxr2/triana")
OUT.mkdir(parents=True, exist_ok=True)
ISG = ["MX1", "ISG15", "IFIT1", "IFIT3", "IFI6", "IFI44L", "STAT1", "IRF7"]
VIRUS = "HAstVgp1"


def read(path):
    with h5py.File(path, "r") as f:
        m = f["matrix"]
        X = sp.csc_matrix((m["data"][()], m["indices"][()], m["indptr"][()]), shape=tuple(m["shape"][()])).T.tocsr()
        names = m["features/name"][()].astype(str)
    return X, pd.Index(names)


def main():
    rows, cells = [], []
    for f in sorted(RAW.glob("GSM*_filtered_feature_bc_matrix.h5")):
        tag = f.name.split("_", 1)[1].replace("_filtered_feature_bc_matrix.h5", "")
        series = tag.split("_")[0]
        cond = "mock" if ("Mock" in tag or tag.endswith("_M")) else ("4h" if "4h" in tag else "16h")
        X, names = read(f)
        mt = names.str.startswith("MT-")
        tot = np.asarray(X.sum(1)).ravel()
        mtf = np.asarray(X[:, np.where(mt)[0]].sum(1)).ravel() / np.maximum(tot, 1)
        ok = (tot >= 1000) & (mtf < 0.25)
        X, tot = X[ok], tot[ok]
        col = lambda g: np.asarray(X[:, names.get_loc(g)].todense()).ravel()   # noqa: E731
        d = pd.DataFrame({"sample": tag, "series": series, "cond": cond, "total": tot, "antxr2": col("ANTXR2"),
                          "isg": sum(col(g) for g in ISG),
                          "virus": col(VIRUS) if VIRUS in names else 0})
        d["infected"] = d.virus > 0
        cells.append(d)
    c = pd.concat(cells, ignore_index=True)
    # 1. samples
    def pooled(x):
        return pd.Series(dict(cells=len(x), infected_frac=x.infected.mean(),
                              antxr2_per10k=x.antxr2.sum() / x.total.sum() * 1e4,
                              antxr2_raw_mean=x.antxr2.mean(),
                              isg_per10k=x.isg.sum() / x.total.sum() * 1e4))
    s = c.groupby(["series", "sample", "cond"]).apply(pooled).reset_index()
    sb = c[~c.infected].groupby(["series", "sample", "cond"]).apply(pooled).reset_index()
    s = s.merge(sb[["sample", "antxr2_per10k", "isg_per10k"]], on="sample", suffixes=("", "_bystander"))
    mock = s[s.cond == "mock"].groupby("series")[["antxr2_per10k", "isg_per10k"]].mean()
    for c_ in ("antxr2_per10k", "isg_per10k", "antxr2_per10k_bystander", "isg_per10k_bystander"):
        base = c_.replace("_bystander", "")
        s[f"lfc_{c_}"] = np.log2(s[c_] / s.series.map(mock[base]))
    s.to_csv(OUT / "samples.csv", index=False)
    # 2. ISG thirds within infected samples, bystanders
    t = []
    for smp, x in c[(c.cond != "mock") & ~c.infected].groupby("sample"):
        score = x.isg / x.total
        third = pd.qcut(score.rank(method="first"), 3, labels=["low", "mid", "high"])
        for th, y in x.groupby(third, observed=True):
            t.append(dict(sample=smp, cond=x.cond.iloc[0], third=th, cells=len(y),
                          antxr2_per10k=y.antxr2.sum() / y.total.sum() * 1e4,
                          isg_per10k=y.isg.sum() / y.total.sum() * 1e4))
    # 3. infected vs bystander
    for smp, x in c[(c.cond != "mock")].groupby("sample"):
        for inf, y in x.groupby("infected"):
            if len(y) >= 30:
                t.append(dict(sample=smp, cond=x.cond.iloc[0], third="infected" if inf else "bystander",
                              cells=len(y), antxr2_per10k=y.antxr2.sum() / y.total.sum() * 1e4,
                              isg_per10k=y.isg.sum() / y.total.sum() * 1e4))
    t = pd.DataFrame(t)
    t.to_csv(OUT / "thirds.csv", index=False)
    pd.set_option("display.width", 220)
    print(s.round(3).to_string(index=False))
    print(t.pivot_table(index=["sample", "cond"], columns="third", values="antxr2_per10k").round(3).to_string())
    print(t.pivot_table(index=["sample", "cond"], columns="third", values="isg_per10k").round(1).to_string())


if __name__ == "__main__":
    main()
