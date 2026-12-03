"""ANTXR2 in the CytoSig bulk cytokine-response compendium (A14; reviewer question).

Not for the figures (user, 2026-12-03); results go to notes/evidence/cytosig_bulk.md.

Source: Jiang et al. 2021 Nat Methods (CytoSig); Mendeley Data 10.17632/4fyw6y3mg4 v3,
`diff.merge.gz` (one log2 fold change, treatment vs control, per gene per profile;
19,918 genes x 2,056 profiles) and `meta_info.gz` (treatment, condition, duration, dose).
Both in /data/antxr2/cytosig/ (sha256 checked against the Mendeley record).

A profile is one treatment x condition x duration x dose in one series. Profiles of
one series are not independent, so the unit here is study x cell condition x interferon
class (type I = IFN-alpha or -beta; II = IFN-gamma; III = IFN-lambda), the median over
that unit's profiles. Per profile also: ANTXR2's percentile among all genes measured in
that profile (comparable across arrays and RNA-seq), and two scale scores, ISGF3 (mean
of MX1, IFIT1, ISG15) and GAF (mean of IRF1, GBP1). A unit is "active" when its own
pathway score is >= 1 (2-fold): ISGF3 for types I and III, GAF for type II.

ANTXR2 is absent from U133A-family arrays (HG-U133A, HG-U133A_2, GPL96); those profiles
drop out for ANTXR2 only.

    python -I cytosig_ifn.py          # tables -> /data/antxr2/cytosig/out/, summary to stdout
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

D = Path("/data/antxr2/cytosig")
OUT = D / "out"
GENE = "ANTXR2"
ISGF3 = ["MX1", "IFIT1", "ISG15"]
GAF = ["IRF1", "GBP1"]
IFN_CLASS = {"IFNA": "I", "IFNB": "I", "IFNG": "II", "IFNL": "III"}
UP = np.log2(1.2)          # "up >= 1.2x"
OURS = {"GSE36287": "Swindell 2012 keratinocytes (Figure 3d)",
        "E-MTAB-5919": "Hagai 2018 human fibroblasts (Figure 3d, 3f)"}   # Kang / HTEC / Bejjani are not in CytoSig
DUP_R = 0.995              # an IFN profile this correlated with one from another series is a re-deposit

# Cell condition -> group. First matching rule wins; order matters (lines before
# their tissue words, e.g. "Fibrosarcoma.Ht1080" is a line, not a fibroblast).
GROUP_RULES = [
    ("cell line", r"huh7|a549|calu3|hela|a375|melanoma|skmel|^line_|hct116|hep3b|hepg2|skov3|glioma|be\(2\)|"
                  r"ht1080|2ftgh|hsg|hek293|beas2b|hk2|hmec1|wish|me15|wm1361|ovarian cancer|squamous|lung adeno|"
                  r"um-chor|aaleb|alf1|aml\.|spac1l|ewing|supt1|lymphoblast|ebv-immortalized|thp1|t leukemia|ihh|"
                  r"ph5ch8|hcc$"),
    ("stem / iPSC-derived", r"esc|ipsc|embryonic stem|endodermal|hepatoblast"),
    ("tissue / blood ex vivo", r"biopsy|psoriasis|ascitic|whole blood|blood sample|purified peripheral|placenta|"
                               r"pancreatic islets"),
    ("other primary", r"melanocyte|astrocyte|epcs|endothelial progenitor"),   # EPCs here are myeloid angiogenic cells
    ("fibroblast", r"fibroblast|^bj$"),          # includes lymph-node fibroblastic reticular cells
    ("keratinocyte / epidermis", r"keratinocyte|nhek|epiderm"),
    ("airway / other epithelium", r"bronchial|hnec|nhbe|epithelial|thyroid"),
    ("hepatocyte", r"hepatocyte"),
    ("endothelial", r"endothel|huvec"),
    ("dendritic cell", r"dendritic|^dc$|immature dc"),      # before monocyte: monocyte-derived DCs
    ("monocyte / macrophage", r"monocyte|macrophage|^mono$|^mac$|^mdm$|microglia|^gmcsf$|mdsc"),
    ("PBMC / mixed blood", r"pbmc|peripheral blood mononuclear"),
    ("neutrophil", r"^pmn$"),
    ("T / B lymphocyte", r"^b$|primary b|t cd4|t cd8|cd8cd45|^th\d|^th0|memory t|t lymphocyte|double negative|htlv1"),
]                                                # "Primary", "Control", "Patient", "Healthy": unspecified


def group_of(cond):
    c = str(cond).lower().strip()
    for g, pat in GROUP_RULES:
        if re.search(pat, c):
            return g
    return "unspecified"


def load():
    pq = D / "diff.merge.parquet"
    if pq.exists():
        X = pd.read_parquet(pq)
    else:
        X = pd.read_csv(D / "diff.merge.gz", sep="\t").astype(np.float32)   # header lacks the index name
        X.to_parquet(pq)
    meta = pd.read_csv(D / "meta_info.gz", sep="\t", index_col=0).reindex(X.columns)
    name = X.columns.to_series()
    meta["Treatment"] = meta.Treatment.fillna(name.str.split(r"[@&]").str[0])
    meta["Condition"] = meta.Condition.fillna("unspecified")
    series = name.str.split("@").str[-1]
    meta["study"] = series.str.split(".").str[0]
    meta["platform"] = series.str.split(".", n=1).str[1]
    meta["group"] = meta.Condition.map(group_of)
    return X, meta


def profile_table(X, meta):
    pct = X.rank(axis=0, pct=True) * 100            # percentile within each profile, NaN-aware
    p = meta.copy()
    p["lfc"] = X.loc[GENE]
    p["pct"] = pct.loc[GENE]
    for g in ISGF3 + GAF:
        p[g] = X.loc[g]
    p["isgf3"] = X.loc[ISGF3].mean(axis=0)
    p["gaf"] = X.loc[GAF].mean(axis=0)
    p["ifn_class"] = p.Treatment.map(IFN_CLASS)
    return p


def drop_redeposits(X, p):
    """IFN profiles deposited twice under different series (e.g. GSE38798 = GSE76340
    fibroblasts + IFN-gamma, r = 1.000): keep the first."""
    R = X[p.index].dropna().corr().values
    drop = set()
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if R[i, j] > DUP_R and p.study.iloc[i] != p.study.iloc[j] and p.index[i] not in drop:
                drop.add(p.index[j])
    return p.drop(index=list(drop)), sorted(drop)


def unit_table(p, by_class=True):
    key = ["study", "Condition", "group", "ifn_class" if by_class else "Treatment"]
    q = p.dropna(subset=["lfc"])
    u = q.groupby(key).agg(n_profiles=("lfc", "size"), lfc=("lfc", "median"), pct=("pct", "median"),
                           MX1=("MX1", "median"), IRF1=("IRF1", "median"),
                           isgf3=("isgf3", "median"), gaf=("gaf", "median"),
                           platform=("platform", "first")).reset_index()
    return u


def summarize(u, label):
    rows = []
    for (cls, grp), s in [((c, "all"), u[u.ifn_class == c]) for c in ("I", "II", "III")] + \
                         [((c, g), s) for (c, g), s in u.groupby(["ifn_class", "group"])]:
        if len(s) == 0:
            continue
        w = stats.wilcoxon(s.lfc).pvalue if len(s) >= 6 and (s.lfc != 0).any() else np.nan
        rows.append(dict(set=label, ifn_class=cls, group=grp, units=len(s), studies=s.study.nunique(),
                         up=int((s.lfc > 0).sum()), up_1p2=int((s.lfc > UP).sum()),
                         down_1p2=int((s.lfc < -UP).sum()), median_lfc=s.lfc.median(),
                         median_pct=s.pct.median(), median_isgf3=s.isgf3.median(),
                         median_gaf=s.gaf.median(), wilcoxon_p=w))
    return pd.DataFrame(rows)


def active(u):
    on = np.where(u.ifn_class == "II", u.gaf, u.isgf3) >= 1
    return u[on]


def genome_rank(X, p, units_active):
    """Each gene's median log2FC over the active units of one class (unit = median of its
    profiles, as for ANTXR2); ANTXR2's rank among genes measured in >= 80% of units."""
    out = {}
    for cls in ("I", "II", "III"):
        keys = units_active[units_active.ifn_class == cls][["study", "Condition"]]
        q = p[(p.ifn_class == cls)].reset_index().merge(keys, on=["study", "Condition"])
        cols = q.groupby(["study", "Condition"])["index"].apply(list)
        U = pd.DataFrame({k: X[v].median(axis=1) for k, v in cols.items()})
        keep = U.notna().mean(axis=1) >= 0.8
        med = U[keep].median(axis=1)
        frac = (U[keep] > 0).sum(axis=1) / U[keep].notna().sum(axis=1)
        out[cls] = dict(units=U.shape[1], genes=int(keep.sum()),
                        antxr2_median=med.get(GENE), antxr2_rank=int((med > med[GENE]).sum()) + 1,
                        antxr2_pctile=(med < med[GENE]).mean() * 100,
                        antxr2_frac_up=frac.get(GENE), frac_up_pctile=(frac < frac[GENE]).mean() * 100,
                        mx1_rank=int((med > med["MX1"]).sum()) + 1, irf1_rank=int((med > med["IRF1"]).sum()) + 1)
    return pd.DataFrame(out).T


def paired_i_vs_ii(u):
    """Same study and cell condition, both type I and IFN-gamma: the cell type is held fixed."""
    w = u.pivot_table(index=["study", "Condition", "group"], columns="ifn_class",
                      values=["lfc", "isgf3", "gaf"]).dropna(subset=[("lfc", "I"), ("lfc", "II")])
    w.columns = [f"{a}_{b}" for a, b in w.columns]
    w = w.reset_index()
    w["diff"] = w.lfc_I - w.lfc_II
    return w


def cytokines_in(p, groups):
    """ANTXR2 per cytokine within the given cell groups (unit = study x condition x treatment)."""
    q = p[p.group.isin(groups)]
    return other_cytokines(q, min_units=3)


def other_cytokines(p, min_units=8):
    u = unit_table(p.assign(ifn_class=p.Treatment), by_class=True)
    t = u.groupby("ifn_class").agg(units=("lfc", "size"), studies=("study", "nunique"),
                                   up=("lfc", lambda s: int((s > 0).sum())),
                                   up_1p2=("lfc", lambda s: int((s > UP).sum())),
                                   down_1p2=("lfc", lambda s: int((s < -UP).sum())),
                                   median_lfc=("lfc", "median"), median_pct=("pct", "median"))
    t = t[t.units >= min_units].sort_values("median_lfc", ascending=False)
    t.index.name = "treatment"
    return t


def main():
    OUT.mkdir(exist_ok=True)
    X, meta = load()
    p = profile_table(X, meta)
    ifn, dropped = drop_redeposits(X, p[p.ifn_class.notna()])
    p = p.drop(index=dropped)
    ifn.to_csv(OUT / "ifn_profiles.csv")
    u = unit_table(ifn)
    u["ours"] = u.study.map(OURS)
    u.to_csv(OUT / "ifn_units.csv", index=False)
    s = pd.concat([summarize(u, "all units"), summarize(active(u), "active units")])
    s.to_csv(OUT / "ifn_summary.csv", index=False)
    g = genome_rank(X, ifn, active(u))
    g.to_csv(OUT / "ifn_genome_rank.csv")
    o = other_cytokines(p)
    o.to_csv(OUT / "all_cytokines.csv")
    pr = paired_i_vs_ii(u)
    pr.to_csv(OUT / "paired_I_vs_II.csv", index=False)
    within = {g: cytokines_in(p, [g]) for g in ("fibroblast", "monocyte / macrophage")}
    pd.concat(within, names=["group"]).to_csv(OUT / "cytokines_within_group.csv")

    tnf = unit_table(p[(p.group == "fibroblast") & p.Treatment.isin(["TNFA", "IL1B"])].assign(ifn_class=p.Treatment))
    tnf.to_csv(OUT / "fibroblast_tnf_il1b_units.csv", index=False)
    pd.set_option("display.width", 220, "display.max_rows", 200)
    print("re-deposits dropped:", dropped)
    print(f"IFN profiles {len(ifn)}, with ANTXR2 {ifn.lfc.notna().sum()}; units {len(u)} "
          f"(active {len(active(u))}); studies {u.study.nunique()}")
    print("unspecified conditions:", sorted(set(u[u.group == "unspecified"].Condition)))
    print(s.round(3).to_string(index=False))
    print(g.round(3).to_string())
    print(o.round(3).to_string())
    print("\nPaired type I vs IFN-gamma (same study x condition):", len(pr), "pairs,",
          pr.study.nunique(), "studies; type I higher in", int((pr["diff"] > 0).sum()),
          f"; median diff {pr['diff'].median():+.3f}, Wilcoxon p {stats.wilcoxon(pr['diff']).pvalue:.3g}")
    print(pr.groupby("group").agg(n=("diff", "size"), lfc_I=("lfc_I", "median"), lfc_II=("lfc_II", "median"),
                                  diff=("diff", "median"), I_higher=("diff", lambda d: int((d > 0).sum())),
                                  isgf3_I=("isgf3_I", "median"), isgf3_II=("isgf3_II", "median"),
                                  gaf_II=("gaf_II", "median")).round(3).to_string())
    a = active(u)
    for cls, grp in [("I", None), ("I", "fibroblast"), ("I", "monocyte / macrophage"), ("II", None),
                     ("II", "monocyte / macrophage")]:
        t = a[(a.ifn_class == cls) & ((a.group == grp) if grp else True)]
        r1, r2 = stats.spearmanr(t.lfc, t.isgf3)[0], stats.spearmanr(t.lfc, t.gaf)[0]
        print(f"Spearman ANTXR2 vs ISGF3 / GAF score, type {cls}, {grp or 'all'} (n {len(t)}): {r1:+.2f} / {r2:+.2f}")
    print("\nFibroblasts, TNF and IL-1b units:"); print(tnf.round(2).to_string(index=False))
    for g, t in within.items():
        print(f"\nWithin {g}:"); print(t.round(3).to_string())
    for g in ("fibroblast", "monocyte / macrophage", "keratinocyte / epidermis", "airway / other epithelium", "endothelial"):
        print(f"\nUnits, {g}:")
        print(u[u.group == g].sort_values(["ifn_class", "lfc"]).drop(columns=["group"]).round(2).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
