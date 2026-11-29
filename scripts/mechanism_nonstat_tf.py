"""Last mechanism test (user 2026-11-29): can a non-STAT interferon-associated
transcription factor explain which cell types raise ANTXR2, in blood AND airway?
If negative, the mechanism is left open.

Model tested. The STAT-element search failed because the STAT-bound elements are
less open in ciliated cells than in non-responding secretory cells
(mechanism_locus_scan.py). The alternative here: the chromatin is open in
responders, and what differs between responders and non-responders is the level
of a second interferon-associated factor that binds the locus.

Factors, fixed before looking: the sequence-specific DNA-binding factors in the
MSigDB Hallmark IFN-alpha or IFN-gamma response sets other than the STATs and
IRF9 (the ISGF3 partner): IRF1, IRF2, IRF4, IRF5, IRF7, IRF8, NFKB1, ELF1, BATF2,
ARID5B, HIF1A, SP110. The IRF and NF-kB families are completed with IRF3, IRF6,
RELA, RELB, REL and NFKB2. 18 factors.

Criteria, fixed 2026-11-29 before any value was looked at:
  E_blood  Kang 2018 PBMC, IFN-beta 6 h: factor CP10k (pooled per cell type x
           donor, mean over donors) higher in every responder (CD14+ monocytes,
           dendritic cells) than in every non-responder (FCGR3A+ monocytes, B,
           CD4 T, CD8 T), the Figure 3 tally.
  E_air    Bejjani 2026 airway, IFN-beta 6 h: ciliated > secretory CP10k in
           every one of the 4 donors (paired).
  BIND     ChIP-Atlas peak of the factor (q < 1e-5, any cell type) overlapping an
           element (one of the 68 airway snATAC peaks in chr4:79.85-80.20 Mb,
           as in the locus scan) that is OPEN in responders of both lineages:
           - airway: ciliated mean per million >= 0.5 x the most open airway
             major type at the same time, with counts in every snATAC donor,
             at 0 h or at 6 h;
           - blood (10x PBMC multiome): CD14+ monocytes and cDC each >= 0.5 x
             the most open PBMC type, and each above the 95th percentile of
             500-bp background windows in the locus that are not airway peaks.
  A factor is a candidate if it passes E_blood, E_air and BIND.
Replication / annotation only: HTEC (ciliated > club and basal at IFN-beta 6 h,
both donors), baseline (0 h) levels, JASPAR motif in the bound open element
(relative score >= 0.85, both strands). IRF6, IRF7 and BATF2 have no ChIP-Atlas
data, so BIND is replaced by motif-only and they can be at most "motif-only".
Chance: the number passing E_blood and E_air is compared with the product of the
separate pass rates.

    PYTHONPATH=<memento worktree> ANTXR2_LANDSCAPE_RUN=ref python scripts/mechanism_nonstat_tf.py
    -> /data/antxr2/mechanism/nonstat_tf.csv, nonstat_tf_elements.csv
"""
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import scipy.io
import scipy.sparse as sp

import mechanism_enhancers as ME
import mechanism_scatac as MS
import program_htec_ifn as H

D = Path("/data/antxr2/mechanism")
CHIP = D / "chipatlas_nonstat"
KANG = Path("/data/antxr2/raw/kang_gse96583")
HAE = Path("/data/antxr2/raw/hae_ifn")
LO, HI = 79_850_000, 80_200_000
TFS = ["IRF1", "IRF2", "IRF3", "IRF4", "IRF5", "IRF6", "IRF7", "IRF8", "NFKB1", "NFKB2", "RELA", "RELB", "REL",
       "ELF1", "BATF2", "ARID5B", "HIF1A", "SP110"]
NO_CHIP = {"IRF6", "IRF7", "BATF2"}
K_RESP = ["CD14+ Monocytes", "Dendritic cells"]
K_NON = ["FCGR3A+ Monocytes", "B cells", "CD4 T cells", "CD8 T cells"]
REL_OPEN = 0.5


# ---------- expression ----------
def kang():
    genes = pd.read_csv(KANG / "GSE96583_batch2.genes.tsv.gz", sep="\t", header=None)[1].values
    meta = pd.read_csv(KANG / "GSE96583_batch2.total.tsne.df.tsv.gz", sep="\t")
    cols = {g: int(np.where(genes == g)[0][0]) for g in TFS if (genes == g).any()}
    rows = []
    for mtx, bc, stim in (("GSM2560248_2.1.mtx.gz", "GSM2560248_barcodes.tsv.gz", "ctrl"),
                          ("GSM2560249_2.2.mtx.gz", "GSM2560249_barcodes.tsv.gz", "stim")):
        X = sp.csr_matrix(scipy.io.mmread(KANG / mtx).T)
        b = pd.read_csv(KANG / bc, header=None)[0].values
        m = meta[(meta.stim == stim) & (meta.multiplets == "singlet")]
        m = m.loc[m.index.intersection(b)]
        Xs = X[pd.Series(np.arange(len(b)), index=b)[m.index].values]
        tot = np.asarray(Xs.sum(1)).ravel()
        for (cell, ind), idx in m.reset_index().groupby(["cell", "ind"]).groups.items():
            idx = np.asarray(idx)
            if len(idx) < 20:
                continue
            d = dict(cell=cell, ind=ind, stim=stim, n=len(idx))
            for g, j in cols.items():
                d[g] = Xs[idx, j].sum() / tot[idx].sum() * 1e4
            rows.append(d)
    return pd.DataFrame(rows)


def bejjani():
    X = pd.read_excel(HAE / "GSE330155_scRNA_HAEifn_pseudobulk.xlsx", sheet_name="major cell types", index_col=0)
    cp = X / X.sum(0) * 1e4
    meta = pd.Series(X.columns).str.rsplit("_", n=2, expand=True)
    meta.columns = ["cell_type", "time", "donor"]
    meta.index = X.columns
    rows = []
    for c, m in meta.iterrows():
        d = dict(cell_type=m.cell_type, time=int(m.time), donor=m.donor)
        d.update({g: cp.at[g, c] if g in cp.index else np.nan for g in TFS})
        rows.append(d)
    return pd.DataFrame(rows)


def htec():
    X, o, genes = H.load()
    j = {g: list(genes).index(g) for g in TFS if g in set(genes)}
    o = o.assign(**{g: np.asarray(X[:, k].todense()).ravel() for g, k in j.items()})
    o = o[(o.stim == "control") | (o.stim.str.contains("beta") & (o.time == 6))]
    o["cond"] = np.where(o.stim == "control", "ctrl", "beta6")
    g = o.groupby(["ct", "donor", "cond"])
    t = g[list(j) + ["total_counts"]].sum()
    return (t[list(j)].div(t.total_counts, axis=0) * 1e4).reset_index()


def expression():
    k, b, h = kang(), bejjani(), htec()
    rows = []
    for g in TFS:
        r = dict(tf=g)
        for stim, tag in (("stim", "6h"), ("ctrl", "0h")):
            km = k[k.stim == stim].groupby("cell")[g].mean() if g in k else pd.Series(dtype=float)
            if len(km):
                r[f"kang_resp_min_{tag}"] = km[K_RESP].min()
                r[f"kang_non_max_{tag}"] = km[K_NON].max()
                r[f"kang_cd14_{tag}"], r[f"kang_fcgr3a_{tag}"] = km["CD14+ Monocytes"], km["FCGR3A+ Monocytes"]
                r[f"E_blood_{tag}"] = bool(km[K_RESP].min() > km[K_NON].max())
            else:
                r[f"E_blood_{tag}"] = False
        for t, tag in ((6, "6h"), (0, "0h")):
            x = b[b.time == t].pivot_table(index="donor", columns="cell_type", values=g)
            r[f"air_cil_{tag}"], r[f"air_sec_{tag}"] = x.Ciliated.mean(), x.Secretory.mean()
            r[f"air_basal_{tag}"] = x.Basal.mean()
            r[f"air_cil_gt_sec_donors_{tag}"] = int((x.Ciliated > x.Secretory).sum())
            r[f"E_air_{tag}"] = bool((x.Ciliated > x.Secretory).all() and x.Ciliated.notna().all())
        if g in h:
            x = h[h.cond == "beta6"].pivot_table(index="donor", columns="ct", values=g)
            r["htec_cil_beta6"], r["htec_club_beta6"], r["htec_basal_beta6"] = x.ciliated.mean(), x.club.mean(), x.basal.mean()
            r["htec_rep"] = bool(((x.ciliated > x.club) & (x.ciliated > x.basal)).all())
        rows.append(r)
    return pd.DataFrame(rows).set_index("tf")


# ---------- elements: openness and binding ----------
def background_cut(cell_types):
    """95th percentile of per-million in 500-bp windows of the locus outside airway peaks, per PBMC type."""
    ls = pd.read_csv(D / "locus_scan.csv", index_col=0)
    cl = MS.annotate()
    m = pd.read_csv(MS.RAW / "pbmc_granulocyte_sorted_10k_per_barcode_metrics.csv").set_index("gex_barcode")
    tot = m.atac_fragments.reindex(cl.index)
    tbx = pysam.TabixFile(MS.URL, index=str(MS.RAW / "pbmc_granulocyte_sorted_10k_atac_fragments.tsv.gz.tbi"))
    starts = np.arange(LO, HI - 500, 500)
    keep = np.ones(len(starts), bool)
    for s, e in zip(ls.start, ls.end):
        keep &= ~((starts < e + 1000) & (starts + 500 > s - 1000))
    starts = starts[keep]
    ct = cl.to_dict()
    cnt = pd.DataFrame(0.0, index=starts, columns=sorted(cl.unique()))
    for frag in tbx.fetch("chr4", LO, HI):
        f = frag.split("\t")
        c = ct.get(f[3])
        if c is None:
            continue
        s, e = max(int(f[1]), LO), min(int(f[2]), HI - 1)   # overlap counting, as for the elements
        for w in range(LO + (s - LO) // 500 * 500, e + 1, 500):
            if w in cnt.index:
                cnt.at[w, c] += 1
    den = {c: tot[cl.index[cl == c]].sum() for c in cnt.columns}
    pm = cnt / pd.Series(den) * 1e6
    return pm.quantile(0.95)[cell_types], int(keep.sum())


def elements():
    ls = pd.read_csv(D / "locus_scan.csv", index_col=0)
    P = pd.read_excel(HAE / "GSE330156_snATAC_HAEifn_pseudobulk.xlsx",
                      sheet_name="scatac_IFN_bulk_major_group_raw", index_col=0)
    tot = P.sum(0)
    pk = P.index.to_series().str.replace("chr", "", regex=False).str.split("-", expand=True)
    sel = (pk[0] == "4") & (pk[2].astype(int) >= LO) & (pk[1].astype(int) <= HI)
    C = P[sel.values]
    C.index = [f"{s}-{e}" for s, e in zip(pk[1][sel], pk[2][sel])]
    meta = pd.Series(C.columns).str.rsplit("_", n=2, expand=True)
    meta.columns = ["cell_type", "time", "donor"]
    meta.index = C.columns
    pm = C / tot * 1e6
    out = ls[["start", "end", "kb_from_canonical_tss"]].copy()
    open_air = pd.Series(False, index=out.index)
    for t in ("0", "6"):
        mt = meta[meta.time == t]
        mean = pm[mt.index].T.groupby(mt.cell_type).mean().T
        cil_counts = C[mt[mt.cell_type == "Ciliated"].index]
        ok = (mean.Ciliated >= REL_OPEN * mean.max(1)) & (cil_counts > 0).all(1)
        out[f"cil_rel_{t}h"] = mean.Ciliated / mean.max(1)
        open_air |= ok.reindex(out.index).fillna(False)
    out["open_air"] = open_air
    pb = ls[[c for c in ls.columns if c.startswith("pbmc_")]]
    pb.columns = [c[5:] for c in pb.columns]
    cut, nbg = background_cut(["CD14+ monocytes", "cDC"])
    out["cd14_rel"] = pb["CD14+ monocytes"] / pb.max(1)
    out["cdc_rel"] = pb["cDC"] / pb.max(1)
    out["open_blood"] = ((out.cd14_rel >= REL_OPEN) & (out.cdc_rel >= REL_OPEN)
                         & (pb["CD14+ monocytes"] > cut["CD14+ monocytes"]) & (pb["cDC"] > cut["cDC"]))
    out["pbmc_cd14"], out["pbmc_cdc"] = pb["CD14+ monocytes"], pb["cDC"]
    out.attrs["bg"] = (cut.to_dict(), nbg)
    return out


def chip(el):
    rows = []
    for g in TFS:
        f = CHIP / f"chipatlas_{g}.tsv"
        if g in NO_CHIP or not f.exists() or f.stat().st_size == 0:
            continue
        c = pd.read_csv(f, sep="\t", header=None, usecols=[0, 2, 3, 4])
        c.columns = ["tf", "start", "end", "info"]
        c["srx"] = c["info"].str.extract(r"ID=(SRX\d+|ERX\d+|DRX\d+)")[0]
        c["cell"] = c["info"].str.extract(r"Name=[^;]*%20\(@%20([^)]*)\)")[0].str.replace("%20", " ")
        for name, (s, e) in el[["start", "end"]].iterrows():
            h = c[(c.start <= e) & (c.end >= s)]
            if len(h):
                rows.append(dict(tf=g, element=name, n_exp=h.srx.nunique(),
                                 cells=";".join(sorted(h.cell.dropna().unique()))[:300]))
    return pd.DataFrame(rows, columns=["tf", "element", "n_exp", "cells"])


def motifs(el):
    pwms = ME.jaspar()
    keep = {k: v for k, v in pwms.items()
            if any(p.upper() in TFS for p in k.split(None, 1)[-1].split("::"))}
    url = f"https://rest.ensembl.org/sequence/region/human/4:{LO}..{HI}:1?content-type=text/plain"
    seq = urllib.request.urlopen(url, timeout=120).read().decode().strip().upper()
    rows = []
    for name, (s, e) in el[["start", "end"]].iterrows():
        for h in ME.scan(seq[s - LO:e - LO + 1], keep):
            for p in h["motif"].split(None, 1)[-1].split("::"):
                if p.upper() in TFS:
                    rows.append(dict(tf=p.upper(), element=name, motif=h["motif"], rel=h["rel"]))
    return pd.DataFrame(rows, columns=["tf", "element", "motif", "rel"])


def main():
    ex = expression()
    el = elements()
    ch = chip(el)
    mo = motifs(el)
    both_open = el.index[el.open_air & el.open_blood]
    res = ex.copy()
    res["chip_data"] = [g not in NO_CHIP for g in res.index]
    res["bound_elements"] = [ch[ch.tf == g].element.nunique() for g in res.index]
    res["bound_open_both"] = [";".join(ch[(ch.tf == g) & ch.element.isin(both_open)].element) for g in res.index]
    res["motif_open_both"] = [";".join(sorted(set(mo[(mo.tf == g) & mo.element.isin(both_open)].element)))
                              for g in res.index]
    res["BIND"] = res.bound_open_both.str.len() > 0
    res["E_blood"], res["E_air"] = res.E_blood_6h, res.E_air_6h
    res["candidate"] = res.E_blood & res.E_air & res.BIND
    res["motif_only"] = res.E_blood & res.E_air & ~res.chip_data & (res.motif_open_both.str.len() > 0)
    res.to_csv(D / "nonstat_tf.csv")
    el.join(ch.groupby("element").tf.apply(lambda v: ",".join(sorted(set(v)))).rename("bound_by")) \
      .to_csv(D / "nonstat_tf_elements.csv")

    n = len(res)
    print(f"background cut (95th pct per million, {el.attrs['bg'][1]} windows): {el.attrs['bg'][0]}")
    print(f"elements open in ciliated cells: {el.open_air.sum()}; open in CD14+ and cDC: {el.open_blood.sum()}; "
          f"both: {len(both_open)} of {len(el)}")
    print(f"E_blood {res.E_blood.sum()}, E_air {res.E_air.sum()}, both {(res.E_blood & res.E_air).sum()} "
          f"(expected {res.E_blood.mean() * res.E_air.mean() * n:.1f}); BIND {res.BIND.sum()}; "
          f"candidates {res.candidate.sum()}; motif-only {res.motif_only.sum()}")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    show = ["kang_resp_min_6h", "kang_non_max_6h", "kang_cd14_6h", "kang_fcgr3a_6h", "E_blood", "E_blood_0h",
            "air_cil_6h", "air_sec_6h", "air_cil_gt_sec_donors_6h", "E_air", "E_air_0h", "htec_rep",
            "bound_elements", "bound_open_both", "BIND", "candidate"]
    print(res[show].round(3).to_string())
    print(el.loc[both_open].round(2).to_string())


# ---------- follow-up on the one passing factor (post hoc, labelled as such) ----------
def followup():
    """RELA passed on a 5% blood margin. Two checks, chosen after seeing that:
    F1  donor robustness of the Kang margin: per donor, min(responders) > max(non-
        responders); and a donor bootstrap (10,000) of the mean-based margin.
    F2  NF-kB ACTIVITY rather than RELA mRNA (NF-kB is regulated by nuclear entry, not
        level): decoupler ULM on pseudobulk log-CPM with CollecTRI NFKB / RELA and
        PROGENy NFkB (signed weights), at IFN-beta 6 h. Same responder rules as E_blood /
        E_air (Kang means; Bejjani ciliated > secretory in every donor; HTEC ciliated >
        club and basal, both donors).
    -> /data/antxr2/mechanism/nonstat_tf_followup.csv"""
    import anndata as ad
    import decoupler as dc
    import mechanism_tf as MT
    rng = np.random.default_rng(1)
    k = kang()
    s = k[k.stim == "stim"].pivot_table(index="ind", columns="cell", values="RELA")
    per_donor = (s[K_RESP].min(1) > s[K_NON].max(1))
    s = s.dropna(subset=K_RESP + K_NON)
    bs = np.array([(lambda x: x[K_RESP].mean().min() - x[K_NON].mean().max())(s.iloc[rng.integers(0, len(s), len(s))])
                   for _ in range(10_000)])
    print(f"F1 RELA Kang 6 h: donors with min(resp) > max(non) {int(per_donor.sum())} of {per_donor.notna().sum()}; "
          f"which non-responder is highest: {s[K_NON].mean().idxmax()}; "
          f"bootstrap P(margin > 0) = {(bs > 0).mean():.2f}")

    lib = pd.read_csv(MT.LIB)
    c = lib[(lib.collection == "collectri") & lib.program.isin(["NFKB", "RELA"])]
    p = lib[(lib.collection == "progeny") & (lib.program == "NFkB")].assign(sign=lambda x: x.sign * x.weight)
    p = p.assign(program="PROGENy_NFkB")
    net = pd.concat([c, p])[["program", "gene", "sign"]].rename(
        columns={"program": "source", "gene": "target", "sign": "weight"}).drop_duplicates(["source", "target"])

    def act(pb):
        a = ad.AnnData(pb)
        dc.mt.ulm(a, net, tmin=10)
        x = a.obsm["score_ulm"]
        x.index = pb.index
        return x

    # Kang, IFN-beta 6 h
    genes = pd.read_csv(KANG / "GSE96583_batch2.genes.tsv.gz", sep="\t", header=None)[1].values
    meta = pd.read_csv(KANG / "GSE96583_batch2.total.tsne.df.tsv.gz", sep="\t")
    X = sp.csr_matrix(scipy.io.mmread(KANG / "GSM2560249_2.2.mtx.gz").T)
    b = pd.read_csv(KANG / "GSM2560249_barcodes.tsv.gz", header=None)[0].values
    m = meta[(meta.stim == "stim") & (meta.multiplets == "singlet")]
    m = m.loc[m.index.intersection(b)]
    X = X[pd.Series(np.arange(len(b)), index=b)[m.index].values]
    keys = (m.cell + "|" + m.ind.astype(str)).values
    n = pd.Series(keys).value_counts()
    keep = np.isin(keys, n[n >= 20].index)
    pb = MT.pseudobulk(X[keep], pd.Index(genes), keys[keep])
    ka = act(pb.loc[:, ~pb.columns.duplicated()])
    kc = ka.index.str.split("|").str[0]
    km = ka.groupby(kc.values).mean()
    # Bejjani, 6 h
    Xb = pd.read_excel(HAE / "GSE330155_scRNA_HAEifn_pseudobulk.xlsx", sheet_name="major cell types", index_col=0)
    Xb = Xb.loc[~Xb.index.duplicated()]
    bpb = np.log1p(Xb / Xb.sum(0) * 1e6).T
    ba = act(bpb)
    bm = pd.Series(ba.index).str.rsplit("_", n=2, expand=True)
    bm.columns = ["cell_type", "time", "donor"]
    bm.index = ba.index
    # HTEC, IFN-beta 6 h
    Xh, o, hg = H.load()
    sel = ((o.stim == "beta") & (o.time == 6)).values
    hpb = MT.pseudobulk(Xh[sel], pd.Index(hg), (o.ct + "|" + o.donor).values[sel])
    ha = act(hpb.loc[:, ~hpb.columns.duplicated()])
    hc = ha.index.str.split("|").str[0]

    rows = []
    for src in ka.columns:
        r = dict(source=src, kang_resp_min=km.loc[K_RESP, src].min(), kang_non_max=km.loc[K_NON, src].max(),
                 kang_cd14=km.loc["CD14+ Monocytes", src], kang_fcgr3a=km.loc["FCGR3A+ Monocytes", src])
        r["E_blood"] = r["kang_resp_min"] > r["kang_non_max"]
        x = ba[src][bm.time == "6"].groupby([bm.donor[bm.time == "6"], bm.cell_type[bm.time == "6"]]).mean().unstack()
        r.update(air_cil=x.Ciliated.mean(), air_sec=x.Secretory.mean(), air_donors=int((x.Ciliated > x.Secretory).sum()))
        r["E_air"] = bool((x.Ciliated > x.Secretory).all())
        y = ha[src].groupby([ha.index.str.split("|").str[1], hc.values]).mean().unstack()
        r.update(htec_cil=y.ciliated.mean(), htec_club=y.club.mean(), htec_basal=y.basal.mean(),
                 htec_rep=bool(((y.ciliated > y.club) & (y.ciliated > y.basal)).all()))
        rows.append(r)
    f = pd.DataFrame(rows).set_index("source")
    f.attrs["F1"] = dict(donors_pass=int(per_donor.sum()), donors=int(per_donor.notna().sum()), p_boot=(bs > 0).mean())
    f.to_csv(D / "nonstat_tf_followup.csv")
    pd.set_option("display.width", 250)
    print("F2 NF-kB activity (ULM score), IFN-beta 6 h:")
    print(f.round(2).to_string())


# ---------- accessibility trend only (user 2026-11-29, after the negative main test) ----------
def trend():
    """User: forget expression as long as it is nonzero; do the elements the non-STAT
    factors bind at least follow the responder trend in accessibility?
    Fixed before looking at per-element values:
      factors   the 18, kept if CP10k > 0 at IFN-beta 6 h in CD14+ monocytes, dendritic
                cells (Kang) and ciliated cells (Bejjani), and with ChIP-Atlas data;
      elements  the 68 airway snATAC peaks in the locus, bound (ChIP-Atlas) by >= 1
                kept factor;
      T_air     ciliated mean > secretory mean per million (snATAC, 3 donors) at 0 h or
                6 h; no all-donor or significance requirement;
      T_blood   CD14+ > FCGR3A+ monocytes AND min(CD14+, cDC) > max(B, CD4 T, CD8 T, NK)
                per million (PBMC multiome; no significance requirement);
      fits      T_air and T_blood.
    Null: the pass rate among locus peaks bound by none of the 18. Annotations: donors
    agreeing, raw counts (to tell trend from noise), multiome direction, STAT binding.
    -> /data/antxr2/mechanism/nonstat_trend.csv"""
    ls = pd.read_csv(D / "locus_scan.csv", index_col=0)
    tf = pd.read_csv(D / "nonstat_tf.csv", index_col=0)
    kept = tf[(tf.kang_resp_min_6h > 0) & (tf.air_cil_6h > 0) & tf.chip_data].index.tolist()
    ch = chip(ls[["start", "end"]])
    bound_any = ch.groupby("element").tf.apply(lambda v: ",".join(sorted(set(v))))
    bound_kept = ch[ch.tf.isin(kept)].groupby("element").tf.apply(lambda v: ",".join(sorted(set(v))))
    P = pd.read_excel(HAE / "GSE330156_snATAC_HAEifn_pseudobulk.xlsx",
                      sheet_name="scatac_IFN_bulk_major_group_raw", index_col=0)
    tot = P.sum(0)
    pk = P.index.to_series().str.replace("chr", "", regex=False).str.split("-", expand=True)
    sel = (pk[0] == "4") & (pk[2].astype(int) >= LO) & (pk[1].astype(int) <= HI)
    C = P[sel.values]
    C.index = [f"{s}-{e}" for s, e in zip(pk[1][sel], pk[2][sel])]
    meta = pd.Series(C.columns).str.rsplit("_", n=2, expand=True)
    meta.columns = ["cell_type", "time", "donor"]
    meta.index = C.columns
    r = ls[["start", "end", "kb_from_canonical_tss", "chip_tfs"]].rename(columns={"chip_tfs": "stat_irf_chip"})
    r["nonstat_bound"] = bound_kept.reindex(r.index)
    r["any18_bound"] = bound_any.reindex(r.index).notna()
    t_air = pd.Series(False, index=r.index)
    for t in ("0", "6"):
        ci = meta[(meta.cell_type == "Ciliated") & (meta.time == t)].index
        se = meta[(meta.cell_type == "Secretory") & (meta.time == t)].index
        cpm = (C[ci] / tot[ci] * 1e6).set_axis([meta.donor[c] for c in ci], axis=1)
        spm = (C[se] / tot[se] * 1e6).set_axis([meta.donor[c] for c in se], axis=1)[cpm.columns]
        r[f"cil_{t}h"], r[f"sec_{t}h"] = cpm.mean(1), spm.mean(1)
        r[f"cil_counts_{t}h"], r[f"sec_counts_{t}h"] = C[ci].sum(1), C[se].sum(1)
        r[f"donors_cil_gt_sec_{t}h"] = (cpm > spm).sum(1)
        t_air |= cpm.mean(1) > spm.mean(1)
    r["T_air"] = t_air
    r["mo_cil_gt_sec_0h"] = ls.mo_cil_0h > ls.mo_sec_0h
    lym = ls[[f"pbmc_{c}" for c in ["B", "CD4 T", "CD8 T", "NK"]]].max(1)
    r["pbmc_cd14"], r["pbmc_fcgr3a"], r["pbmc_cdc"], r["pbmc_lymph_max"] = (
        ls["pbmc_CD14+ monocytes"], ls["pbmc_FCGR3A+ monocytes"], ls["pbmc_cDC"], lym)
    r["T_blood"] = (r.pbmc_cd14 > r.pbmc_fcgr3a) & (r[["pbmc_cd14", "pbmc_cdc"]].min(1) > lym)
    r["fits"] = r.T_air & r.T_blood
    r.to_csv(D / "nonstat_trend.csv")

    b, u = r[r.nonstat_bound.notna()], r[~r.any18_bound]
    print(f"kept factors ({len(kept)}): {kept}")
    print(f"bound elements {len(b)} of {len(r)}; unbound by any of the 18: {len(u)}")
    for name, x in (("bound", b), ("unbound (null)", u), ("all", r)):
        print(f"  {name:15s} T_air {x.T_air.sum():2d} ({x.T_air.mean():.2f})  T_blood {x.T_blood.sum():2d} "
              f"({x.T_blood.mean():.2f})  fits {x.fits.sum():2d} ({x.fits.mean():.2f})")
    pd.set_option("display.width", 260)
    pd.set_option("display.max_columns", 40)
    show = ["kb_from_canonical_tss", "nonstat_bound", "stat_irf_chip", "cil_0h", "sec_0h", "donors_cil_gt_sec_0h",
            "cil_6h", "sec_6h", "donors_cil_gt_sec_6h", "cil_counts_0h", "sec_counts_0h", "mo_cil_gt_sec_0h",
            "pbmc_cd14", "pbmc_fcgr3a", "pbmc_cdc", "pbmc_lymph_max", "T_air", "T_blood"]
    print(b[b.T_air | b.T_blood][show].round(2).to_string())


if __name__ == "__main__":
    import sys
    followup() if "--followup" in sys.argv else trend() if "--trend" in sys.argv else main()
