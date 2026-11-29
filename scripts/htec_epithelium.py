"""Story 3.3 (other organs' epithelium; user 2026-11-29: use the HTEC cells).
Airway epithelium, primary human tracheal epithelial cells (GSE274751, 2
donors; ciliated cells, the one type above ANTXR2's floor), with the gut
readouts:

1. ANTXR2 - IFN coupling, stimulated vs unstimulated, within donor (D1: cells
   resampled within donor x time strata): rho and matched-gene excess, for the
   five non-TF IFN programs, IFN-alpha / beta / gamma / lambda vs control.
2. Within-condition calibration: each IFN program's percentile ranked among
   all active programs in that condition (the check that the gut villus result
   failed; shared_axis.py rank).

(The mean-vs-type-I-score readout is not repeated here: the type I / gamma
gene sets were defined from this same experiment, and the mean induction is
Figure 3a.)

    -> OUT_DIR/htec_ifn/{contrast_ciliated.csv, rank_ciliated.csv}
"""
import numpy as np
import pandas as pd

import program_htec_ifn as H
import program_landscape_ref_memento as M
from program_config import TARGET
import memento

IFN5 = ["hallmark:INTERFERON_ALPHA_RESPONSE", "hallmark:INTERFERON_GAMMA_RESPONSE", "cytosig:IFN1",
        "cytosig:IFNG", "progeny:JAK-STAT"]
STIMS = ["alpha", "beta", "gamma", "lambda"]


def main(boot=2000):
    X, o, genes = H.load()
    m = (o.ct == "ciliated").values
    X, o = X[m], o[m].reset_index(drop=True)
    obs = pd.DataFrame({"donor": o.donor.values, "condition": o.stim.values, "fine": o.time.astype(str).values,
                        "memento_size_factor": o.total_counts.values / 1e4})
    # anchors and programs exactly as program_htec_ifn.couple builds them
    base = pd.read_csv(H.OUT / "coupling_ciliated.csv")
    raw = np.asarray(X.mean(0)).ravel()
    det = np.asarray((X > 0).mean(0)).ravel()
    feats = pd.DataFrame({"log10_mean": np.log10(raw + 1e-6), "det": det}, index=genes)
    feats = feats[~feats.index.duplicated()]
    span = np.log10(H.gene_spans())
    span = span[~span.index.duplicated()]
    pool = [g for g in feats.index[(10 ** feats.log10_mean >= H.LOW_FLOOR).values]
            if g in span.index and g != TARGET and abs(span[g] - span[TARGET]) <= H.ANCHOR_SPAN_WINDOW]
    anchors = H.match_anchors(feats, feats.loc[TARGET], pool, H.N_ANCHORS)
    progs, units, _ = M.setup()
    gset = set(genes)
    for u in IFN5:
        ok = np.array([g in gset for g in progs[u]["genes"]])
        progs[u] = dict(progs[u], genes=progs[u]["genes"][ok], s_ref=progs[u]["s_ref"][ok],
                        **{M.SCHEME: progs[u][M.SCHEME][ok]})
    W = M.weight_frame(progs, IFN5, genes)
    a = M.memento_adata(X, obs, genes)
    r = memento.ht_program_correlation(a, W, [TARGET], "condition", None, contrast=[(s, "control") for s in STIMS],
                                       references=list(anchors), scale=None, num_boot=boot, resample_cells=True,
                                       random_state=M.SEED, backend="gpu")
    c = r[r.kind == "contrast"].pivot_table(index=["condition", "program"], columns="statistic",
                                            values=["coef", "se", "pval"])
    c.columns = [f"{x}_{y}" for x, y in c.columns]
    c = c.rename(columns={"coef_coef": "d_rho", "pval_coef": "d_rho_p", "coef_excess": "d_excess",
                          "pval_excess": "d_excess_p", "se_coef": "d_rho_se", "se_excess": "d_excess_se"}).reset_index()
    c["d_excess_q"] = M.bh(c.d_excess_p)
    c.to_csv(H.OUT / "contrast_ciliated.csv", index=False)
    # within-condition rank (non-TF programs active in that condition)
    b = base[(base.activity_sd >= 0.2) & ~base.unit.str.startswith("collectri:")]
    rows = []
    for st, x in b.groupby("stim"):
        v = x.set_index("unit").pct
        for u in IFN5:
            if u in v.index:
                rows.append(dict(stim=st, program=u, pct=v[u], cond_median_pct=v.median(),
                                 rank_within=(v < v[u]).mean() * 100, n_programs=len(v)))
    k = pd.DataFrame(rows)
    k.to_csv(H.OUT / "rank_ciliated.csv", index=False)
    pd.set_option("display.width", 220)
    print(c.round(3).to_string(index=False))
    print(k.groupby("stim")[["pct", "cond_median_pct", "rank_within"]].median().round(1).to_string())


if __name__ == "__main__":
    main()
