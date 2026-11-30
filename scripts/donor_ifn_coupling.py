"""Per-donor IFN coupling, for display (user 2026-11-30: box + strip panels).

The coupling tests (memento donor bootstrap, three-state run; 2_anova3_rho.csv)
estimate each state's coupling by pooling cells within donor x subtype groups.
Here the same estimator runs with each donor as its own condition, so every
donor gets its own value: ANTXR2's noise-corrected rho with each of the 5
non-TF IFN programs, and its excess over the population's 200 matched genes
(rho minus their mean, each estimated in the same donor). Display only; the
tests stay the donor bootstrap of the pooled estimate.

Populations: the five ileal enterocyte populations of the coupling test and
pooled fibroblasts, in healthy, CD uninflamed and CD inflamed IBDverse ileum.
Donors with >= MIN_CELLS cells in the population (memento groups within donor x
subtype, as in the landscape). Fibroblasts are rare in IBDverse ileum: 8-10
donors per state clear the floor (of 13-25).

    PYTHONPATH=<memento worktree> ANTXR2_LANDSCAPE_RUN=ref python scripts/donor_ifn_coupling.py [donors]
    -> /data/antxr2/fig2/tables/2d_donor_ifn.csv (donor x program), 2d_donor_ifn_mean.csv (donor; mean over programs)
    ... donor_ifn_coupling.py test
    -> /data/antxr2/fig2/tables/2d_ifn_mean_test.csv (test of the plotted quantity; see test())
"""
import os
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
OUT = Path("/data/antxr2/fig2/tables")
IFN5 = ["hallmark:INTERFERON_ALPHA_RESPONSE", "hallmark:INTERFERON_GAMMA_RESPONSE", "cytosig:IFN1",
        "cytosig:IFNG", "progeny:JAK-STAT"]
POPS = ["Enterocyte_stem_OLFM4lo_LGR5hi", "Enterocyte_stem_MKI67", "Enterocyte_progenitor_crypt_OLFM4hi",
        "Enterocyte_progenitor_precursor_crypt_OLFM4lo", "Enterocyte_top_villus", "fibroblast_pooled"]
STATES = ["normal", "cd_uninflamed", "cd_inflamed"]
MIN_CELLS = 30


def main():
    import memento
    import program_landscape_ref_memento as M
    from program_config import SEED, TARGET
    progs, _, _ = M.setup()
    anova = pd.read_csv(OUT / "2_anova3_rho.csv")
    rows = []
    for pop in POPS:
        for st in STATES:
            t0 = time.time()
            cell = f"{pop}@{st}"
            X, o, genes, anchors = M.load_cell(cell, lean=True)
            n = o.groupby("donor").size()
            keep = o.donor.isin(n.index[n >= MIN_CELLS]).values
            X, o = X[keep], o[keep].reset_index(drop=True)
            o["condition"] = "d_" + o.donor.astype(str)
            a = M.memento_adata(X, o, genes)
            W = M.weight_frame(progs, IFN5, genes)
            r = memento.ht_program_correlation(a, W, [TARGET], "condition", None, references=list(anchors),
                                               scale=None, num_boot=2, resample_cells=True, random_state=SEED)
            e = r[(r.kind == "estimate") & (r.target == TARGET)]
            e = e.pivot_table(index=["condition", "program"], columns="statistic", values="coef").reset_index()
            e["donor"] = e.condition.str[2:]
            e["n_cells"] = e.donor.map(o.groupby("donor").size().rename(lambda d: str(d)))
            e = e.assign(population=pop, state=st).rename(columns={"coef": "rho", "program": "unit"})
            rows.append(e.drop(columns="condition"))
            print(f"{cell}: {o.donor.nunique()} donors >= {MIN_CELLS} cells (of {len(n)}), "
                  f"{time.time() - t0:.0f}s", flush=True)
    d = pd.concat(rows, ignore_index=True)
    # programs active in all three states (as in the test), named like the test table
    pname = {p.replace(" ", "_").replace("/", "_").replace("(", "").replace(")", ""): p
             for p in anova.population.unique()}
    d["population_test"] = d.population.map(pname)
    assert d.population_test.notna().all(), d.population[d.population_test.isna()].unique()
    act = anova[anova.active_all][["population", "unit"]].assign(active=True)
    d = d.merge(act, left_on=["population_test", "unit"], right_on=["population", "unit"], how="left",
                suffixes=("", "_a")).drop(columns="population_a")
    d["active"] = d.active.fillna(False).astype(bool)
    d.to_csv(OUT / "2d_donor_ifn.csv", index=False)
    m = (d[d.active].groupby(["population", "state", "donor"])
         .agg(rho=("rho", "mean"), excess=("excess", "mean"), n_programs=("unit", "size"), n_cells=("n_cells", "first"))
         .reset_index())
    m.to_csv(OUT / "2d_donor_ifn_mean.csv", index=False)
    pd.set_option("display.width", 200)
    print(m.groupby(["population", "state"]).agg(donors=("donor", "size"), excess_median=("excess", "median"),
                                                 rho_median=("rho", "median"), cells_median=("n_cells", "median"))
          .round(3).to_string())


def test(boot=2000):
    """Donor-bootstrap tests of what 2d plots. Drawn in 2d: the trend across
    healthy -> uninflamed -> inflamed (scores 0, 1, 2; user 2026-11-30: "why not
    just do grouped test 0, 1, 2"), one test per population, BH over the 5. The
    pairwise contrasts are kept in the table. What is tested: ANTXR2's excess over matched genes,
    averaged over the active IFN programs, per state. Same run as the three-state
    test (program_landscape_ref_memento.py anova: one memento call over the three
    states, donors resampled, 2,000 draws, pooled within donor x subtype), with the
    draws kept and the programs averaged within each draw. Contrasts I - H and
    U - H (both involve healthy donors, so donor bootstrap; D1); normal p from
    the draw SE, as in the three-state test. BH over the 5 populations x 2
    contrasts. U vs I is not tested: IBDverse has no donor in both, and D1 asks
    for that contrast within patient. -> 2d_ifn_mean_test.csv"""
    import memento
    import scipy.sparse as sp
    from scipy.stats import norm
    import program_landscape_ref_memento as M
    from fig2_state_changes import bh
    from program_config import SEED, TARGET
    progs, _, _ = M.setup()
    anova = pd.read_csv(OUT / "2_anova3_rho.csv")
    rows = []
    for pop in POPS[:-1]:                                    # epithelium (fibroblasts: not drawn in 2d)
        t0 = time.time()
        cells = [f"{pop}@{s}" for s in STATES]
        loaded = [M.load_cell(c, lean=True) for c in cells]
        genes = loaded[0][2]
        anc = {c: lo[3] for c, lo in zip(cells, loaded)}
        a = M.memento_adata(sp.vstack([lo[0] for lo in loaded]).tocsr(), pd.concat([lo[1] for lo in loaded]), genes)
        ptest = pop.replace("_", " ").replace("progenitor precursor", "progenitor/precursor")
        units = anova[(anova.population == ptest) & anova.active_all & anova.unit.isin(IFN5)].unit.tolist()
        assert units, ptest
        W = M.weight_frame(progs, units, genes)
        try:
            r, draws = memento.ht_program_correlation(a, W, [TARGET], "condition", "donor", references=anc,
                                                      scale=None, num_boot=boot, resample_cells=False,
                                                      random_state=SEED, backend="gpu", return_draws=True)
        except Exception:
            r, draws = memento.ht_program_correlation(a, W, [TARGET], "condition", "donor", references=anc,
                                                      scale=None, num_boot=boot, resample_cells=False,
                                                      random_state=SEED, backend="cpu", return_draws=True)
        th = {s: np.nanmean(draws[(c, "excess")][:, :, 0], axis=1) for s, c in zip(STATES, cells)}   # (1+B,)
        row = dict(population=pop, programs=len(units), **{f"excess_{s}": th[s][0] for s in STATES})
        # trend on ordered scores H = 0, U = 1, I = 2, precision-weighted as in the three-state test
        x = np.array([0.0, 1.0, 2.0])
        ob = np.array([th[s][0] for s in STATES])
        bs = np.column_stack([th[s][1:] for s in STATES])                       # (B, 3)
        w = 1 / np.nanvar(bs, axis=0, ddof=1)
        xbar = (w * x).sum() / w.sum()
        cw = w * (x - xbar)
        den = (cw * (x - xbar)).sum()
        slope, slope_bs = (cw * ob).sum() / den, (bs * cw).sum(1) / den
        se_t = np.nanstd(slope_bs, ddof=1)
        row.update(trend=slope, se_trend=se_t, p_trend=2 * norm.sf(abs(slope / se_t)))
        for tag, (i, j) in (("IH", ("cd_inflamed", "normal")), ("UH", ("cd_uninflamed", "normal"))):
            d = th[i] - th[j]
            se = np.nanstd(d[1:], ddof=1)
            row.update({f"d_{tag}": d[0], f"se_{tag}": se, f"p_{tag}": 2 * norm.sf(abs(d[0] / se))})
        rows.append(row)
        print(f"{pop}: {len(units)} programs, {time.time() - t0:.0f}s", flush=True)
    t = pd.DataFrame(rows)
    q = bh(np.concatenate([t.p_IH.values, t.p_UH.values]))
    t["q_IH"], t["q_UH"] = q[:len(t)], q[len(t):]
    t["q_trend"] = bh(t.p_trend.values)                    # one trend test per population (user 2026-11-30)
    t.to_csv(OUT / "2d_ifn_mean_test.csv", index=False)
    pd.set_option("display.width", 220)
    print(t.round(4).to_string(index=False))


if __name__ == "__main__":
    {"donors": main, "test": test}[sys.argv[1] if len(sys.argv) > 1 else "donors"]()
