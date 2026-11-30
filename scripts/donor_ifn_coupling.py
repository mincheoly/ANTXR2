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

    PYTHONPATH=<memento worktree> ANTXR2_LANDSCAPE_RUN=ref python scripts/donor_ifn_coupling.py
    -> /data/antxr2/fig2/tables/2d_donor_ifn.csv (donor x program), 2d_donor_ifn_mean.csv (donor; mean over programs)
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


if __name__ == "__main__":
    main()
