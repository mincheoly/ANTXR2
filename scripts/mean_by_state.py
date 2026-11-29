"""Story 3.2 / panel 2d: ANTXR2 mean by state in IBDverse ileal epithelium, tested at the donor level.

Unit: one donor (IBDverse ileum has one sample per donor, so donors in different
states are independent). Value: pooled ANTXR2 CP10k over the donor's cells in the
population (>= 20 cells), as in Figure 1d (fig1cd_row.donor_values).

Per population (the 7 ileal absorptive-lineage populations of Figure 1d):
- healthy vs CD inflamed and healthy vs CD uninflamed: log2 ratio of the
  donor-mean CP10k; 95% CI and two-sided p from a donor bootstrap within state
  (10,000 draws; D1: contrasts involving healthy tissue bootstrap donors), plus
  Mann-Whitney U on the donor values;
- trend healthy -> uninflamed -> inflamed: Spearman of donor value on the
  ordinal state, permutation p (10,000 shuffles of state labels).
BH within each contrast over the 7 populations. Uninflamed vs inflamed is not
tested here: it must be paired within patient (D1), which is A1b.

    python scripts/mean_by_state.py -> /data/antxr2/fig2/tables/2d_mean_by_state.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

import fig1cd_row as R
from fig2_state_changes import bh

OUT = Path("/data/antxr2/fig2/tables/2d_mean_by_state.csv")
NB = 10_000
STATES = ["Healthy", "CD uninflamed", "CD inflamed"]
rng = np.random.default_rng(1)


def boot_ratio(a, b):
    """log2(mean b / mean a), donor bootstrap within each group."""
    obs = np.log2(b.mean() / a.mean())
    ia = rng.integers(0, len(a), (NB, len(a)))
    ib = rng.integers(0, len(b), (NB, len(b)))
    bs = np.log2(b[ib].mean(1) / a[ia].mean(1))
    lo, hi = np.percentile(bs, [2.5, 97.5])
    p = 2 * min((bs <= 0).mean(), (bs >= 0).mean())
    return obs, lo, hi, max(p, 1 / NB)


def main():
    d, _ = R.donor_values()
    d = d[d.tissue == "ileum"]
    rows = []
    for pop, lab in R.POPS["ileum"]:
        s = d[d.author_cell_type == pop]
        v = {st: s[s.state == st].cp10k.values for st in STATES}
        row = dict(population=lab, **{f"n_{st}": len(v[st]) for st in STATES},
                   **{f"mean_{st}": v[st].mean() for st in STATES},
                   **{f"median_{st}": np.median(v[st]) for st in STATES})
        for tag, st in (("I", "CD inflamed"), ("U", "CD uninflamed")):
            lr, lo, hi, p = boot_ratio(v["Healthy"], v[st])
            row.update({f"log2_{tag}vH": lr, f"ci_lo_{tag}vH": lo, f"ci_hi_{tag}vH": hi, f"p_boot_{tag}vH": p,
                        f"p_mw_{tag}vH": mannwhitneyu(v[st], v["Healthy"]).pvalue})
        x = np.concatenate([np.full(len(v[st]), i) for i, st in enumerate(STATES)])
        y = np.concatenate([v[st] for st in STATES])
        r = spearmanr(x, y).statistic
        perm = np.array([spearmanr(rng.permutation(x), y).statistic for _ in range(NB)])
        row.update(trend_rho=r, p_trend=max((np.abs(perm) >= abs(r)).mean(), 1 / NB))
        rows.append(row)
    t = pd.DataFrame(rows)
    for c in ("p_boot_IvH", "p_mw_IvH", "p_boot_UvH", "p_mw_UvH", "p_trend"):
        t[c.replace("p_", "q_", 1)] = bh(t[c].values)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    t.to_csv(OUT, index=False)
    pd.set_option("display.width", 250)
    show = ["population", "n_Healthy", "n_CD uninflamed", "n_CD inflamed", "median_Healthy", "median_CD inflamed",
            "log2_IvH", "ci_lo_IvH", "ci_hi_IvH", "p_boot_IvH", "q_boot_IvH", "q_mw_IvH",
            "log2_UvH", "q_boot_UvH", "trend_rho", "q_trend"]
    print(t[show].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
