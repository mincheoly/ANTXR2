"""Does a three-state (ANOVA-style) test find more than the pairwise ones?
(user 2026-11-24). Reads test_memento/{pop}__anova3__rho.csv written by
`program_landscape_ref_memento.py anova` (one donor-bootstrap run per
population, so every test below uses the same draws):
  omnibus  2-df Wald test that healthy, CD uninflamed and CD inflamed means are equal
  trend    1-df precision-weighted slope across H -> U -> I
  IH, IU   pairwise inflamed - healthy, inflamed - uninflamed
For each test: IFN programs' p per population, and how many active non-TF
programs pass BH q < 0.10 (within population, and one BH over everything).

    python scripts/fig2_anova_summary.py   -> /data/antxr2/fig2/tables/2_anova3_rho.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

import fig2_state_changes as S

D = S.D
IFN = ["cytosig:IFN1", "cytosig:IFNG", "hallmark:INTERFERON_ALPHA_RESPONSE",
       "hallmark:INTERFERON_GAMMA_RESPONSE", "progeny:JAK-STAT"]
TESTS = ["p_omnibus", "p_trend", "p_IH", "p_IU"]


def main():
    rows = []
    for pop, slug in S.SLUG.items():
        f = D / f"{slug}__anova3__rho.csv"
        if not f.exists():
            print(f"missing: {pop}")
            continue
        d = pd.read_csv(f)
        d = d[d.active_all & ~d.unit.str.startswith("collectri:")].copy()
        d["population"] = pop
        rows.append(d)
    T = pd.concat(rows, ignore_index=True)
    T.to_csv("/data/antxr2/fig2/tables/2_anova3_rho.csv", index=False)

    print("== power: active non-TF programs passing BH q < 0.10, by test (rho; peer-relative in brackets) ==")
    out = []
    for t in TESTS:
        r = {"test": t}
        for reg in ("rho", "contrast"):
            col = f"{reg}_{t}"
            within = sum((S.bh(g[col].values) < 0.10).sum() for _, g in T.groupby("population"))
            pooled = (S.bh(T[col].values) < 0.10).sum()
            r[f"{reg} within"] = within
            r[f"{reg} pooled"] = pooled
            r[f"{reg} p<0.05"] = int((T[col] < 0.05).sum())
        out.append(r)
    print(pd.DataFrame(out).set_index("test").to_string())
    print(f"(tests per column: {len(T)}; expected p < 0.05 by chance: {0.05 * len(T):.0f})")

    print("\n== IFN programs: rho by state and p by test ==")
    t = T[T.unit.isin(IFN)].copy()
    t["program"] = t.unit.map(S.display_name).str[:24]
    t["population"] = t.population.str.replace("Enterocyte ", "").str[:22]
    cols = ["population", "program", "rho_H", "rho_U", "rho_I"] + [f"rho_{x}" for x in TESTS]
    print(t[cols].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
