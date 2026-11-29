"""IFN coupling by tissue state in two registers (user 2026-11-24): does the
rise with inflammation hold without the comparison to span-matched peer genes?

Register 1, raw: rho = ANTXR2 x program-score correlation in the cell (no
peers). Register 2, peer-relative: excess = activity_sd x (rho - mean anchor
rho); its correlation part is the contrast rho - anchor rho.

Source: memento estimates with the cell-resampling bootstrap (the agreed test;
cells within donor strata), landscape_ref/test_memento/*__estimate__ifn__cells.csv.
rho SE is approximated as beta_se / activity_sd (activity_sd treated as fixed).
State contrasts below compare different donor groups, which a cell bootstrap
does not resample, so their z-scores are optimistic; the donor-bootstrap
comparisons on disk are printed at the end.

    python scripts/fig2g_ifn_registers.py
    -> /data/antxr2/fig2/tables/2g_ifn_registers.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

D = Path("/data/antxr2/program_coexpr/output/landscape_ref/test_memento")
OUT = Path("/data/antxr2/fig2/tables")
IFN = ["cytosig:IFN1", "cytosig:IFNG", "hallmark:INTERFERON_ALPHA_RESPONSE",
       "hallmark:INTERFERON_GAMMA_RESPONSE", "progeny:JAK-STAT"]
POPS = [("Enterocyte_stem_OLFM4lo_LGR5hi", "stem LGR5hi"), ("Enterocyte_stem_MKI67", "stem MKI67"),
        ("Enterocyte_progenitor_crypt_OLFM4hi", "prog crypt OLFM4hi"),
        ("Enterocyte_progenitor_precursor_crypt_OLFM4lo", "prog/prec crypt OLFM4lo"),
        ("Enterocyte_top_villus", "top villus"), ("fibroblast_pooled", "fibroblasts (pooled)")]
STATES = [("normal", "H"), ("cd_uninflamed", "U"), ("cd_inflamed", "I")]


def load():
    rows = []
    for slug, short in POPS:
        for st, s in STATES:
            f = D / f"{slug}@{st}__estimate__ifn__cells.csv"
            if not f.exists():
                continue
            e = pd.read_csv(f).set_index("unit").reindex(IFN)
            e = e[e.active & (e.activity_sd >= 0.2)]
            for u, r in e.iterrows():
                rows.append(dict(population=short, state=s, unit=u, activity_sd=r.activity_sd,
                                 rho=r.rho, rho_se=r.beta_se / r.activity_sd,
                                 anchor_rho=r.rho - r.excess / r.activity_sd,
                                 contrast=r.excess / r.activity_sd,
                                 excess=r.excess, excess_se=r.excess_se, pct=r.pct))
    return pd.DataFrame(rows)


def main():
    T = load()
    OUT.mkdir(parents=True, exist_ok=True)
    T.to_csv(OUT / "2g_ifn_registers.csv", index=False)
    order = [s for _, s in POPS]

    print("== median over the 5 non-TF IFN programs, by state (H / U / I) ==")
    for col in ("rho", "anchor_rho", "contrast", "excess"):
        t = T.pivot_table(index="population", columns="state", values=col, aggfunc="median")
        t = t.reindex(index=order, columns=["H", "U", "I"])
        print(f"\n{col}:\n" + t.round(3).to_string())

    print("\n== healthy -> CD inflamed, per program (cell-bootstrap z; optimistic across donor groups) ==")
    W = T.pivot_table(index=["population", "unit"], columns="state",
                      values=["rho", "rho_se", "excess", "excess_se"])
    out = []
    for (pop, u), r in W.iterrows():
        if np.isnan(r[("rho", "H")]) or np.isnan(r[("rho", "I")]):
            continue
        d_rho = r[("rho", "I")] - r[("rho", "H")]
        z_rho = d_rho / np.hypot(r[("rho_se", "I")], r[("rho_se", "H")])
        d_ex = r[("excess", "I")] - r[("excess", "H")]
        z_ex = d_ex / np.hypot(r[("excess_se", "I")], r[("excess_se", "H")])
        out.append(dict(population=pop, unit=u.split(":")[1], d_rho=d_rho, z_rho=z_rho, d_excess=d_ex, z_excess=z_ex))
    O = pd.DataFrame(out)
    s = O.groupby("population").agg(
        programs=("unit", "size"),
        d_rho_median=("d_rho", "median"), rho_up=("z_rho", lambda z: int((z > 2).sum())),
        rho_down=("z_rho", lambda z: int((z < -2).sum())),
        d_excess_median=("d_excess", "median"), excess_up=("z_excess", lambda z: int((z > 2).sum())),
        excess_down=("z_excess", lambda z: int((z < -2).sum()))).reindex(order).dropna(how="all")
    print(s.round(3).to_string())

    print("\n== donor-bootstrap state comparisons on disk (memento default mode) ==")
    for f in sorted(D.glob("*__vs__*.csv")):
        a, b = f.stem.split("__vs__")
        if a.split("@")[0] != b.split("@")[0] or f.stem.endswith(("__cells", "__both")):
            continue
        c = pd.read_csv(f).set_index("unit").reindex(IFN).dropna(subset=["d_beta"])
        print(f"\n{a} vs {b} (d = A - B):")
        print(c[["d_beta", "d_beta_se", "d_beta_pval", "d_excess", "d_excess_se", "d_excess_pval"]]
              .rename(index=lambda u: u.split(":")[1]).round(3).to_string())


if __name__ == "__main__":
    main()
