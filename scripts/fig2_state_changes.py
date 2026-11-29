"""Programs whose ANTXR2 coupling changes between CD-uninflamed and CD-inflamed
tissue, in any cell type (user 2026-11-24: "pick out only the ones with
significant changes" -- uninflamed vs inflamed, significant in any cell type).

Test: memento donor bootstrap (2000 draws), CD inflamed minus reference state,
per population. Default: reference = CD uninflamed (donors with both biopsies
are resampled jointly, so they stay paired) and statistic = Δrho, the quantity
the panel plots (memento scale=None; --stat beta tests Δβ = Δ(rho x activity
spread), which also moves when a program merely varies more). Files:
landscape_ref/test_memento/{pop}@cd_inflamed__vs__{pop}@{ref}[__rho].csv from
/data/antxr2/fig2/runs/donor_tests_stat.sh (lean mode, verified bit-identical
to the full-memory run; each run asserts that its observed rho/β reproduces the
landscape's scored value).

Selection rule, fixed before the results were in (stem MKI67 alone: 12 of 104
active non-TF programs at p < 0.05, ~5 expected; none at BH q < 0.05):
  - BH within each population over its active non-TF programs;
  - a program is shown if q < 0.10 in at least one population (filled dot on
    that population's inflamed cell);
  - programs reaching only nominal p < 0.01 are shown with a hollow dot, and
    the number expected by chance is printed.
Rows keep Figure 2b's order (and its theme labels); colour is raw rho on 2b's
scale; columns are 2b's 18 cells. Population tests not yet on disk are named.

The within-population BH is reported next to one BH over every program x
population test (the stricter control for "significant in any cell type").

    python scripts/fig2_state_changes.py [--ref cd_uninflamed|normal] [--stat rho|beta] [--q 0.10] [--p 0.01]
    -> /data/antxr2/fig2/panels/fig2_state_changes_{stat}_{ref}.{svg,png}
       /data/antxr2/fig2/tables/2_state_changes_{stat}_{ref}.csv
"""
import argparse
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from scipy.cluster.hierarchy import dendrogram, fcluster

import fig2b_landscape as F

D = Path("/data/antxr2/program_coexpr/output/landscape_ref/test_memento")
SLUG = {"Enterocyte stem OLFM4lo LGR5hi": "Enterocyte_stem_OLFM4lo_LGR5hi",
        "Enterocyte stem MKI67": "Enterocyte_stem_MKI67",
        "Enterocyte progenitor crypt OLFM4hi": "Enterocyte_progenitor_crypt_OLFM4hi",
        "Enterocyte progenitor/precursor crypt OLFM4lo": "Enterocyte_progenitor_precursor_crypt_OLFM4lo",
        "Enterocyte top villus": "Enterocyte_top_villus",
        "fibroblast (pooled)": "fibroblast_pooled"}
SRC_TAG = {"hallmark": "H", "cytosig": "CS", "progeny": "P", "matrisome": "M", "bracq": "B", "discovery": "D"}
CYTO = {"IFN1": "type I IFN", "IFNG": "IFN-γ", "IFNL": "IFN-λ", "TNFA": "TNF", "TGFB1": "TGF-β1",
        "TGFB3": "TGF-β3", "GMCSF": "GM-CSF", "GCSF": "G-CSF", "MCSF": "M-CSF", "VEGFA": "VEGF-A",
        "LTA": "lymphotoxin-α", "NO": "nitric oxide", "WNT3A": "WNT3A", "Activin A": "activin A"}


# Names that the generic rule renders badly; same gene/pathway spelling across
# sources (TRAIL, NF-κB, TGF-β, TNF), so one pathway reads the same everywhere.
HALLMARK = {"TGF_BETA_SIGNALING": "TGF-β signaling", "TNFA_SIGNALING_VIA_NFKB": "TNF signaling via NF-κB",
            "IL2_STAT5_SIGNALING": "IL-2/STAT5 signaling", "IL6_JAK_STAT3_SIGNALING": "IL-6/JAK/STAT3 signaling",
            "PI3K_AKT_MTOR_SIGNALING": "PI3K/AKT/mTOR signaling", "MTORC1_SIGNALING": "mTORC1 signaling",
            "WNT_BETA_CATENIN_SIGNALING": "WNT/β-catenin signaling", "KRAS_SIGNALING_UP": "KRAS signaling up",
            "KRAS_SIGNALING_DN": "KRAS signaling down", "UV_RESPONSE_UP": "UV response up",
            "UV_RESPONSE_DN": "UV response down", "INTERFERON_ALPHA_RESPONSE": "IFN-α response",
            "INTERFERON_GAMMA_RESPONSE": "IFN-γ response", "REACTIVE_OXYGEN_SPECIES_PATHWAY": "reactive oxygen species",
            "EPITHELIAL_MESENCHYMAL_TRANSITION": "EMT", "P53_PATHWAY": "p53 pathway",
            "NOTCH_SIGNALING": "NOTCH signaling"}
PROGENY = {"TGFb": "TGF-β", "Trail": "TRAIL", "NFkB": "NF-κB", "TNFa": "TNF", "p53": "p53",
           "JAK-STAT": "JAK-STAT", "Hypoxia": "hypoxia", "Androgen": "androgen", "Estrogen": "estrogen"}


def display_name(unit):
    """One style for every source: '<name> · <source tag>'."""
    src, name = unit.split(":", 1)
    if src == "hallmark" and name in HALLMARK:
        name = HALLMARK[name]
    elif src in ("hallmark", "matrisome"):
        name = name.replace("NABA_", "").replace("_", " ").lower()
        name = re.sub(r"\b(dna|uv|il\d+|kras|tnfa|nfkb|tgf|mtorc1|myc|e2f|g2m|pi3k|akt|mtor|jak|stat\d?|wnt|ifn|ecm)\b",
                      lambda m: m.group(0).upper(), name)
    elif src == "progeny":
        name = PROGENY.get(name, name)
    elif src == "cytosig":
        name = CYTO.get(name, re.sub(r"^IL(\d+[A-Z]?)$", r"IL-\1", name))
    elif src == "bracq":
        name = {"WNT_output": "WNT output", "YAP_fetal": "fetal YAP"}.get(name, name)
    elif src == "discovery":
        name = {"IEG_core": "immediate-early genes"}.get(name, name)
    name = name[0].upper() + name[1:] if name[:1].islower() and not name.startswith(("p53", "mTOR")) else name
    return f"{name} · {SRC_TAG[src]}"


def bh(p):
    p = np.asarray(p, float)
    q = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    o = np.argsort(p[ok])
    r = p[ok][o] * ok.sum() / np.arange(1, ok.sum() + 1)
    q[np.where(ok)[0][o]] = np.minimum.accumulate(r[::-1])[::-1].clip(max=1)
    return q


def load_tests(units, stat="rho", ref="cd_uninflamed"):
    """Per population: the raw change (d_raw: Δrho, or Δβ for stat='beta') and the
    peer-relative change (d_rel: Δ(rho - anchor rho), or Δexcess), with BH q
    within the population over its active non-TF programs."""
    raw, rel, suffix = ("rho", "contrast", "__rho") if stat == "rho" else ("beta", "excess", "")
    rows, missing = [], []
    for pop, slug in SLUG.items():
        f = D / f"{slug}@cd_inflamed__vs__{slug}@{ref}{suffix}.csv"
        if not f.exists():
            missing.append(pop)
            continue
        d = pd.read_csv(f).set_index("unit").reindex(units)
        d = d[(d.active_a == True) | (d.active_b == True)].copy()  # noqa: E712
        d = d.rename(columns={f"d_{raw}": "d_raw", f"d_{raw}_se": "d_raw_se", f"d_{raw}_pval": "p_raw",
                              f"d_{rel}": "d_rel", f"d_{rel}_pval": "p_rel"})
        d["q"] = bh(d.p_raw.values)
        d["q_rel"] = bh(d.p_rel.values)
        d["population"] = pop
        rows.append(d.reset_index()[["unit", "population", "d_raw", "d_raw_se", "p_raw", "q", "d_rel", "p_rel",
                                     "q_rel"]])
    T = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    if len(T):
        T["q_pooled"] = bh(T.p_raw.values)          # one BH over every program x population test
    return T, missing


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--q", type=float, default=0.10)
    ap.add_argument("--p", type=float, default=0.01)
    ap.add_argument("--ref", choices=["cd_uninflamed", "normal"], default="cd_uninflamed",
                    help="reference state: CD uninflamed (default; shared donors stay paired) or healthy")
    ap.add_argument("--stat", choices=["rho", "beta"], default="rho",
                    help="rho: test Δrho, the quantity the panel plots (default); beta: Δβ = Δ(rho x activity spread)")
    a = ap.parse_args()

    M = F.load(F.MAIN)                               # 2b rows and clustering (percentile)
    Z = F.cluster(M)
    leaves = dendrogram(Z, no_plot=True)["leaves"]
    lab = fcluster(Z, F.K, "maxclust")
    names = F.name_clusters(M, lab)
    theme = dict(zip(M.index, [names[c][0] for c in lab]))
    R = F.load(F.MAIN, "rho").reindex(index=M.index, columns=M.columns)

    T, missing = load_tests(list(M.index), a.stat, a.ref)
    REFLAB = {"cd_uninflamed": "uninflamed", "normal": "healthy"}[a.ref]
    if not len(T):
        print(f"no {a.stat} test results on disk yet")
        return
    tested = T.population.unique().tolist()
    n_tests = len(T)
    sig = T[T.q < a.q]
    nom = T[(T.q >= a.q) & (T.p_raw < a.p)]
    print(f"contrast: CD inflamed - {REFLAB}; statistic: Δ{a.stat}; tested populations: {len(tested)} of {len(SLUG)}; missing: {missing or 'none'}")
    print(f"tests (program x population): {n_tests}; q < {a.q} (BH within population): {len(sig)}; "
          f"q < {a.q} (one BH over all tests): {(T.q_pooled < a.q).sum()}; "
          f"p < {a.p} only: {len(nom)} (expected by chance at p < {a.p}: {a.p * n_tests:.1f})")
    pooled = set(T[T.q_pooled < a.q].unit)
    keep = [u for u in R.index[leaves][::-1] if u in set(sig.unit) | set(nom.unit)]   # 2b order, top -> bottom
    if not keep:
        print("no program passes; nothing drawn")
        return
    out = T[T.unit.isin(keep)][["unit", "population", "d_raw", "d_raw_se", "p_raw", "q", "q_pooled",
                                "d_rel", "p_rel", "q_rel"]].copy()
    out["program"] = out.unit.map(display_name)
    out["theme"] = out.unit.map(theme)
    Path("/data/antxr2/fig2/tables").mkdir(parents=True, exist_ok=True)
    out.to_csv(f"/data/antxr2/fig2/tables/2_state_changes_{a.stat}_{a.ref}.csv", index=False)
    print(out.sort_values("p_raw")[["program", "population", "d_raw", "p_raw", "q", "q_pooled",
                                     "p_rel"]].round(4).to_string(index=False))

    # ---- draw: rows = kept programs, columns = 2b's 18 cells, colour = raw rho
    sc = F.scale_for(R, "rho")
    V = R.loc[keep]
    xs, x, groups, prev = [], 0.0, [], None
    for p, short, lin in F.POPS:
        cs = [c for c in V.columns if c[0] == p]
        if not cs:
            continue
        if prev is not None:
            x += 1.4 if lin != prev else 0.35
        groups.append((p, short, lin, x, x + len(cs)))
        xs += [x + i for i in range(len(cs))]
        x += len(cs)
        prev = lin
    xmax = x
    n = len(keep)
    ROW = 0.13
    W, LAB_W, BOT, TOP = 7.2, 1.55, 1.0, 0.66
    HM_W = 0.165 * (xmax + 0.4)
    H = BOT + n * ROW + TOP
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([LAB_W / W, BOT / H, HM_W / W, n * ROW / H])
    ax_s = fig.add_axes([LAB_W / W, (BOT + n * ROW + 0.05) / H, HM_W / W, 0.07 / H])
    for j, xj in enumerate(xs):
        col = V.values[::-1, [j]]                     # imshow origin lower: last row at bottom
        ext = (xj, xj + 1, 0, n)
        ax.imshow(np.isnan(col).astype(float), cmap=ListedColormap([(0, 0, 0, 0), F.MASK]), vmin=0, vmax=1,
                  extent=ext, origin="lower", aspect="auto", interpolation="nearest")
        im = ax.imshow(col, cmap=sc["cmap"], norm=sc["norm"], extent=ext, origin="lower", aspect="auto",
                       interpolation="nearest")
    # significance markers on each population's inflamed cell
    xinf = {c[0]: xj for c, xj in zip(V.columns, xs) if c[1] == "cd_inflamed"}
    for i, u in enumerate(keep):
        y = n - i - 0.5
        for _, r in T[T.unit == u].iterrows():
            if r.population not in xinf:
                continue
            filled = r.q < a.q
            if not (filled or r.p_raw < a.p):
                continue
            v = V.loc[u, (r.population, "cd_inflamed")]
            dark = np.isfinite(v) and abs(float(sc["norm"](v)) - 0.5) * 2 > 0.55
            ec = "white" if dark else F.INK
            ax.plot(xinf[r.population] + 0.5, y, marker="o", ms=3.2 if filled else 3.0,
                    mfc=ec if filled else "none", mec=ec, mew=0.7, clip_on=False)
    ax.set_xlim(-0.2, xmax + 0.2)
    ax.set_ylim(0, n)
    ax.axis("off")
    for i, u in enumerate(keep):                      # labels left, theme right
        ax.text(-0.4, n - i - 0.5, display_name(u), ha="right", va="center", fontsize=5.8, color=F.INK,
                fontweight="bold" if u in pooled else "normal")
        ax.text(xmax + 0.5, n - i - 0.5, theme[u], ha="left", va="center", fontsize=5.2, color=F.INK2)
    # state strip + lineage brackets + population labels (as in 2b)
    from matplotlib.patches import Rectangle
    for (p, s), xj in zip(V.columns, xs):
        ax_s.add_patch(Rectangle((xj + 0.06, 0), 0.88, 1, color=F.STATE_COL[s], lw=0))
    ax_s.set_xlim(ax.get_xlim())
    ax_s.set_ylim(0, 1)
    ax_s.axis("off")
    span = {}
    for p, short, lin, a0, a1 in groups:
        lo, hi = span.get(lin, (a0, a1))
        span[lin] = (min(lo, a0), max(hi, a1))
    for lin, (a0, a1) in span.items():
        ax_s.plot([a0 + 0.1, a1 - 0.1], [1.9, 1.9], color=F.INK2, lw=0.6, clip_on=False)
        ax_s.text((a0 + a1) / 2, 2.25, lin, ha="center", va="bottom", fontsize=6.3, clip_on=False)
    for p, short, lin, a0, a1 in groups:
        txt = short + (" (n/t)" if p in missing else "")
        ax.text((a0 + a1) / 2 + 0.3, -0.35, txt, rotation=45, ha="right", va="top", rotation_mode="anchor",
                fontsize=5.8, color=F.INK2 if p in missing else F.INK)
    # colour bar (bottom right, under the theme labels) + keys (top right)
    cx = LAB_W + HM_W + 0.45
    cax = fig.add_axes([cx / W, 0.36 / H, 1.5 / W, 0.07 / H])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=sc["ticks"])
    cb.ax.set_xticklabels([f"{t:+.1f}" if t else "0" for t in sc["ticks"]])
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=5.6, length=2, width=0.5, color=F.INK2)
    cb.set_label("ANTXR2–program correlation\n(non-linear scale)", fontsize=5.8, labelpad=2)
    cb.ax.xaxis.set_label_position("top")
    ky = H - 0.14
    for i, (s_, lab_) in enumerate([(k, F.STATE_LAB[k]) for k in F.STATES]):
        fig.patches.append(Rectangle((cx / W, (ky - i * 0.11 - 0.03) / H), 0.1 / W, 0.06 / H,
                                     color=F.STATE_COL[s_], lw=0, transform=fig.transFigure))
        fig.text((cx + 0.15) / W, (ky - i * 0.11) / H, lab_, fontsize=5.6, va="center", color=F.INK2)
    kx = cx + 0.82
    fig.lines.append(plt.Line2D([(kx + 0.04) / W], [ky / H], marker="o", ms=3.2, mfc=F.INK, mec=F.INK,
                                transform=fig.transFigure))
    fig.text((kx + 0.12) / W, ky / H, f"change q < {a.q:g}", fontsize=5.4, va="center", color=F.INK2)
    fig.lines.append(plt.Line2D([(kx + 0.04) / W], [(ky - 0.11) / H], marker="o", ms=3.0, mfc="none",
                                mec=F.INK, mew=0.7, transform=fig.transFigure))
    fig.text((kx + 0.12) / W, (ky - 0.11) / H, f"p < {a.p:g} only", fontsize=5.4, va="center", color=F.INK2)
    fig.text(cx / W, (ky - 0.36) / H, f"dots: {REFLAB} → inflamed, per cell type\nbold: q < {a.q:g} across all tests", fontsize=5.0, va="top", color=F.INK2)
    png = Path(f"/data/antxr2/fig2/panels/fig2_state_changes_{a.stat}_{a.ref}.png")
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    plt.close(fig)
    print(f"wrote {png} ({n} programs)")


if __name__ == "__main__":
    main()
