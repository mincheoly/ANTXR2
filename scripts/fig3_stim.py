"""Figure 3 stimulation panels (story §4; three-figure plan D12; user 2026-11-30:
"move onto what we have for figure 3"). Means only; every panel that shows a
change is box + strip with one point per donor (or donor x time), dataviz skill:
ANTXR2 in the accent (violet) or ink, context in grey, labels selective.

  fig3_byifn     d  by cell type, then interferon (user 2026-12-01: old c (weak) and d
                    (type I) merged, MX1 comparison removed): dermal fibroblasts
                    (Hagai 2018 bulk, IFN-beta 8 h, 6 donor pairs; program_ifn_type_split.py
                    bulk), CD14+ monocytes (Kang 2018, IFN-beta 6 h, 8 donors;
                    kang_pbmc_ifnb.py), airway ciliated cells (HTEC: ratio to the donor's
                    control, 2 donors x 5 time points 3-48 h, IFN-alpha, -beta, -gamma,
                    -lambda, program_htec_ifn.py mean.csv; Bejjani 2026: IFN-beta 6 h,
                    4 donors, hae_ifn.py), skin keratinocytes (GSE36287, 3 donors, arrays;
                    probe 225524_at, the better expressed; keratinocyte_ifn.py) under
                    IFN-alpha and -gamma. Levels per donor (user 2026-12-01: "show
                    control separately rather than show fold change"), each experiment on
                    its own axis in its own unit (CPM, CP10k, log2 array), lines joining a
                    donor's control to its stimulated value -> tables/3d_levels.csv.
                    Pastel palette (fig2b_landscape P_*): control grey, type I coral,
                    IFN-gamma blue, IFN-lambda mustard.
  fig3_blood     d  second row of 3d (user 2026-12-01: old 3e folded in): blood cells of
                    one pool, Kang 2018 PBMC, IFN-beta 6 h, six cell types, control vs
                    IFN-beta levels per donor (>= 20 cells both sides). Airway secretory
                    cells (Bejjani, same cultures as ciliated) sit in row 1. Basal cells
                    left out (HTEC and Bejjani disagree; story §4), as are rare types.
  fig3_species   e  human-only in fibroblasts: Hagai bulk per donor pair (human,
                    rhesus, mouse, rat) and Shaw 2017 per species (10 species,
                    type I IFN; filled = FDR < 0.05).

    python scripts/fig3_stim.py -> /data/antxr2/fig2/panels/fig3_{byifn,blood,species}.{svg,png}
                                   /data/antxr2/fig2/tables/3_stim.csv (every plotted value)
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd

import fig2b_landscape as F      # house style, box(), strip()
from fig2_fib_scatter import ACCENT, NEUTRAL

warnings.filterwarnings("ignore")
D = Path("/data/antxr2")
FIG = D / "fig2"
BULK = D / "program_coexpr/output/ifn_type_split/fibroblast/bulk_ifnb.csv"
HAGAI_RAW = D / "raw/fib_ifnb_hagai/bulk"
MX1 = {"human": "ENSG00000157601", "mouse": "ENSMUSG00000000386"}
SHAW = D / "program_coexpr/output/ifn_type_split/shaw2017/antxr_query.csv"
SHAW_NAMES = {"homo_sapiens": "human", "rattus_norvegicus": "rat", "bos_taurus": "cow", "ovis_aries": "sheep",
              "sus_scrofa": "pig", "equus_caballus": "horse", "canis_familiaris": "dog",
              "pteropus_vampyrus": "flying fox", "myotis_lucifugus": "bat (Myotis)", "gallus_gallus": "chicken"}
INK = F.INK


def spines(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


# ---------------------------------------------------------------- data
def hagai_pairs():
    """Human pairs from the bulk run, with MX1 log2 fold change on the same scale
    (median-of-ratios size factors, log2 CPM + 1, as in program_ifn_type_split.cmd_bulk)."""
    b = pd.read_csv(BULK)
    out = []
    for sp, g in b.groupby("species"):
        g = g.copy()
        if sp in MX1:
            m = pd.read_csv(HAGAI_RAW / f"{sp}_IFNB_unst.txt", sep=r"\s+", index_col=0)
            lg = np.log(m[(m > 0).all(1)])
            sf = np.exp(lg.sub(lg.mean(1), axis=0).median())
            L = np.log2(m / sf / m.sum().mean() * 1e6 + 1)
            g["mx1_lfc"] = [L.loc[MX1[sp], t] - L.loc[MX1[sp], u] for t, u in zip(g.treated, g.untreated)]
        out.append(g)
    return pd.concat(out, ignore_index=True)


def load():
    rows = []
    h = hagai_pairs()
    for _, r in h.iterrows():
        rows.append(dict(panel="species", system="Hagai 2018, IFN-β 8 h", group=r.species, unit=r.treated,
                         antxr2=r.antxr2_lfc, mx1=r.get("mx1_lfc", np.nan)))
        if r.species == "human":
            rows.append(dict(panel="weak", system="Hagai 2018, IFN-β 8 h", group="dermal\nfibroblasts", unit=r.treated,
                             antxr2=r.antxr2_lfc, mx1=r.mx1_lfc))
    k = pd.read_csv(D / "kang/donor.csv")
    k = k[k.lfc_ANTXR2.notna()]
    for _, r in k.iterrows():
        rows.append(dict(panel="celltype", system="Kang 2018, IFN-β 6 h", group=r.cell, unit=str(r.ind),
                         antxr2=r.lfc_ANTXR2, mx1=r.lfc_MX1))
        if r.cell == "CD14+ Monocytes":
            rows.append(dict(panel="weak", system="Kang 2018, IFN-β 6 h", group="CD14+\nmonocytes", unit=str(r.ind),
                             antxr2=r.lfc_ANTXR2, mx1=r.lfc_MX1))
    b = pd.read_csv(D / "hae_ifn/rna_ratios.csv")
    b = b[b.time == 6]
    for _, r in b.iterrows():
        rows.append(dict(panel="celltype", system="Bejjani 2026, IFN-β 6 h", group=r.cell_type, unit=r.donor,
                         antxr2=r.log2_ANTXR2, mx1=r.log2_MX1))
        if r.cell_type == "Ciliated":
            rows.append(dict(panel="weak", system="Bejjani 2026, IFN-β 6 h", group="airway\nciliated", unit=r.donor,
                             antxr2=r.log2_ANTXR2, mx1=r.log2_MX1))
    t = pd.read_csv(D / "program_coexpr/output/htec_ifn/mean.csv")
    t = t[(t.ct == "ciliated") & (t.stim != "control")]
    for _, r in t.iterrows():
        rows.append(dict(panel="typeI", system="HTEC ciliated", group=r.stim, unit=f"{r.donor} {r.time} h",
                         antxr2=np.log2(r.ratio), mx1=np.nan))
    kr = pd.read_csv(D / "keratinocyte_ifn/lfc.csv")
    kr = kr[kr.probe == "225524_at"]
    for _, r in kr.iterrows():
        for i, v in enumerate(r.lfc_donors.split(",")):
            rows.append(dict(panel="typeI", system="keratinocytes", group=r.stim, unit=f"donor {i + 1}",
                             antxr2=float(v.replace("+", "")), mx1=np.nan))
    s = pd.read_csv(SHAW)
    s = s[s["query"] == "ANTXR2"]
    for _, r in s.iterrows():
        rows.append(dict(panel="species", system="Shaw 2017, type I IFN", group=SHAW_NAMES[r.species], unit="species",
                         antxr2=r.log2fc, mx1=np.nan, fdr=r.fdr))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- panels
COND_COL = {"control": F.P_REF, "alpha": F.P_T1, "beta": F.P_T1, "gamma": F.P_T2, "lambda": F.P_T3}
COND_LAB = {"control": "control", "alpha": "IFN-α", "beta": "IFN-β", "gamma": "IFN-γ", "lambda": "IFN-λ"}


KANG = [("CD14+ Monocytes", "CD14+\nmono"), ("Dendritic cells", "DC"), ("FCGR3A+ Monocytes", "FCGR3A+\nmono"),
        ("B cells", "B"), ("CD4 T cells", "CD4 T"), ("CD8 T cells", "CD8 T")]
MIN_CELLS = 20


def levels():
    """ANTXR2 level per donor (or donor x time) and condition, in each experiment's own
    unit: control shown, not divided out (user 2026-12-01). ct = cell type where an
    experiment has several (Kang, Bejjani)."""
    import keratinocyte_ifn as K
    rows = []
    b = pd.read_csv(BULK)
    for _, r in b[b.species == "human"].iterrows():
        rows += [dict(sys="fib", ct="fibroblast", donor=r.treated, cond="control", value=r.antxr2_unst),
                 dict(sys="fib", ct="fibroblast", donor=r.treated, cond="beta", value=r.antxr2_ifnb)]
    k = pd.read_csv(D / "kang/donor.csv")
    k = k[k.cell.isin([c for c, _ in KANG]) & (k.n_ctrl >= MIN_CELLS) & (k.n_stim >= MIN_CELLS)]
    for _, r in k.iterrows():
        rows += [dict(sys="kang", ct=r.cell, donor=str(r.ind), cond="control", value=r.ANTXR2_per10k_ctrl),
                 dict(sys="kang", ct=r.cell, donor=str(r.ind), cond="beta", value=r.ANTXR2_per10k_stim)]
    h = pd.read_csv(D / "program_coexpr/output/htec_ifn/mean.csv")
    for _, r in h[h.ct == "ciliated"].iterrows():
        rows.append(dict(sys="htec", ct="ciliated", donor=r.donor, cond=r.stim, value=r.per10k, time=r.time))
    m = pd.read_csv(D / "hae_ifn/rna_means.csv")
    for _, r in m[m.cell_type.isin(["Ciliated", "Secretory"]) & m.time.isin([0, 6])].iterrows():
        rows.append(dict(sys="bej", ct=r.cell_type, donor=r.donor, cond="control" if r.time == 0 else "beta",
                         value=r.ANTXR2_cp10k))
    a = K.load()
    for i in (1, 2, 3):
        for cond, tag in (("control", "untreated"), ("alpha", "IFNa"), ("gamma", "IFNg")):
            rows.append(dict(sys="kera", ct="keratinocyte", donor=f"subject{i}", cond=cond,
                             value=a.loc["225524_at", f"Keratinocytes_{tag}_subject{i}"]))
    return pd.DataFrame(rows)


def facet(ax, x, clusters, unit, head, rng, lines=True):
    """One experiment on its own axis. clusters: [(cell-type key or None, label, conds)].
    One point per donor (HTEC: donor x time, marker = donor); grey lines join a donor's
    control to its stimulated value within a cluster; box where n >= 4, a median tick
    otherwise; "k/n" above each stimulated box = units above their own donor's control.
    Clusters with a label are named under the axis (conditions by colour); otherwise
    each box is named by its condition."""
    donors = sorted(x.donor.unique())
    off = dict(zip(donors, np.linspace(-0.13, 0.13, len(donors)))) if len(donors) > 1 else {donors[0]: 0}
    x0, ticks, tlabs, groups = 0.0, [], [], []
    for ct, lab, conds in clusters:
        xc = x if ct is None else x[x.ct == ct]
        ctrl = xc[xc.cond == "control"].set_index("donor").value
        xs = []
        for j, c in enumerate(conds):
            v = xc[xc.cond == c]
            col = COND_COL[c]
            if c != "control" and lines:
                for _, r in v.iterrows():
                    ax.plot([x0 - j + off[r.donor], x0 + off[r.donor]], [ctrl[r.donor], r.value], color=F.GRID,
                            lw=0.5, zorder=1)
            if len(v) >= 4:
                F.box(ax, x0, v.value.values, col, width=0.55, lw=0.8, wash=F.P_WASH)
            else:
                med = np.median(v.value)
                ax.plot([x0 - 0.25, x0 + 0.25], [med, med], color=col, lw=1.4, zorder=3, solid_capstyle="butt")
            for _, r in v.iterrows():
                mk = "s" if (len(donors) == 2 and r.donor == donors[-1]) else "o"
                ax.scatter(x0 + off[r.donor], r.value, s=8, marker=mk, color=col, edgecolor=F.SURF, lw=0.4, zorder=4)
            if c != "control":
                up = int(sum(r.value > ctrl[r.donor] for _, r in v.iterrows()))
                ax.text(x0, 1.02, f"{up}/{len(v)}", transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                        fontsize=4.9, color=F.INK2)
            ticks.append(x0); tlabs.append(COND_LAB[c]); xs.append(x0)
            x0 += 1
        groups.append((np.mean(xs), lab))
        x0 += 0.5
    if all(lab is None for _, lab in groups):
        ax.set_xticks(ticks)
        ax.set_xticklabels(tlabs, fontsize=5.3, rotation=45, ha="right", rotation_mode="anchor")
    else:
        ax.set_xticks([g for g, _ in groups])
        ax.set_xticklabels([lab for _, lab in groups], fontsize=5.4, linespacing=1.05)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_xlim(-0.6, x0 - 0.9)
    lo, hi = x.value.min(), x.value.max()
    ax.set_ylim((lo - 0.15, hi + 0.15) if unit == "log2" else (0, hi * 1.08))
    ax.tick_params(axis="y", labelsize=5.2, length=2, pad=1)
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.text(0, 1.13, f"{head} · {unit}", transform=ax.transAxes, ha="left", va="bottom", fontsize=5.4, color=F.INK,
            linespacing=1.15)


def legend(fig, x, y):
    h = [plt.Line2D([], [], marker="s", ls="", ms=4.5, mfc=matplotlib.colors.to_rgba(c, F.P_WASH), mec=c, mew=0.8)
         for c in (F.P_REF, F.P_T1, F.P_T2, F.P_T3)]
    fig.legend(h, ["control", "type I interferon (α, β)", "IFN-γ", "IFN-λ"], loc="lower center",
               bbox_to_anchor=(x, y), ncol=4, fontsize=5.4, handletextpad=0.3, columnspacing=1.2, frameon=False)


def by_ifn(fig, L):
    """3d, first row: cultured cells, by cell type then interferon."""
    rng = np.random.default_rng(12)
    sets = [("fib", [(None, None, ["control", "beta"])], "CPM", "dermal fibroblasts\nHagai 2018", True),
            ("htec", [(None, None, ["control", "alpha", "beta", "gamma", "lambda"])], "CP10k",
             "airway ciliated cells\nHTEC, 2 donors × 5 times", False),
            ("bej", [("Ciliated", "ciliated", ["control", "beta"]), ("Secretory", "secretory", ["control", "beta"])],
             "CP10k", "airway epithelium\nBejjani 2026, IFN-β 6 h", True),
            ("kera", [(None, None, ["control", "alpha", "gamma"])], "log2", "skin keratinocytes\nSwindell 2012", True)]
    widths = [sum(len(c) for *_, c in cl) + 0.5 * (len(cl) - 1) + 0.8 for _, cl, *_ in sets]
    gs = fig.add_gridspec(1, len(sets), left=0.07, right=0.995, bottom=0.27, top=0.72, width_ratios=widths, wspace=0.42)
    for k, (key, cl, unit, head, lines) in enumerate(sets):
        facet(fig.add_subplot(gs[k]), L[L.sys == key], cl, unit, head, rng, lines)
    fig.text(0.01, 0.5, "ANTXR2 per donor", rotation=90, ha="left", va="center", fontsize=6.2, color=F.INK)
    legend(fig, 0.55, 0.0)


def blood(fig, L):
    """3d, second row: blood cells of the same donors and pool (Kang 2018), control vs IFN-beta."""
    rng = np.random.default_rng(13)
    ax = fig.add_axes([0.13, 0.2, 0.86, 0.56])
    facet(ax, L[L.sys == "kang"], [(c, lab, ["control", "beta"]) for c, lab in KANG], "CP10k",
          "blood cells, same donors and pool\nKang 2018, IFN-β 6 h", rng)
    ax.set_ylabel("ANTXR2 per donor", fontsize=6.2, labelpad=2)


def species(ax, d):
    rng = np.random.default_rng(10)
    x0, ticks, labels = 0.0, [], []
    xs = []
    for sp in ("human", "rhesus", "mouse", "rat"):
        v = d[(d.system == "Hagai 2018, IFN-β 8 h") & (d.group == sp)].antxr2.values
        col = F.P_ACCENT if sp == "human" else F.P_REF
        F.box(ax, x0, v, col, width=0.55, lw=0.8, wash=F.P_WASH)
        F.strip(ax, x0, v, col, half=0.12, s=7, alpha=0.9, rng=rng)
        ticks.append(x0); labels.append(sp); xs.append(x0)
        x0 += 1
    ax.text(np.mean(xs), 1.32, "per donor\n(Hagai 2018)", ha="center", va="bottom", fontsize=5.6, color=F.INK,
            linespacing=1.1)
    x0 += 0.5
    sh = d[d.system == "Shaw 2017, type I IFN"]
    sh = pd.concat([sh[sh.group == "human"], sh[sh.group != "human"]])
    xs = []
    for _, r in sh.iterrows():
        col = F.P_ACCENT if r.group == "human" else F.P_REF
        filled = r.fdr < 0.05
        ax.scatter(x0, r.antxr2, s=16, marker="D", facecolor=col if filled else F.SURF, edgecolor=col if not filled
                   else F.SURF, lw=0.8 if not filled else 0.4, zorder=4)
        ticks.append(x0); labels.append(r.group); xs.append(x0)
        x0 += 0.55
    ax.text(np.mean(xs), 1.32, "per species\n(Shaw 2017)", ha="center", va="bottom", fontsize=5.6, color=F.INK,
            linespacing=1.1)
    ax.axhline(0, color=F.INK2, lw=0.6, zorder=0)
    ax.axvline(3.75, color=F.GRID, lw=0.6, zorder=0)
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels, fontsize=5.4, rotation=60, ha="right", rotation_mode="anchor")
    ax.tick_params(axis="x", length=0, pad=1)
    ax.set_xlim(-0.6, x0 - 0.25)
    ax.set_ylim(-0.75, 1.3)
    ax.set_yticks([-0.5, 0, 0.5, 1])
    ax.set_yticklabels(["−0.5", "0", "+0.5", "+1"])
    ax.tick_params(axis="y", labelsize=5.8)
    ax.set_ylabel("ANTXR2, type I IFN vs control\n(log2 fold change)", fontsize=6.2)
    spines(ax)
    h = [plt.Line2D([], [], marker="D", ls="", ms=3.5, mfc=F.P_REF, mec=F.SURF),
         plt.Line2D([], [], marker="D", ls="", ms=3.5, mfc=F.SURF, mec=F.P_REF)]
    ax.legend(h, ["FDR < 0.05", "n.s."], loc="upper right", fontsize=5, handletextpad=0.2, borderaxespad=0.1,
              frameon=False, ncol=1)


def save(fig, name):
    png = FIG / f"panels/{name}.png"
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    plt.close(fig)
    print(f"wrote {png}")


def main():
    d = load()
    d.to_csv(FIG / "tables/3_stim.csv", index=False)
    pd.set_option("display.width", 200)
    print(d.groupby(["panel", "system", "group"]).agg(n=("antxr2", "size"), up=("antxr2", lambda v: (v > 0).sum()),
                                                      antxr2=("antxr2", "median"), mx1=("mx1", "median"))
          .round(2).to_string())
    L = levels()
    L.to_csv(FIG / "tables/3d_levels.csv", index=False)
    print(L.groupby(["sys", "ct", "cond"]).value.agg(["size", "median"]).round(3).to_string())
    fig = plt.figure(figsize=(7.0, 2.25))
    by_ifn(fig, L)
    save(fig, "fig3_byifn")
    fig = plt.figure(figsize=(4.0, 2.3))
    blood(fig, L)
    save(fig, "fig3_blood")
    fig = plt.figure(figsize=(3.0, 2.3))
    species(fig.add_axes([0.2, 0.33, 0.77, 0.5]), d)
    save(fig, "fig3_species")


if __name__ == "__main__":
    main()
