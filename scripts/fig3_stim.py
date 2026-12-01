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
                    IFN-alpha and -gamma. Type I boxes ink, IFN-gamma / -lambda grey.
  fig3_celltype  e  cell-type-dependent: Kang PBMC per cell type (donors with ANTXR2
                    counts on both sides) and Bejjani airway ciliated vs secretory
                    (6 h). Basal cells are left out (HTEC and Bejjani disagree; story
                    §4: not cited either way), as are rare types.
  fig3_species   f  human-only in fibroblasts: Hagai bulk per donor pair (human,
                    rhesus, mouse, rat) and Shaw 2017 per species (10 species,
                    type I IFN; filled = FDR < 0.05).

    python scripts/fig3_stim.py -> /data/antxr2/fig2/panels/fig3_{byifn,celltype,species}.{svg,png}
                                   /data/antxr2/fig2/tables/3_stim.csv (every plotted value)
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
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


def up_label(ax, x, v, y, size=5.2):
    v = np.asarray(v)
    ax.text(x, y, f"{int((v > 0).sum())}/{len(v)}", ha="center", va="bottom", fontsize=size, color=F.INK2)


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
def by_ifn(ax, d):
    """Grouped by cell type, then interferon; one point per donor (HTEC: donor x time)."""
    rng = np.random.default_rng(8)
    W_ = d[d.panel == "weak"]
    T_ = d[d.panel == "typeI"]
    groups = [("dermal fibroblasts", [("IFN-β", W_[W_.group == "dermal\nfibroblasts"], "β", "Hagai 2018")]),
              ("CD14+ monocytes", [("IFN-β", W_[W_.group == "CD14+\nmonocytes"], "β", "Kang 2018")]),
              ("airway ciliated cells", [(f"IFN-{g}", T_[(T_.system == "HTEC ciliated") & (T_.group == st)], g, "HTEC")
                                         for st, g in (("alpha", "α"), ("beta", "β"), ("gamma", "γ"), ("lambda", "λ"))]
               + [("IFN-β", W_[W_.group == "airway\nciliated"], "β", "Bejjani 2026")]),
              ("skin keratinocytes", [("IFN-α", T_[(T_.system == "keratinocytes") & (T_.group == "IFNa")], "α", "Swindell 2012"),
                                      ("IFN-γ", T_[(T_.system == "keratinocytes") & (T_.group == "IFNg")], "γ", "Swindell 2012")])]
    x0, ticks, labels, seps = 0.0, [], [], []
    for head, boxes in groups:
        xs, exps = [], []
        for lab, sub, kind, exp in boxes:
            v = sub.antxr2.values
            col = INK if kind in ("α", "β") else NEUTRAL
            F.box(ax, x0, v, col, width=0.52, lw=0.8)
            F.strip(ax, x0, v, col, half=0.12, s=7, alpha=0.9, rng=rng)
            up_label(ax, x0, v, 1.92)
            ticks.append(x0); labels.append(lab); xs.append(x0); exps.append((x0, exp))
            x0 += 1
        ax.text(np.mean(xs), 2.2, head, ha="center", va="bottom", fontsize=5.9, color=F.INK)
        for e in dict.fromkeys(e for _, e in exps):           # experiment under its boxes
            xe = [x for x, ee in exps if ee == e]
            ax.text(np.mean(xe), -1.78, e, ha="center", va="top", fontsize=5.0, color=F.INK2)
        seps.append(x0 - 0.2)
        x0 += 0.6
    for xs_ in seps[:-1]:
        ax.axvline(xs_, color=F.GRID, lw=0.6, zorder=0)
    ax.axhline(0, color=F.INK2, lw=0.6, zorder=0)
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels, fontsize=5.8)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_xlim(-0.6, x0 - 0.9)
    ax.set_ylim(-1.35, 2.15)
    ax.set_yticks([-1, 0, 1, 2])
    ax.set_yticklabels(["−1", "0", "+1", "+2"])
    ax.tick_params(axis="y", labelsize=5.8)
    ax.set_ylabel("ANTXR2, interferon vs control\n(log2 fold change)", fontsize=6.2)
    spines(ax)
    h = [plt.Line2D([], [], marker="s", ls="", ms=4.5, mfc=matplotlib.colors.to_rgba(c, 0.25), mec=c, mew=0.8)
         for c in (INK, NEUTRAL)]
    ax.legend(h, ["type I interferon", "type II / III interferon"], loc="lower left", fontsize=5.4,
              handletextpad=0.3, borderaxespad=0.1, frameon=False, ncol=2, columnspacing=0.8)


def celltype(ax, d):
    rng = np.random.default_rng(9)
    sets = [("Kang 2018, IFN-β 6 h", [("CD14+ Monocytes", "CD14+\nmono"), ("Dendritic cells", "DC"),
                                       ("FCGR3A+ Monocytes", "FCGR3A+\nmono"), ("B cells", "B"),
                                       ("CD4 T cells", "CD4 T"), ("CD8 T cells", "CD8 T")], "blood (PBMC)"),
            ("Bejjani 2026, IFN-β 6 h", [("Ciliated", "ciliated"), ("Secretory", "secretory")], "airway epithelium")]
    x0, ticks, labels = 0.0, [], []
    for system, groups, head in sets:
        xs = []
        for g, lab in groups:
            v = d[(d.system == system) & (d.group == g)].antxr2.values
            F.box(ax, x0, v, INK, width=0.5, lw=0.8)
            F.strip(ax, x0, v, INK, half=0.12, s=7, alpha=0.85, rng=rng)
            up_label(ax, x0, v, 2.02)
            ticks.append(x0); labels.append(lab); xs.append(x0)
            x0 += 1
        ax.text(np.mean(xs), 2.35, f"{head}\n{system.split(',')[0]}", ha="center", va="bottom", fontsize=5.6,
                color=F.INK, linespacing=1.1)
        x0 += 0.6
    ax.axhline(0, color=F.INK2, lw=0.6, zorder=0)
    ax.axvline(5.8, color=F.GRID, lw=0.6, zorder=0)
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels, fontsize=5.6, linespacing=1.05)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, x0 - 0.9)
    ax.set_ylim(-2.2, 2.3)
    ax.set_yticks([-2, -1, 0, 1, 2])
    ax.set_yticklabels(["−2", "−1", "0", "+1", "+2"])
    ax.tick_params(axis="y", labelsize=5.8)
    ax.set_ylabel("ANTXR2, IFN-β vs control,\nsame donor (log2 fold change)", fontsize=6.2)
    spines(ax)


def species(ax, d):
    rng = np.random.default_rng(10)
    x0, ticks, labels = 0.0, [], []
    xs = []
    for sp in ("human", "rhesus", "mouse", "rat"):
        v = d[(d.system == "Hagai 2018, IFN-β 8 h") & (d.group == sp)].antxr2.values
        col = ACCENT if sp == "human" else NEUTRAL
        F.box(ax, x0, v, col, width=0.55, lw=0.8)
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
        col = ACCENT if r.group == "human" else NEUTRAL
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
    h = [plt.Line2D([], [], marker="D", ls="", ms=3.5, mfc=NEUTRAL, mec=F.SURF),
         plt.Line2D([], [], marker="D", ls="", ms=3.5, mfc=F.SURF, mec=NEUTRAL)]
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
    for name, w, box, fn in (("fig3_byifn", 7.0, [0.085, 0.2, 0.905, 0.66], by_ifn),
                             ("fig3_celltype", 4.0, [0.16, 0.17, 0.82, 0.6], celltype),
                             ("fig3_species", 3.0, [0.2, 0.33, 0.77, 0.5], species)):
        fig = plt.figure(figsize=(w, 2.3))
        fn(fig.add_axes(box), d)
        save(fig, name)


if __name__ == "__main__":
    main()
