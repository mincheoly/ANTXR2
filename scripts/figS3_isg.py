"""Figure S3, Extended Data (user 2026-12-02: the MX1 figures were removed too early; "I
still don't think they belong in main figure, but I think should be in Figure S3
(canonical ISG expression across type 1, 2, 3 IFN)"). Read with Figure 3d-e: it shows
how strong each interferon stimulus was, so ANTXR2's response can be judged against it.

  a  Canonical ISGs by interferon type, in the two experiments with more than one type.
     Airway ciliated cells (HTEC, GSE274751; 2 donors x 5 times, 3-48 h; IFN-alpha, -beta,
     -gamma, -lambda): UMI-pooled CP10k per donor x stimulus x time over the donor's
     unstimulated control, log2. Skin keratinocytes (GSE36287; 3 donors, arrays; IFN-alpha,
     IFN-gamma): log2 difference per donor (keratinocyte_ifn.py). Genes: ISGF3 targets
     (MX1, IFIT1, ISG15), IFN-gamma (GAF) targets (IRF1, GBP1, CIITA), and ANTXR2.
  b  The same ISG response, a different ANTXR2 response, by cell type, type I interferon
     only: MX1 and ANTXR2 log2 fold change in the same donors. Dermal fibroblasts (Hagai
     2018 bulk, IFN-beta 8 h, 6 donor pairs), six blood cell types (Kang 2018, IFN-beta 6 h,
     donors with >= 20 cells on both sides and ANTXR2 detected on both), airway ciliated
     and secretory cells (Bejjani 2026, IFN-beta 6 h, 4 donors).

Exon counts throughout, as in Figure 3 (each value is a within-experiment, within-gene
ratio; notes/evidence/stimulation.md). Colours (palette.py): a by stimulus, as in 3d;
b MX1 in the reference grey (the yardstick), ANTXR2 purple.

    python figS3_isg.py table   -> /data/antxr2/fig2/tables/S3_htec_isg.csv (reads the HTEC h5ad, ~5 min)
    python figS3_isg.py         -> /data/antxr2/fig2/panels/figS3_isg.{svg,png}, tables/S3_isg.csv
"""
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import fig2b_landscape as F
import palette as PAL

warnings.filterwarnings("ignore")
D = Path("/data/antxr2")
FIG = D / "fig2"
HTEC_H5AD = D / "raw/htec/GSE274751_HTEC_counts.h5ad"
HTEC_TAB = FIG / "tables/S3_htec_isg.csv"
GENES = [("MX1", "ISGF3"), ("IFIT1", "ISGF3"), ("ISG15", "ISGF3"), ("IRF1", "GAF"), ("GBP1", "GAF"),
         ("CIITA", "GAF"), ("ANTXR2", None)]
KERA_PROBE = {"MX1": "202086_at", "IFIT1": "203153_at", "ISG15": "205483_s_at", "IRF1": "202531_at",
              "GBP1": "202270_at", "CIITA": "205101_at", "ANTXR2": "225524_at"}
STIM_COL = {"alpha": PAL.IFN_I, "beta": PAL.IFN_I, "gamma": PAL.IFN_II, "lambda": PAL.IFN_III}
STIM_LAB = {"alpha": "α", "beta": "β", "gamma": "γ", "lambda": "λ"}
CT = {"basal": "basal", "basal/club": "club", "ciliated": "ciliated"}
MIN_CELLS = 20


# ---------------------------------------------------------------- data
def htec_table():
    """CP10k per cell type x donor x stimulus x time for the panel genes (UMIs pooled over
    cells, over total counts, as program_htec_ifn.cmd_mean does for ANTXR2)."""
    import anndata as ad
    a = ad.read_h5ad(HTEC_H5AD, backed="r")
    genes = [g for g, _ in GENES] + ["CXCL9", "CXCL10", "STAT1", "RSAD2"]
    o = a.obs.astype({"cell_type": str, "stim": str, "donor": str}).copy()
    x = pd.DataFrame(a[:, genes].X[:].toarray(), columns=genes)
    x["depth"] = o.total_counts.values
    x["ct"], x["donor"], x["stim"], x["time"] = o.cell_type.map(CT).values, o.donor.values, o.stim.values, \
        o.time.astype(int).values
    x = x[x.ct.notna()]
    g = x.groupby(["ct", "donor", "stim", "time"])
    t = g[genes + ["depth"]].sum()
    t["cells"] = g.size()
    t[genes] = t[genes].div(t.depth, axis=0) * 1e4
    t.reset_index().to_csv(HTEC_TAB, index=False)
    print(f"wrote {HTEC_TAB}")


def isg_by_type():
    """Panel a rows: experiment, gene, stimulus, unit, log2 fold change."""
    rows = []
    t = pd.read_csv(HTEC_TAB)
    t = t[t.ct == "ciliated"]
    ctl = t[t.stim == "control"].set_index("donor")
    for _, r in t[t.stim != "control"].iterrows():
        for g, _ in GENES:
            rows.append(dict(exp="htec", gene=g, stim=r.stim, unit=f"{r.donor} {r.time} h",
                             donor=r.donor, lfc=np.log2(r[g] / ctl.loc[r.donor, g])))
    k = pd.read_csv(D / "keratinocyte_ifn/lfc.csv")
    for g, _ in GENES:
        for _, r in k[k.probe == KERA_PROBE[g]].iterrows():
            stim = {"IFNa": "alpha", "IFNg": "gamma"}[r.stim]
            for i, v in enumerate(r.lfc_donors.split(",")):
                rows.append(dict(exp="kera", gene=g, stim=stim, unit=f"donor {i + 1}", donor=f"donor {i + 1}",
                                 lfc=float(v.replace("+", ""))))
    return pd.DataFrame(rows)


def mx1_vs_antxr2():
    """Panel b rows: cell type, gene (MX1 / ANTXR2), donor, log2 fold change, type I only."""
    from fig3_stim import hagai_pairs
    rows = []
    h = hagai_pairs()
    for _, r in h[h.species == "human"].iterrows():
        rows += [dict(sys="fib", ct="dermal\nfibroblasts", donor=r.treated, gene="MX1", lfc=r.mx1_lfc),
                 dict(sys="fib", ct="dermal\nfibroblasts", donor=r.treated, gene="ANTXR2", lfc=r.antxr2_lfc)]
    k = pd.read_csv(D / "kang/donor.csv")
    for cell, lab in [("CD14+ Monocytes", "CD14+\nmono"), ("Dendritic cells", "DC"),
                      ("FCGR3A+ Monocytes", "FCGR3A+\nmono"), ("B cells", "B"), ("CD4 T cells", "CD4 T"),
                      ("CD8 T cells", "CD8 T")]:
        q = k[(k.cell == cell) & (k.n_ctrl >= MIN_CELLS) & (k.n_stim >= MIN_CELLS) & k.lfc_ANTXR2.notna()]
        for _, r in q.iterrows():
            rows += [dict(sys="kang", ct=lab, donor=str(r.ind), gene="MX1", lfc=r.lfc_MX1),
                     dict(sys="kang", ct=lab, donor=str(r.ind), gene="ANTXR2", lfc=r.lfc_ANTXR2)]
    b = pd.read_csv(D / "hae_ifn/rna_ratios.csv")
    for _, r in b[(b.time == 6) & b.cell_type.isin(["Ciliated", "Secretory"])].iterrows():
        lab = {"Ciliated": "ciliated", "Secretory": "secretory"}[r.cell_type]
        rows += [dict(sys="bej", ct=lab, donor=r.donor, gene="MX1", lfc=r.log2_MX1),
                 dict(sys="bej", ct=lab, donor=r.donor, gene="ANTXR2", lfc=r.log2_ANTXR2)]
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- panels
def spines(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def panel_a(fig, gs, A, ylim):
    """Genes on x (grouped ISGF3 / GAF / ANTXR2), one box per stimulus, coloured as in 3d."""
    rng = np.random.default_rng(3)
    exps = [("htec", ["alpha", "beta", "gamma", "lambda"], "airway ciliated cells\nHTEC, 2 donors × 5 times"),
            ("kera", ["alpha", "gamma"], "skin keratinocytes\nSwindell 2012, 3 donors")]
    axes = []
    for k, (exp, stims, head) in enumerate(exps):
        ax = fig.add_subplot(gs[k], sharey=axes[0] if axes else None)
        axes.append(ax)
        q = A[A.exp == exp]
        x0, ticks, tlabs, gpos, fam = 0.0, [], [], [], {}
        for g, family in GENES:
            if family is None:
                x0 += 0.6                                  # set ANTXR2 apart
            xs = []
            for s in stims:
                v = q[(q.gene == g) & (q.stim == s)].lfc.dropna().values
                col = STIM_COL[s]
                if len(v) >= 4:
                    F.box(ax, x0, v, col, width=0.62, lw=0.7)
                else:
                    ax.plot([x0 - 0.3, x0 + 0.3], [np.median(v)] * 2, color=col, lw=1.3, zorder=3,
                            solid_capstyle="butt")
                F.strip(ax, x0, v, col, half=0.16, s=4.5, alpha=0.9, rng=rng)
                ticks.append(x0); tlabs.append(STIM_LAB[s]); xs.append(x0)
                x0 += 1
            gpos.append((np.mean(xs), g))
            if family:
                fam.setdefault(family, []).extend([xs[0], xs[-1]])
            x0 += 0.7
        ax.axhline(0, color=F.INK2, lw=0.6, zorder=1)
        ax.set_xticks(ticks)
        ax.set_xticklabels(tlabs, fontsize=5.2)
        ax.tick_params(axis="x", length=0, pad=1.5)
        for xm, g in gpos:
            ax.text(xm, -0.105, g, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=5.6,
                    color=F.INK, fontweight="bold" if g == "ANTXR2" else "normal")
        for family, xx in fam.items():
            lo, hi = min(xx) - 0.3, max(xx) + 0.3
            y = -0.2
            ax.plot([lo, hi], [y, y], color=F.INK2, lw=0.6, transform=ax.get_xaxis_transform(), clip_on=False)
            ax.text((lo + hi) / 2, y - 0.03, {"ISGF3": "ISGF3 targets", "GAF": "IFN-γ (GAF) targets"}[family],
                    transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=5.3, color=F.INK2)
        ax.set_xlim(-0.7, x0 - 0.5)
        ax.set_ylim(*ylim)
        ax.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(2))
        ax.tick_params(axis="y", labelsize=5.4, length=2, pad=1)
        ax.text(0, 1.03, head, transform=ax.transAxes, ha="left", va="bottom", fontsize=5.6, color=F.INK,
                linespacing=1.15)
        spines(ax)
        if k:
            plt.setp(ax.get_yticklabels(), visible=False)
    axes[0].set_ylabel("log2 fold change vs control", fontsize=6.0)
    h = [plt.Line2D([], [], marker="s", ls="", ms=4.5, mfc=matplotlib.colors.to_rgba(c, PAL.WASH), mec=c, mew=0.8)
         for c in (PAL.IFN_I, PAL.IFN_II, PAL.IFN_III)]
    axes[0].legend(h, ["type I (α, β)", "IFN-γ", "IFN-λ"], loc="upper right", fontsize=5.4, frameon=False,
                   handletextpad=0.3, borderaxespad=0.2, ncol=3, columnspacing=1.0)
    return axes


def panel_b(ax, B):
    """Cell types on x, MX1 and ANTXR2 side by side per cell type, one point per donor."""
    rng = np.random.default_rng(5)
    order = [("fib", "Hagai 2018 · IFN-β 8 h"), ("kang", "Kang 2018 · blood · IFN-β 6 h"),
             ("bej", "Bejjani 2026 · airway · IFN-β 6 h")]
    col = {"MX1": PAL.REF, "ANTXR2": PAL.ANTXR2}
    x0, ticks, tlabs = 0.0, [], []
    for sys_, head in order:
        q = B[B.sys == sys_]
        xs_sys = []
        for ct in q.ct.drop_duplicates():
            for j, g in enumerate(("MX1", "ANTXR2")):
                v = q[(q.ct == ct) & (q.gene == g)].lfc.dropna().values
                x = x0 + (j - 0.5) * 0.62
                if len(v) >= 4:
                    F.box(ax, x, v, col[g], width=0.5, lw=0.7)
                else:
                    ax.plot([x - 0.25, x + 0.25], [np.median(v)] * 2, color=col[g], lw=1.3, zorder=3,
                            solid_capstyle="butt")
                F.strip(ax, x, v, col[g], half=0.12, s=4.5, alpha=0.9, rng=rng)
            ticks.append(x0); tlabs.append(ct); xs_sys.append(x0)
            x0 += 1.75
        lo, hi = xs_sys[0] - 0.55, xs_sys[-1] + 0.55
        ax.plot([lo, hi], [1.0, 1.0], color=F.INK2, lw=0.6, transform=ax.get_xaxis_transform(), clip_on=False)
        ax.text((lo + hi) / 2, 1.025, head, transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                fontsize=5.4, color=F.INK)
        x0 += 0.5
    ax.axhline(0, color=F.INK2, lw=0.6, zorder=1)
    ax.set_xticks(ticks)
    ax.set_xticklabels(tlabs, fontsize=5.5, linespacing=1.05)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_xlim(-0.8, x0 - 1.4)
    ax.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(2))
    ax.tick_params(axis="y", labelsize=5.4, length=2, pad=1)
    ax.set_ylabel("log2 fold change vs control\n(same donors)", fontsize=6.0)
    spines(ax)
    h = [plt.Line2D([], [], marker="s", ls="", ms=4.5, mfc=matplotlib.colors.to_rgba(c, PAL.WASH), mec=c, mew=0.8)
         for c in (PAL.REF, PAL.ANTXR2)]
    ax.legend(h, ["MX1", "ANTXR2"], loc="upper right", fontsize=5.4, frameon=False, handletextpad=0.3,
              bbox_to_anchor=(1.0, 0.98), ncol=2, columnspacing=1.0)


def main():
    A, B = isg_by_type(), mx1_vs_antxr2()
    pd.concat([A.assign(panel="a"), B.assign(panel="b")], ignore_index=True).to_csv(FIG / "tables/S3_isg.csv",
                                                                                     index=False)
    pd.set_option("display.width", 220)
    print(A.pivot_table(index=["exp", "stim"], columns="gene", values="lfc", aggfunc="median")
          [[g for g, _ in GENES]].round(2).to_string())
    print(B.pivot_table(index=["sys", "ct"], columns="gene", values="lfc", aggfunc=["median", "size"]).round(2)
          .to_string())
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(7.0, 4.9))
    lo = min(A.lfc.min(), B.lfc.min())
    gs = fig.add_gridspec(1, 2, left=0.085, right=0.99, top=0.91, bottom=0.62, width_ratios=[35.5, 16.5],
                          wspace=0.05)
    panel_a(fig, gs, A, (np.floor(lo) - 0.3, np.ceil(A.lfc.max()) + 0.6))
    ax = fig.add_axes([0.085, 0.09, 0.905, 0.34])
    panel_b(ax, B)
    ax.set_ylim(np.floor(lo) - 0.3, np.ceil(B.lfc.max()) + 0.3)
    fig.text(0.005, 0.985, "a", fontsize=10, fontweight="bold", va="top")
    fig.text(0.005, 0.475, "b", fontsize=10, fontweight="bold", va="top")
    png = FIG / "panels/figS3_isg.png"
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    print(f"wrote {png}")


if __name__ == "__main__":
    htec_table() if "table" in sys.argv[1:] else main()
