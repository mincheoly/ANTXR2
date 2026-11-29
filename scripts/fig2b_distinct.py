"""Figure 2b, distinguishing version (user 2026-11-24: shared red blocks that do
not separate cell types or states make a boring figure; filter for significance).

Rows: programs that EITHER distinguish the 18 cells OR change with disease state.
  distinguish  heterogeneity across the 18 population x state cells: Cochran's Q
               on rho with donor-bootstrap SEs (cells treated as independent,
               conservative here: shared donors correlate them positively),
               BH q < 0.01, AND noise-corrected spread tau >= --tau
               (DerSimonian-Laird; significance alone keeps 101 of 118 rows,
               so the size of the variation decides)
  state        ordered trend healthy -> CD uninflamed -> CD inflamed (memento
               `anova`, donor bootstrap), BH q < --qtrend over all program x
               population tests, in at least one population
Colour: each program's deviation from its own precision-weighted mean rho over
the 18 cells, so shared coupling reads neutral; the mean itself is the bar
beside the labels. Dots: trend q < 0.10 within that population (filled, on its
inflamed cell). Indicator squares: which criterion admitted the row. Rows
clustered on the deviations; 2b's theme names on the right.

    python scripts/fig2b_distinct.py [--tau 0.06] [--qtrend 0.01]
    -> /data/antxr2/fig2/panels/fig2b_distinct.{svg,png}
       /data/antxr2/fig2/tables/2b_distinct.csv
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.patches import Rectangle
from scipy.cluster.hierarchy import dendrogram, fcluster, linkage, optimal_leaf_ordering
from scipy.spatial.distance import pdist
from scipy.stats import chi2

import fig2_state_changes as S
import fig2b_landscape as F

SL = {"normal": "H", "cd_uninflamed": "U", "cd_inflamed": "I"}


def load():
    R = F.load(F.MAIN, "rho")
    A = pd.concat([pd.read_csv(S.D / f"{slug}__anova3__rho.csv").assign(population=pop)
                   for pop, slug in S.SLUG.items()], ignore_index=True)
    A = A[~A.unit.str.startswith("collectri:")]
    SE = pd.DataFrame(np.nan, index=R.index, columns=R.columns)
    for (p, s) in R.columns:
        g = A[A.population == p].set_index("unit")[f"rho_{SL[s]}_se"]
        SE[(p, s)] = g.reindex(R.index).values
    # trend q: within population (dots) and over all tests (selection)
    T = A[A.active_all].copy()
    T["q_pop"] = 0.0
    for p, g in T.groupby("population"):
        T.loc[g.index, "q_pop"] = S.bh(g.rho_p_trend.values)
    T["q_all"] = S.bh(T.rho_p_trend.values)
    return R, SE, T


def heterogeneity(R, SE):
    rows = []
    for u in R.index:
        th, se = R.loc[u].values.astype(float), SE.loc[u].values.astype(float)
        ok = np.isfinite(th) & np.isfinite(se) & (se > 0)
        th, se = th[ok], se[ok]
        w = 1 / se ** 2
        m = (w * th).sum() / w.sum()
        Q, k = (w * (th - m) ** 2).sum(), len(th)
        tau = np.sqrt(max(0.0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())))
        rows.append(dict(unit=u, k=k, mean=m, Q=Q, p=chi2.sf(Q, k - 1), tau=tau))
    H = pd.DataFrame(rows).set_index("unit")
    H["q"] = S.bh(H.p.values)
    return H


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tau", type=float, default=0.06)
    ap.add_argument("--qtrend", type=float, default=0.01)
    a = ap.parse_args()

    R, SE, T = load()
    H = heterogeneity(R, SE)
    M = F.load(F.MAIN)
    lab = fcluster(F.cluster(M), F.K, "maxclust")
    names = F.name_clusters(M, lab)
    theme = dict(zip(M.index, [names[c][0] for c in lab]))

    dist = set(H[(H.q < 0.01) & (H.tau >= a.tau)].index)
    state = set(T[T.q_all < a.qtrend].unit)
    keep = sorted(dist | state)
    print(f"distinguish (tau >= {a.tau}, q < 0.01): {len(dist)}; state (trend q < {a.qtrend}): {len(state)}; "
          f"both: {len(dist & state)}; shown: {len(keep)} of {len(R)}")

    V = R.loc[keep]
    dev = V.sub(H.loc[keep, "mean"], axis=0)
    X = dev.fillna(0).values
    order = dendrogram(optimal_leaf_ordering(linkage(X, "ward"), pdist(X)), no_plot=True)["leaves"]
    keep = [keep[i] for i in order]
    dev, V = dev.loc[keep], V.loc[keep]

    out = H.loc[keep, ["mean", "tau", "q"]].rename(columns={"q": "q_heterogeneity"})
    out["distinguishes"] = [u in dist for u in keep]
    out["changes_with_state"] = [u in state for u in keep]
    out["program"] = [S.display_name(u) for u in keep]
    out["theme"] = [theme[u] for u in keep]
    out.to_csv("/data/antxr2/fig2/tables/2b_distinct.csv")

    # ---- layout (inches)
    xs, x, groups, prev = [], 0.0, [], None
    for p, short, lin in F.POPS:
        cs = [c for c in dev.columns if c[0] == p]
        if not cs:
            continue
        if prev is not None:
            x += 1.4 if lin != prev else 0.35
        groups.append((p, short, lin, x, x + len(cs)))
        xs += [x + i for i in range(len(cs))]
        x += len(cs)
        prev = lin
    xmax, n = x, len(keep)
    ROW, W = 0.095, 7.2
    LAB_W, IND_W, BAR_W, GAP = 1.42, 0.2, 0.55, 0.08
    HM_X = LAB_W + IND_W + BAR_W + 3 * GAP
    HM_W = 0.165 * (xmax + 0.4)
    BOT, TOP = 1.0, 0.66
    H_IN = BOT + n * ROW + TOP
    fig = plt.figure(figsize=(W, H_IN))
    yb, hh = BOT / H_IN, n * ROW / H_IN
    ax = fig.add_axes([HM_X / W, yb, HM_W / W, hh])
    ax_i = fig.add_axes([(LAB_W + GAP) / W, yb, IND_W / W, hh])
    ax_b = fig.add_axes([(LAB_W + IND_W + 2 * GAP) / W, yb, BAR_W / W, hh])
    ax_s = fig.add_axes([HM_X / W, (BOT + n * ROW + 0.05) / H_IN, HM_W / W, 0.07 / H_IN])

    lim = float(np.ceil(np.nanpercentile(np.abs(dev.values), 98) / 0.05) * 0.05)
    norm = Normalize(-lim, lim)
    for j, xj in enumerate(xs):
        col = dev.values[::-1, [j]]
        ext = (xj, xj + 1, 0, n)
        ax.imshow(np.isnan(col).astype(float), cmap=ListedColormap([(0, 0, 0, 0), F.MASK]), vmin=0, vmax=1,
                  extent=ext, origin="lower", aspect="auto", interpolation="nearest")
        im = ax.imshow(col, cmap=F.DIV_EVEN, norm=norm, extent=ext, origin="lower", aspect="auto",
                       interpolation="nearest")
    xinf = {c[0]: xj for c, xj in zip(dev.columns, xs) if c[1] == "cd_inflamed"}
    sigdots = T[T.q_pop < 0.10]
    for i, u in enumerate(keep):
        y = n - i - 0.5
        for p in sigdots[sigdots.unit == u].population:
            if p in xinf:
                v = dev.loc[u, (p, "cd_inflamed")]
                dark = np.isfinite(v) and abs(float(norm(v)) - 0.5) * 2 > 0.55
                ax.plot(xinf[p] + 0.5, y, "o", ms=2.6, mfc="white" if dark else F.INK, mec="none")
    ax.set_xlim(-0.2, xmax + 0.2)
    ax.set_ylim(0, n)
    ax.axis("off")
    for i, u in enumerate(keep):
        y = n - i - 0.5
        ax.text(xmax + 0.5, y, theme[u], ha="left", va="center", fontsize=5.0, color=F.INK2)
        ax_i.text(-0.15, y, S.display_name(u), ha="right", va="center", fontsize=5.4, color=F.INK,
                  transform=ax_i.transData)
        for k_, flag in enumerate((u in dist, u in state)):
            if flag:
                ax_i.add_patch(Rectangle((k_ + 0.18, y - 0.32), 0.64, 0.64, color=F.INK2, lw=0))
    ax_i.set_xlim(0, 2)
    ax_i.set_ylim(0, n)
    ax_i.axis("off")
    ax_i.text(0.5, n + 0.4, "cells", rotation=90, ha="center", va="bottom", fontsize=5.0, color=F.INK2)
    ax_i.text(1.5, n + 0.4, "state", rotation=90, ha="center", va="bottom", fontsize=5.0, color=F.INK2)
    # mean rho bars
    means = H.loc[keep, "mean"].values
    ax_b.barh(n - np.arange(n) - 0.5, means, height=0.72, color=[F.INK2] * n, lw=0)
    ax_b.axvline(0, color=F.INK, lw=0.5)
    ax_b.set_ylim(0, n)
    ax_b.set_xlim(min(-0.1, means.min() - 0.02), max(0.4, means.max() + 0.02))
    ax_b.set_yticks([])
    for s_ in ("left", "right", "top"):
        ax_b.spines[s_].set_visible(False)
    ax_b.tick_params(axis="x", labelsize=5.0, length=2, width=0.5, pad=1)
    ax_b.set_xticks([0, 0.2, 0.4])
    ax_b.set_xlabel("mean ρ", fontsize=5.4, labelpad=1)
    # state strip, lineage brackets, population labels
    for (p, s), xj in zip(dev.columns, xs):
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
        ax.text((a0 + a1) / 2 + 0.3, -0.4, short, rotation=45, ha="right", va="top", rotation_mode="anchor",
                fontsize=5.8, color=F.INK)
    # colour bar (bottom left, under the labels) + keys (top left, above the labels)
    cx = 0.12
    cax = fig.add_axes([cx / W, 0.34 / H_IN, 1.2 / W, 0.07 / H_IN])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-lim, -lim / 2, 0, lim / 2, lim])
    cb.ax.set_xticklabels([f"{t:+.2f}" if t else "0" for t in [-lim, -lim / 2, 0, lim / 2, lim]])
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=5.4, length=2, width=0.5, color=F.INK2)
    cb.set_label("ρ minus the program's mean\nover the 18 cells", fontsize=5.6, labelpad=2)
    cb.ax.xaxis.set_label_position("top")
    ky = H_IN - 0.14
    for i, s_ in enumerate(F.STATES):
        fig.patches.append(Rectangle((cx / W, (ky - i * 0.11 - 0.03) / H_IN), 0.1 / W, 0.06 / H_IN,
                                     color=F.STATE_COL[s_], lw=0, transform=fig.transFigure))
        fig.text((cx + 0.15) / W, (ky - i * 0.11) / H_IN, F.STATE_LAB[s_], fontsize=5.4, va="center",
                 color=F.INK2)
    fig.text((cx + 1.05) / W, ky / H_IN, "dot: changes with state in that\ncell type (trend H → U → I, q < 0.1)",
             fontsize=5.0, va="top", color=F.INK2)
    png = Path("/data/antxr2/fig2/panels/fig2b_distinct.png")
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    plt.close(fig)
    print(f"wrote {png} ({n} programs; colour limit ±{lim:.2f})")


if __name__ == "__main__":
    main()
