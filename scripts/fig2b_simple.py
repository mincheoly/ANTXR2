"""Figure 2b, simple version (user 2026-11-24: the distinguishing version got too
complicated). Two ideas only:

  rows    programs whose ANTXR2 coupling changes with disease state in at least
          one population: ordered trend healthy -> CD uninflamed -> CD inflamed
          (memento `anova`, donor bootstrap), BH q < 0.01 over all
          program x population tests
  colour  each program's rho minus its own average across the 18 columns
          (6 populations x 3 tissue states), so coupling shared by every column
          reads neutral and only differences between populations or states show;
          the average itself is the bar beside the label

Dots: the population(s) where the state trend is significant (q < 0.10 within
that population), on its inflamed column. Rows are grouped by Figure 2b's
themes (user 2026-11-26: clustering across all rows scattered the themes), in
2b's top-to-bottom order with its two "mixed" clusters merged and placed last;
within each group, rows are clustered on the deviations (Ward, optimal leaf
order). One bracket per group on the right.

    python scripts/fig2b_simple.py [--q 0.01]
    -> /data/antxr2/fig2/panels/fig2b_simple.{svg,png}
       /data/antxr2/fig2/tables/2b_simple.csv
"""
import argparse
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.patches import Rectangle
from scipy.cluster.hierarchy import dendrogram, fcluster, linkage, optimal_leaf_ordering
from scipy.spatial.distance import pdist

import fig2_state_changes as S
import fig2b_distinct as D
import fig2b_landscape as F


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--q", type=float, default=0.01)
    a = ap.parse_args()

    R, _, T = D.load()                                   # rho (18 columns), trend tests
    M = F.load(F.MAIN)
    Z = F.cluster(M)
    lab = fcluster(Z, F.K, "maxclust")
    names = F.name_clusters(M, lab)
    theme = dict(zip(M.index, [names[c][0] for c in lab]))
    drawn = [M.index[i] for i in dendrogram(Z, no_plot=True)["leaves"][::-1]]   # 2b, top -> bottom
    themes = [t for t in dict.fromkeys(theme[u] for u in drawn) if t != "mixed"] + ["mixed"]

    sel = sorted(set(T[T.q_all < a.q].unit))
    V = R.loc[sel]
    avg = V.mean(axis=1, skipna=True)                    # plain average over the 18 columns
    dev = V.sub(avg, axis=0)
    keep, spans = [], []                                 # spans: (theme, first row, last row)
    for th in themes:
        us = [u for u in sel if theme[u] == th]
        if len(us) > 2:
            X = dev.loc[us].fillna(0).values
            us = [us[i] for i in dendrogram(optimal_leaf_ordering(linkage(X, "ward"), pdist(X)),
                                            no_plot=True)["leaves"]]
        if us:
            spans.append((th, len(keep), len(keep) + len(us) - 1))
            keep += us
    print("groups: " + ", ".join(f"{th} {b - a_ + 1}" for th, a_, b in spans))
    dev, avg = dev.loc[keep], avg.loc[keep]
    sig = T[T.q_pop < 0.10]
    out = avg.rename("average_rho").to_frame()
    out["program"] = [S.display_name(u) for u in keep]
    out["theme"] = [theme[u] for u in keep]
    out["changes_in"] = ["; ".join(sig[sig.unit == u].population) for u in keep]
    out.to_csv("/data/antxr2/fig2/tables/2b_simple.csv")
    print(f"{len(keep)} of {len(R)} programs change with state (trend q < {a.q} over all tests)")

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
    ROW, W = 0.1, 7.2
    LAB_W, BAR_W, GAP = 1.45, 0.55, 0.1
    HM_X = LAB_W + BAR_W + 2 * GAP
    HM_W = 0.165 * (xmax + 0.4)
    BOT, TOP = 1.0, 0.66
    H = BOT + n * ROW + TOP
    fig = plt.figure(figsize=(W, H))
    yb, hh = BOT / H, n * ROW / H
    ax = fig.add_axes([HM_X / W, yb, HM_W / W, hh])
    ax_b = fig.add_axes([(LAB_W + GAP) / W, yb, BAR_W / W, hh])
    ax_s = fig.add_axes([HM_X / W, (BOT + n * ROW + 0.05) / H, HM_W / W, 0.07 / H])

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
    for i, u in enumerate(keep):
        y = n - i - 0.5
        for p in sig[sig.unit == u].population:
            if p in xinf:
                v = dev.loc[u, (p, "cd_inflamed")]
                dark = np.isfinite(v) and abs(float(norm(v)) - 0.5) * 2 > 0.55
                ax.plot(xinf[p] + 0.5, y, "o", ms=2.8, mfc="white" if dark else F.INK, mec="none")
        ax_b.text(-0.02, y, S.display_name(u), ha="right", va="center", fontsize=5.6, color=F.INK,
                  transform=ax_b.get_yaxis_transform())
    # group separators (as in 2b) and one bracket + label per group on the right
    for th, r0, r1 in spans[1:]:
        ax.axhline(n - r0, color=F.SURF, lw=1.1)
    xb = xmax + 0.6
    want = [n - (r0 + r1 + 1) / 2 for _, r0, r1 in spans]
    got = F.spread(want, gap=1.0, lo=0.5, hi=n - 0.5)
    for (th, r0, r1), yw, yg in zip(spans, want, got):
        ax.plot([xb, xb], [n - r1 - 1 + 0.15, n - r0 - 0.15], color=F.INK2, lw=0.7, clip_on=False,
                solid_capstyle="butt")
        ax.plot([xb, xb + 0.35, xb + 0.75], [yw, yw, yg], color=F.INK2, lw=0.5, clip_on=False)
        mixed = th == "mixed"
        ax.text(xb + 0.9, yg, textwrap.fill(th, 25), ha="left", va="center", fontsize=5.8, clip_on=False,
                linespacing=1.0,
                color=F.INK2 if mixed else F.INK, fontweight="normal" if mixed else "bold")
    ax.set_xlim(-0.2, xmax + 0.2)
    ax.set_ylim(0, n)
    ax.axis("off")
    ax_b.barh(n - np.arange(n) - 0.5, avg.values, height=0.72, color=F.INK2, lw=0)
    ax_b.axvline(0, color=F.INK, lw=0.5)
    ax_b.set_ylim(0, n)
    ax_b.set_xlim(min(-0.1, avg.min() - 0.02), max(0.4, avg.max() + 0.02))
    ax_b.set_yticks([])
    for s_ in ("left", "right", "top"):
        ax_b.spines[s_].set_visible(False)
    ax_b.tick_params(axis="x", labelsize=5.0, length=2, width=0.5, pad=1)
    ax_b.set_xticks([0, 0.2, 0.4])
    ax_b.set_xlabel("average ρ", fontsize=5.4, labelpad=1)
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
    # colour bar (bottom left) + keys (top left)
    cx = 0.12
    cax = fig.add_axes([cx / W, 0.34 / H, 1.2 / W, 0.07 / H])
    ticks = [-lim, -lim / 2, 0, lim / 2, lim]
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=ticks)
    cb.ax.set_xticklabels([f"{t:+.2f}" if t else "0" for t in ticks])
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=5.4, length=2, width=0.5, color=F.INK2)
    cb.set_label("ρ minus the program's average", fontsize=5.6, labelpad=2)
    cb.ax.xaxis.set_label_position("top")
    ky = H - 0.14
    for i, s_ in enumerate(F.STATES):
        fig.patches.append(Rectangle((cx / W, (ky - i * 0.11 - 0.03) / H), 0.1 / W, 0.06 / H,
                                     color=F.STATE_COL[s_], lw=0, transform=fig.transFigure))
        fig.text((cx + 0.15) / W, (ky - i * 0.11) / H, F.STATE_LAB[s_], fontsize=5.4, va="center", color=F.INK2)
    fig.lines.append(plt.Line2D([(cx + 1.12) / W], [ky / H], marker="o", ms=2.8, mfc=F.INK, mec="none",
                                transform=fig.transFigure))
    fig.text((cx + 1.2) / W, ky / H, "changes with state in this\npopulation (q < 0.1)", fontsize=5.0,
             va="top", color=F.INK2)
    png = Path("/data/antxr2/fig2/panels/fig2b_simple.png")
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    plt.close(fig)
    print(f"wrote {png} ({n} programs, {H:.1f} in tall; colour limit ±{lim:.2f})")


if __name__ == "__main__":
    main()
