"""Figure 2b: the program-coupling landscape, global view.

Every non-TF program (118: Hallmark 50, CytoSig 43, PROGENy 14, matrisome 8,
Bracq 2, IEG core 1) x IBDverse ileum enterocyte populations and pooled
fibroblasts, by state (18 cells). TF regulons (CollecTRI, 482) are left out
(user 2026-11-24): they outnumber everything else 4:1 and their labels read as
single genes. Goblet and myeloid populations (14 cells) go to a supplementary
panel in the same row order (user 2026-11-24).

Value = ANTXR2's percentile among its 200 span-matched genes for that program,
minus 50 (0 = a typical matched gene, +50 = above all 200), PC1 scheme only.
A program x cell is masked (grey) when the program's activity barely varies in
that cell (activity SD < 0.2, the cut-off used across the landscape scripts):
there is nothing to couple to, so no value is drawn rather than a noisy one.

Rows are clustered on the main panel's 18 cells only (Ward on the masked-as-0
matrix, optimal leaf order) and cut at k = 8; clusters are named from their
members where a theme is clear, and called "mixed" where it is not. Mitosis /
WNT and structural ECM share a cluster up to k = 11: both sit low in
fibroblasts and lift at top villus -- a shared pattern, not a biological link.
Cluster boundaries depend on the method (adjusted Rand 0.32-0.58 against
average/complete linkage, row-mean imputation and 75% column subsamples); the
inflammatory core is the most stable (53-100% of member pairs stay together).
Nothing downstream rests on membership: the specific panels test their own
programs.

Why the percentile: excess = activity_sd x (rho_ANTXR2 - mean rho_anchor)
exactly, and the percentile ranks only the second factor, so every cell
compares ANTXR2 with its matched genes on equal terms. Excess weights cells by
program activity spread (fibroblasts and inflamed cells dominate); raw rho has
no matched-gene correction (LGR5hi stem reads 0.26 for IFN while ANTXR2's
excess there is -0.01). The pooled-fibroblast IFN rise in excess (0.13 -> 0.18
-> 0.23) is activity spread (0.52 -> 0.88) at a flat correlation contrast
(0.24 -> 0.27), so the percentile (96 -> 96 -> 99) is not hiding it.
`--compare` prints all of this; `--metric excess|rho` renders the alternatives.

A gutter left of the heatmap marks the rows the specific panels zoom into
(IFN -> 2g, E2F/MYC and G2M -> 2d-e, collagens -> 2f), and a strip above it
gives the mean over the 5 IFN programs per column with its value printed, so
the state step reads directly (user 2026-11-24: single IFN rows inside a
26-row red cluster did not show that inflamed tissue has higher raw rho).

Columns keep biological order (enterocyte crypt -> villus, fibroblasts;
supplement: goblet MUC2 lo -> hi, myeloid; healthy / CD uninflamed / CD
inflamed within each). Fibroblasts are the pooled population only: the two
ADAMDEC1 subtypes are single-state and are the subject of the collagen panel.

No in-panel title (captions: story/fig2_captions.md).

    python scripts/fig2b_landscape.py --explore   # cluster profiles, robustness, saturation
    python scripts/fig2b_landscape.py --splits    # which cluster splits at k = 7..11
    python scripts/fig2b_landscape.py             # draw both panels
    -> /data/antxr2/fig2/panels/fig2b_landscape.{svg,png}
       /data/antxr2/fig2/panels/figS2_landscape_goblet_myeloid.{svg,png}
       /data/antxr2/fig2/tables/{2b_landscape,S2_landscape_goblet_myeloid}.csv
"""
import argparse
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.patches import Rectangle
from scipy.cluster.hierarchy import dendrogram, fcluster, linkage, optimal_leaf_ordering
from scipy.spatial.distance import pdist

warnings.filterwarnings("ignore")
SRC = Path("/data/antxr2/program_coexpr/output/landscape_ref/coupling.csv")
OUT = Path("/data/antxr2/fig2")
SD_MIN = 0.2
K = 8

# (author population, axis label, lineage); goblet labels drop "goblet" because
# the lineage bracket above carries it.
POPS = [
    ("Enterocyte stem OLFM4lo LGR5hi", "stem OLFM4lo LGR5hi", "Enterocyte"),
    ("Enterocyte stem MKI67", "stem MKI67", "Enterocyte"),
    ("Enterocyte progenitor crypt OLFM4hi", "prog crypt OLFM4hi", "Enterocyte"),
    ("Enterocyte progenitor/precursor crypt OLFM4lo", "prog/prec crypt OLFM4lo", "Enterocyte"),
    ("Enterocyte top villus", "top villus", "Enterocyte"),
    ("Ileum goblet MUC2lo BCAS1int", "MUC2lo BCAS1int", "Goblet"),
    ("Ileum goblet MUC2int", "MUC2int", "Goblet"),
    ("Ileum goblet MUC2hi BCAS1hi", "MUC2hi BCAS1hi", "Goblet"),
    ("Ileum goblet MUC2hi SPINK4hi", "MUC2hi SPINK4hi", "Goblet"),
    ("fibroblast (pooled)", "all fibroblasts", "Fibroblast"),
    ("Monocyte S100A8/9", "monocyte S100A8/9", "Myeloid"),
    ("Macrophage CD163hi", "macrophage CD163hi", "Myeloid"),
]
# Main panel: the lineages the paper follows (enterocyte growth axis, fibroblast
# collagen / IFN). Goblet and myeloid go to the supplement (user 2026-11-24),
# drawn in the main panel's row order so rows can be matched across the two.
MAIN = ("Enterocyte", "Fibroblast")
SUPP = ("Goblet", "Myeloid")
STATES = ["normal", "cd_uninflamed", "cd_inflamed"]
STATE_COL = {"normal": "#b5b3ad", "cd_uninflamed": "#6d6b66", "cd_inflamed": "#0b0b0b"}
STATE_LAB = {"normal": "Healthy", "cd_uninflamed": "CD uninflamed", "cd_inflamed": "CD inflamed"}

# Cluster names, keyed by a member that identifies the cluster (robust to the
# arbitrary cluster numbering). Examples use one naming style throughout.
THEMES = [
    ("hallmark:E2F_TARGETS", "Growth & biosynthesis", "E2F, MYC, mTORC1, DNA repair"),
    ("hallmark:OXIDATIVE_PHOSPHORYLATION", "Energy metabolism", "OXPHOS, fatty acids, glycolysis"),
    ("hallmark:G2M_CHECKPOINT", "Mitosis & structural ECM", "G2M, WNT/β-catenin, collagens, EMT"),
    ("hallmark:INTERFERON_ALPHA_RESPONSE", "Inflammatory & interferon", "IFN-α/γ, TNF/NF-κB, IL-1, JAK-STAT"),
    ("hallmark:TGF_BETA_SIGNALING", "Growth factor & TGF-β", "TGF-β, EGF, HGF, hypoxia"),
    ("hallmark:NOTCH_SIGNALING", "Morphogen & secreted matrix", "NOTCH, WNT, VEGF, proteoglycans"),
    ("hallmark:XENOBIOTIC_METABOLISM", "mixed", "xenobiotic, bile acid, IL-13, p53"),
    ("cytosig:IL6", "mixed", "IL-6, NO, cholesterol, EGFR"),
]

# Rows the specific panels zoom into, marked in a gutter left of the heatmap so
# the overview points at them (global -> specific) and their state gradient can
# be read on known rows.
MARKS = [
    ("IFN", ["cytosig:IFN1", "cytosig:IFNG", "hallmark:INTERFERON_ALPHA_RESPONSE",
             "hallmark:INTERFERON_GAMMA_RESPONSE", "progeny:JAK-STAT"]),
    ("E2F · MYC", ["hallmark:E2F_TARGETS", "hallmark:MYC_TARGETS_V1"]),
    ("G2M", ["hallmark:G2M_CHECKPOINT"]),
    ("collagens", ["matrisome:NABA_COLLAGENS"]),
]

INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
MASK = "#c4c2bb"
# Diverging: blue <-> red, equal steps per arm, neutral grey midpoint.
DIV = LinearSegmentedColormap.from_list("div", [
    "#104281", "#1c5cab", "#2a78d6", "#6da7ec", "#b7d3f6", "#f0efec",
    "#f7c6bb", "#ef8f78", "#e0563e", "#b8331f", "#861f12"])
DIV.set_bad((0, 0, 0, 0))


def _to_oklab(h):
    c = np.array([int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)])
    c = np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
    lms = np.array([[0.4122214708, 0.5363325363, 0.0514459929],
                    [0.2119034982, 0.6806995451, 0.1073969566],
                    [0.0883024619, 0.2817188376, 0.6299787005]]) @ c
    return np.array([[0.2104542553, 0.7936177850, -0.0040720468],
                     [1.9779984951, -2.4285922050, 0.4505937099],
                     [0.0259040371, 0.7827717662, -0.8086757660]]) @ np.cbrt(lms)


def _from_oklab(lab):
    lms = np.array([[1, 0.3963377774, 0.2158037573], [1, -0.1055613458, -0.0638541728],
                    [1, -0.0894841775, -1.2914855480]]) @ lab
    c = np.array([[4.0767416621, -3.3077115913, 0.2309699292],
                  [-1.2684380046, 2.6097574011, -0.3413193965],
                  [-0.0041960863, -0.7034186147, 1.7076147010]]) @ lms ** 3
    c = np.clip(c, 0, 1)
    return np.where(c <= 0.0031308, 12.92 * c, 1.055 * c ** (1 / 2.4) - 0.055)


def even_ramp(stops, n=128):
    """Interpolate hex stops in OKLab with positions proportional to lightness
    change, so lightness falls evenly along the ramp (equal value steps look
    like equal colour steps)."""
    lab = np.array([_to_oklab(h) for h in stops])
    pos = np.concatenate([[0], np.cumsum(np.abs(np.diff(lab[:, 0])))])
    pos /= pos[-1]
    t = np.linspace(0, 1, n)
    return [_from_oklab(np.array([np.interp(x, pos, lab[:, k]) for k in range(3)])) for x in t]


# Lightness-even diverging map: the palette's blue ramp (700 -> 100) and a red
# arm built to mirror its lightness, meeting at the neutral grey midpoint. The
# darkest steps are reserved for the extremes, so the 0.1-0.35 band where most
# coupling lives spans the light-to-strong part of each arm.
NEUTRAL_MID = "#f0efec"
BLUE_ARM = ["#0d366b", "#1c5cab", "#2a78d6", "#5598e7", "#86b6ef", "#b7d3f6", NEUTRAL_MID]
RED_ARM = [NEUTRAL_MID, "#f8d2c6", "#f3a48d", "#e46f51", "#c9452c", "#9b2a19", "#5e140a"]
DIV_EVEN = ListedColormap(even_ramp(BLUE_ARM) + even_ramp(RED_ARM)[1:], name="div_even")
DIV_EVEN.set_bad((0, 0, 0, 0))
plt.rcParams.update({
    "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "legend.fontsize": 6.5, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "text.color": INK, "axes.linewidth": 0.6, "figure.facecolor": SURF,
    "axes.facecolor": SURF, "savefig.facecolor": SURF, "legend.frameon": False,
    "font.family": "DejaVu Sans", "svg.fonttype": "none",
})


# Colour scales per statistic: (offset added for display, vmin, vmax, ticks, label).
# pct is the drawn panel; the others exist for comparison (--metric) and use a
# symmetric scale clipped at the 98th centile of |value|.
SCALES = {
    "pct": "ANTXR2 percentile among\n200 span-matched genes",
    "excess": "ANTXR2 coupling minus mean of\n200 span-matched genes (β units)",
    "rho": "ANTXR2–program correlation\n(no matched-gene correction)",
    "beta": "ANTXR2 coupling β\n(no matched-gene correction)",
    "excess_z": "ANTXR2 excess over 200\nspan-matched genes (z)",
}


# Colour options (CLI): map ("even" = DIV_EVEN, "old" = DIV), symmetric limit
# (None = 99th centile of |value| rounded up to 0.05, so ~1% of cells clip) and
# a power curve on |value| for raw statistics (gamma > 1 keeps weak values pale
# and saves the strong end for real coupling). User 2026-11-24: the colour
# saturated too fast. Measured on raw rho (OKLab): with a fixed lightness range,
# the contrast of a single step such as stem MKI67 .10 -> .32 (~28) cannot rise
# without darkening the panel -- a 0.45 limit raised it to 34 but put 21% of
# cells in deep red (vs 9%). So the limit stays 0.5 and a 1.8 curve keeps weak
# and moderate coupling light: mean lightness 0.70 -> 0.76, deep-red cells
# 8.8% -> 5.8%, healthy IFN cells (.10-.16) render pale so the step to ~.3
# reads as pale -> red. Cost: weak negatives are paler too (growth axis
# 0 -> -0.20 contrast 27 -> 14); strong negatives stay clearly blue, and the
# growth axis has its own panel.
COLOR = dict(cmap="even", vmax=None, gamma=1.8)


def scale_for(M, metric):
    from matplotlib.colors import FuncNorm, Normalize
    cmap = DIV_EVEN if COLOR["cmap"] == "even" else DIV
    if metric == "pct":
        return dict(offset=0 + 50, norm=Normalize(0, 100), cmap=cmap, ticks=[0, 25, 50, 75, 100],
                    label=SCALES[metric])
    lim = COLOR["vmax"] or {"rho": 0.5}.get(metric)   # rho: 0.2% of cells clipped
    if lim is None:
        lim = float(np.nanpercentile(np.abs(M.values), 99))
        step = 0.05 if lim < 1 else 0.5
        lim = round(float(np.ceil(lim / step - 1e-9) * step), 3)
    g = COLOR["gamma"]
    if g == 1:
        norm = Normalize(-lim, lim)
    else:
        norm = FuncNorm((lambda x: np.sign(x) * np.abs(x) ** g,
                         lambda y: np.sign(y) * np.abs(y) ** (1 / g)), vmin=-lim, vmax=lim)
    # ticks: 0 and multiples of a round step inside the limit (no collisions near
    # 0, where a power curve compresses the scale)
    step = 0.2 if lim >= 0.4 else (0.1 if lim >= 0.2 else 0.05)
    k = np.round(np.arange(step, lim + 1e-9, step), 3)
    ticks = list(-k[::-1]) + [0.0] + list(k)
    return dict(offset=0, norm=norm, cmap=cmap, ticks=ticks, label=SCALES[metric])


def load(lineages, metric="pct"):
    pops = [p for p, _, lin in POPS if lin in lineages]
    L = pd.read_csv(SRC)
    L = L[(L.scheme == "pc1") & ~L.unit.str.startswith("collectri:") & L.population.isin(pops)].copy()
    val = L.pct - 50 if metric == "pct" else L[metric]
    L["v"] = np.where(L.activity_sd >= SD_MIN, val, np.nan)
    cols = [(p, s) for p in pops for s in STATES
            if ((L.population == p) & (L.state == s)).any()]
    M = (L.pivot_table(index="unit", columns=["population", "state"], values="v", dropna=False)
         .reindex(columns=pd.MultiIndex.from_tuples(cols)))
    return M


def cluster(M):
    X = M.fillna(0).values
    Z = optimal_leaf_ordering(linkage(X, "ward"), pdist(X))
    return Z


def explore(M, Z):
    """Cluster profiles, cluster robustness, and the percentile-saturation check
    quoted in the caption."""
    from sklearn.metrics import adjusted_rand_score
    present = set(M.columns.get_level_values(0))
    grp = {}
    for p, short, g in POPS:
        if p in present:
            grp.setdefault(g if g != "Enterocyte" else ("villus" if "villus" in p else "crypt"), []).append(p)
    print(f"{M.shape[0]} programs x {M.shape[1]} cells; masked {M.isna().mean().mean():.1%}")
    lab = fcluster(Z, K, "maxclust")
    try:
        names = name_clusters(M, lab)
    except AssertionError as e:
        print("THEMES no longer fit:", e)
        names = {c: (f"cluster {c}", "") for c in set(lab)}
    print(f"\n== clusters (k={K}): mean percentile - 50 by lineage | by state ==")
    for c in np.unique(lab):
        units = M.index[lab == c]
        prof = {g: np.nanmean(M.loc[units, [cc for cc in M.columns if cc[0] in ps]].values)
                for g, ps in grp.items()}
        st = {STATE_LAB[s]: np.nanmean(M.loc[units, [cc for cc in M.columns if cc[1] == s]].values)
              for s in STATES}
        print(f"[{c}] {names[c][0]:26s} n={len(units):3d}  " + " ".join(f"{g}:{v:+4.0f}" for g, v in prof.items())
              + "  |  " + " ".join(f"{s}:{v:+4.0f}" for s, v in st.items()))
        print("      " + ", ".join(units))

    # Robustness. J = Jaccard of the cluster holding the key program (exact
    # boundary); kept = within-cluster pairs still together (core holds even if
    # it merged with a neighbour).
    print("\n== robustness against the drawn clustering ==")
    keys = [k for k, _, _ in THEMES[:6]]
    pos = {k: list(M.index).index(k) for k in keys}

    def compare(alt, name):
        out = []
        for k, i in pos.items():
            a = np.where(lab == lab[i])[0]
            b = set(np.where(alt == alt[i])[0])
            same = alt[a][:, None] == alt[a][None, :]
            kept = (same.sum() - len(a)) / (len(a) * (len(a) - 1))
            out.append(f"{names[lab[i]][0][:13].strip()} J={len(set(a) & b) / len(set(a) | b):.2f}/kept={kept:.2f}")
        print(f"{name:26s} ARI={adjusted_rand_score(lab, alt):.2f}  " + "  ".join(out))

    X0 = M.fillna(0).values
    Xr = M.apply(lambda r: r.fillna(r.mean()), axis=1).values
    compare(fcluster(linkage(X0, "average", metric="correlation"), K, "maxclust"), "average / correlation")
    compare(fcluster(linkage(X0, "complete"), K, "maxclust"), "complete / euclidean")
    compare(fcluster(linkage(Xr, "ward"), K, "maxclust"), "ward, masked = row mean")
    rng = np.random.default_rng(0)
    for b in range(3):
        keep = rng.choice(X0.shape[1], int(X0.shape[1] * 0.75), replace=False)
        compare(fcluster(linkage(X0[:, keep], "ward"), K, "maxclust"), f"ward, 75% of cells #{b}")

    # Saturation: the percentile rank flattens a state effect that the excess
    # correlation shows (IFN programs, the 2g set without TF regulons).
    print("\n== IFN programs (non-TF): median percentile vs median excess, by state ==")
    ifn = ["cytosig:IFN1", "cytosig:IFNG", "hallmark:INTERFERON_ALPHA_RESPONSE",
           "hallmark:INTERFERON_GAMMA_RESPONSE", "progeny:JAK-STAT"]
    L = pd.read_csv(SRC)
    L = L[(L.scheme == "pc1") & L.unit.isin(ifn) & (L.activity_sd >= SD_MIN)
          & L.population.isin([p for p, _, _ in POPS])]
    for metric in ("pct", "excess"):
        t = L.pivot_table(index="population", columns="state", values=metric, aggfunc="median")
        t = t.reindex(index=[p for p, _, _ in POPS], columns=STATES)
        print(f"\n{metric}:\n" + t.round(2 if metric == "excess" else 0).to_string())


def compare_metrics(M, Z):
    """What changes if the colour is a raw statistic instead of the percentile."""
    from scipy.stats import spearmanr
    from sklearn.metrics import adjusted_rand_score
    lab = fcluster(Z, K, "maxclust")
    names = name_clusters(M, lab)
    L = pd.read_csv(SRC)
    L = L[(L.scheme == "pc1") & L.unit.isin(M.index) & L.population.isin(set(M.columns.get_level_values(0)))
          & (L.activity_sd >= SD_MIN)].copy()
    L["theme"] = L.unit.map(dict(zip(M.index, [names[c][0] for c in lab])))

    print("== agreement with the percentile over the 18 drawn cells (unmasked entries) ==")
    for m in ("excess_z", "excess", "beta", "rho"):
        print(f"  {m:9s} Spearman {spearmanr(L.pct, L[m]).statistic:.2f}")

    print("\n== per theme: raw coupling vs what a typical matched gene shows (means) ==")
    t = L.groupby("theme")[["rho", "beta", "anchor_mean", "excess", "pct"]].mean()
    t["anchor share of beta"] = (t.anchor_mean / t.beta).where(t.beta.abs() > 0.01)
    print(t.round(3).to_string())

    print("\n== per cell: spread of excess (sd over programs) -- what a shared scale weights ==")
    s = L.groupby(["population", "state"]).excess.agg(["std", lambda x: x.abs().max()])
    s.columns = ["sd", "max |excess|"]
    print(s.round(3).to_string())

    print("\n== re-clustering on each statistic (Ward, k=8) vs the percentile clustering ==")
    keys = [k for k, _, _ in THEMES[:6]]
    for m in ("excess_z", "excess", "rho"):
        X = load(MAIN, m).reindex(index=M.index, columns=M.columns).fillna(0).values
        alt = fcluster(linkage(X, "ward"), K, "maxclust")
        out = []
        for k in keys:
            i = list(M.index).index(k)
            a = np.where(lab == lab[i])[0]
            same = alt[a][:, None] == alt[a][None, :]
            out.append(f"{names[lab[i]][0][:13].strip()} kept={(same.sum() - len(a)) / (len(a) * (len(a) - 1)):.2f}")
        print(f"  {m:9s} ARI={adjusted_rand_score(lab, alt):.2f}  " + "  ".join(out))

    print("\n== IFN state effect (5 non-TF IFN programs, median), healthy -> CD uninflamed -> CD inflamed ==")
    ifn = ["cytosig:IFN1", "cytosig:IFNG", "hallmark:INTERFERON_ALPHA_RESPONSE",
           "hallmark:INTERFERON_GAMMA_RESPONSE", "progeny:JAK-STAT"]
    for m in ("pct", "excess", "rho"):
        t = L[L.unit.isin(ifn)].pivot_table(index="population", columns="state", values=m, aggfunc="median")
        t = t.reindex(index=[p for p, _, _ in POPS if p in t.index], columns=STATES)
        print(f"\n{m}:\n" + t.round(0 if m == "pct" else 3).to_string())


def name_clusters(M, lab):
    names = {}
    for key, name, ex in THEMES:
        c = lab[list(M.index).index(key)]
        assert c not in names, f"{key} shares a cluster with {names[c]}"
        names[c] = (name, ex)
    assert set(names) == set(lab), "a cluster has no theme entry"
    return names


def spread(y, gap, lo, hi):
    """Push label centres apart to at least `gap`, keeping them inside [lo, hi]."""
    y = np.array(y, float)
    o = np.argsort(y)
    s = y[o]
    for i in range(1, len(s)):
        s[i] = max(s[i], s[i - 1] + gap)
    s -= max(0, s[-1] - hi)
    for i in range(len(s) - 2, -1, -1):
        s[i] = min(s[i], s[i + 1] - gap)
    s += max(0, lo - s[0])
    y[o] = s
    return y


# Pastel theme (user 2026-12-01: "let's try a pastel theme overall"). Mid-tone marks,
# pastel tints for fills; validated with validate_palette.py (stimulus hues all pairs
# pass; grey vs coral protan dE 7.4 is in the 6-8 band, legal with the text labels every
# box carries; mustard and grey contrast < 3:1, also labelled; states pass the ordinal
# checks).
P_REF = "#928e87"            # control / reference
P_T1 = "#e76f51"             # type I interferon (and interferon response: ISG score)
P_T2 = "#3d7cc9"             # IFN-gamma (type II)
P_T3 = "#d6ae2b"             # IFN-lambda (type III)
P_ACCENT = "#7464d8"         # ANTXR2; emphasis (human)
P_STATE = {"normal": "#82b8ad", "cd_uninflamed": "#4f9a8f", "cd_inflamed": "#1f665d"}
P_WASH = 0.32                # box fill alpha: a pastel tint of the mark colour


def tint(col, f=0.75):
    """Mix a colour toward the surface by f (0 = colour, 1 = surface)."""
    c = np.array(matplotlib.colors.to_rgb(col))
    s_ = np.array(matplotlib.colors.to_rgb(SURF))
    return tuple((1 - f) * c + f * s_)


def box(ax, x, v, col, width=0.5, lw=0.8, wash=0.1, whis=1.5, zorder=3):
    """Box for box + strip panels (user 2026-11-30; dataviz skill): hairline outline in
    the series colour, a ~10% wash, a heavier median, whiskers, no outlier marks
    (the strip draws every point)."""
    bp = ax.boxplot([v], positions=[x], widths=width, whis=whis, showfliers=False, patch_artist=True,
                    medianprops=dict(color=col, lw=lw * 1.8, solid_capstyle="butt"),
                    boxprops=dict(edgecolor=col, lw=lw), whiskerprops=dict(color=col, lw=lw),
                    capprops=dict(color=col, lw=lw), zorder=zorder, manage_ticks=False)
    for b in bp["boxes"]:
        b.set_facecolor(matplotlib.colors.to_rgba(col, wash))
    return bp


def strip(ax, x, v, col, half=0.15, s=5, alpha=0.8, rng=None, zorder=4):
    """Jittered points with a surface ring, centred on x."""
    rng = rng if rng is not None else np.random.default_rng(0)
    ax.scatter(x + rng.uniform(-half, half, len(v)), v, s=s, color=col, edgecolor=SURF, lw=0.3, alpha=alpha,
               zorder=zorder)


def draw(M, Z, letter, stem, table, metric="pct"):
    """Draw M's columns with rows in Z's leaf order and Z's k-cluster brackets.
    The supplement passes its own columns with the main panel's Z; --metric
    passes another statistic with the percentile panel's Z (same rows)."""
    sc = scale_for(M, metric)
    n = M.shape[0]
    leaves = dendrogram(Z, no_plot=True)["leaves"]          # bottom -> top
    lab = fcluster(Z, K, "maxclust")
    names = name_clusters(M, lab)
    R = M.iloc[leaves]
    rl = lab[leaves]

    # x layout: one unit per column, gaps between populations and wider ones
    # between lineages.
    xs, x, groups, prev = [], 0.0, [], None
    for p, short, lin in POPS:
        cs = [c for c in M.columns if c[0] == p]
        if not cs:
            continue
        if prev is not None:
            x += 1.4 if lin != prev else 0.35
        groups.append((p, short, lin, x, x + len(cs)))
        xs += [x + i for i in range(len(cs))]
        x += len(cs)
        prev = lin
    xmax = x

    W, H = 7.2, 4.33
    BOT, HM_H, STRIP, IFN_H = 0.86, 2.9, 0.07, 0.14
    X0, GUT = 1.22, 0.74                                    # gutter between dendrogram and heatmap for MARKS
    HM_W = min(3.95, 0.165 * (xmax + 0.4))                  # same cell width in main and supplement
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([X0 / W, BOT / H, HM_W / W, HM_H / H])
    ax_d = fig.add_axes([0.08 / W, BOT / H, (X0 - GUT - 0.08) / W, HM_H / H])
    y_ifn = BOT + HM_H + 0.05
    ax_m = fig.add_axes([X0 / W, y_ifn / H, HM_W / W, IFN_H / H])
    ax_s = fig.add_axes([X0 / W, (y_ifn + IFN_H + 0.05) / H, HM_W / W, STRIP / H])

    # dendrogram (left), same y coordinates as the heatmap rows: leaf i at 10i+5
    dendrogram(Z, orientation="left", no_labels=True, color_threshold=0,
               above_threshold_color=INK2, ax=ax_d)
    for c in ax_d.collections:
        c.set_linewidth(0.45)
    ax_d.set_ylim(0, 10 * n)
    ax_d.axis("off")

    # heatmap, one image per column (masked cells drawn first as grey)
    V = R.values
    for j, xj in enumerate(xs):
        col = V[:, [j]]
        ext = (xj, xj + 1, 0, 10 * n)
        ax.imshow(np.isnan(col).astype(float), cmap=ListedColormap([(0, 0, 0, 0), MASK]),
                  vmin=0, vmax=1, extent=ext, origin="lower", aspect="auto", interpolation="nearest")
        im = ax.imshow(col + sc["offset"], cmap=sc["cmap"], norm=sc["norm"], extent=ext,
                       origin="lower", aspect="auto", interpolation="nearest")
    # IFN summary strip: mean over the marked IFN programs per column, with values,
    # so the state step (e.g. stem MKI67 healthy -> inflamed) reads directly
    ifn_units = [u for u in MARKS[0][1] if u in R.index]
    ifn_mean = R.loc[ifn_units].mean(axis=0, skipna=True).values
    for j, xj in enumerate(xs):
        v = ifn_mean[j]
        if np.isnan(v):
            continue
        ax_m.imshow([[v + sc["offset"]]], cmap=sc["cmap"], norm=sc["norm"],
                    extent=(xj + 0.03, xj + 0.97, 0, 1), aspect="auto")
        frac = abs(float(sc["norm"](v + sc["offset"])) - 0.5) * 2
        txt = f"{v + sc['offset']:.0f}" if metric == "pct" else f"{v:.2f}".replace("0.", ".")
        ax_m.text(xj + 0.5, 0.5, txt, ha="center", va="center", fontsize=4.6,
                  color="white" if frac > 0.55 else INK)
    ax_m.set_xlim(-0.2, xmax + 0.2)
    ax_m.set_ylim(0, 1)
    ax_m.axis("off")
    ax_m.text(-0.25 - 0.06 / (HM_W / (xmax + 0.4)), 0.5, "IFN mean (5)", ha="right", va="center",
              fontsize=5.6, color=INK, clip_on=False)

    # cluster separators
    bounds = [i for i in range(1, n) if rl[i] != rl[i - 1]]
    for b in bounds:
        ax.axhline(10 * b, color=SURF, lw=1.1)
    ax.set_xlim(-0.2, xmax + 0.2)
    ax.set_ylim(0, 10 * n)
    ax.axis("off")

    # state strip (top) + lineage brackets above it
    for (p, s), xj in zip(M.columns, xs):
        ax_s.add_patch(Rectangle((xj + 0.06, 0), 0.88, 1, color=STATE_COL[s], lw=0))
    ax_s.set_xlim(ax.get_xlim())
    ax_s.set_ylim(0, 1)
    ax_s.axis("off")
    lin_span = {}
    for p, short, lin, a0, a1 in groups:
        lo, hi = lin_span.get(lin, (a0, a1))
        lin_span[lin] = (min(lo, a0), max(hi, a1))
    for lin, (a0, a1) in lin_span.items():
        ax_s.plot([a0 + 0.1, a1 - 0.1], [1.9, 1.9], color=INK2, lw=0.6, clip_on=False)
        ax_s.text((a0 + a1) / 2, 2.25, lin, ha="center", va="bottom", fontsize=6.3, clip_on=False)

    # marked rows (gutter): a prong per row, joined per group, label to the left
    unit_w = HM_W / (xmax + 0.4)                            # inches per data unit on x
    xp1, xp0 = -0.25, -0.25 - 0.10 / unit_w                 # prongs end just left of the heatmap
    xlab = xp0 - 0.06 / unit_w
    pos = {u: i for i, u in enumerate(R.index)}
    groups_y = [(lab_, sorted(10 * pos[u] + 5 for u in us if u in pos)) for lab_, us in MARKS]
    groups_y = [(lab_, ys) for lab_, ys in groups_y if ys]
    want = [np.mean(ys) for _, ys in groups_y]
    got = spread(want, gap=10 * n * 0.045, lo=10 * n * 0.01, hi=10 * n * 0.99)
    for (lab_, ys), yw, yg in zip(groups_y, want, got):
        for y in ys:
            ax.plot([xp0, xp1], [y, y], color=INK, lw=0.6, clip_on=False, solid_capstyle="butt")
        ax.plot([xp0, xp0], [min(ys), max(ys)], color=INK, lw=0.6, clip_on=False)
        ax.plot([xp0, xlab + 0.02 / unit_w], [yw, yg], color=INK2, lw=0.4, clip_on=False)
        ax.text(xlab, yg, lab_, ha="right", va="center", fontsize=5.6, color=INK, clip_on=False)

    # population labels (bottom), rotated
    for p, short, lin, a0, a1 in groups:
        ax.text((a0 + a1) / 2 + 0.3, -18, short, rotation=45, ha="right", va="top",
                rotation_mode="anchor", fontsize=5.8, color=INK)

    # cluster brackets + labels (right)
    xb = xmax + 0.6
    order = []
    for c in dict.fromkeys(rl):
        rows = np.where(rl == c)[0]
        order.append((c, rows.min(), rows.max()))
    want = [10 * (lo + hi + 1) / 2 for _, lo, hi in order]
    got = spread(want, gap=10 * n * 0.088, lo=10 * n * 0.03, hi=10 * n * 0.97)
    xl = xmax + 2.2
    for (c, lo, hi), yw, yg in zip(order, want, got):
        ax.plot([xb, xb], [10 * lo + 3, 10 * (hi + 1) - 3], color=INK2, lw=0.7, clip_on=False,
                solid_capstyle="butt")
        ax.plot([xb, xb + 0.5, xl - 0.4], [yw, yw, yg], color=INK2 if abs(yw - yg) < 1 else "#a3a29c",
                lw=0.5, clip_on=False)
        name, ex = names[c]
        mixed = name == "mixed"
        ax.text(xl, yg + 4, f"{name}" + ("" if mixed else f"  ({hi - lo + 1})"), ha="left",
                va="bottom", fontsize=6.3, color=INK2 if mixed else INK,
                fontweight="normal" if mixed else "bold", clip_on=False)
        ax.text(xl, yg - 2, ex + (f"  ({hi - lo + 1})" if mixed else ""), ha="left", va="top",
                fontsize=5.5, color=INK2, clip_on=False)

    # colour bar + mask swatch + state key (bottom right)
    cx, cw = X0 + HM_W + 0.55, 1.85
    cax = fig.add_axes([cx / W, 0.40 / H, cw / W, 0.07 / H])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=sc["ticks"])
    if metric != "pct":
        cb.ax.set_xticklabels([f"{t:+.2g}" if t else "0" for t in sc["ticks"]])
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=5.8, length=2, width=0.5, color=INK2)
    cb.set_label(sc["label"], fontsize=6, labelpad=2)
    cb.ax.xaxis.set_label_position("top")
    mx = fig.add_axes([cx / W, 0.12 / H, 0.11 / W, 0.07 / H])
    mx.add_patch(Rectangle((0, 0), 1, 1, color=MASK, lw=0))
    mx.axis("off")
    fig.text((cx + 0.17) / W, 0.155 / H, "program inactive in this cell", fontsize=5.8,
             color=INK2, va="center")
    kx = cx
    for i, s in enumerate(STATES):
        yy = H - 0.16 - i * 0.12
        fig.patches.append(Rectangle((kx / W, (yy - 0.035) / H), 0.11 / W, 0.07 / H,
                                     color=STATE_COL[s], lw=0, transform=fig.transFigure))
        fig.text((kx + 0.17) / W, yy / H, STATE_LAB[s], fontsize=5.8, va="center", color=INK2)
    if letter:
        fig.text(0.02 / W, (H - 0.06) / H, letter, fontsize=10, fontweight="bold", va="top")

    (OUT / "panels").mkdir(parents=True, exist_ok=True)
    png = OUT / f"panels/{stem}.png"
    fig.savefig(png.with_suffix(".svg"))
    fig.savefig(png, dpi=300)
    plt.close(fig)

    # table: one row per program, in drawn order (top -> bottom)
    t = R.copy()
    t.columns = [f"{p}|{s}" for p, s in t.columns]
    t = (t + sc["offset"]).round(1 if metric == "pct" else 4)
    t.insert(0, "cluster", [names[c][0] for c in rl])
    t.insert(0, "cluster_examples", [names[c][1] for c in rl])
    t.insert(0, "source", [u.split(":")[0] for u in t.index])
    t = t.iloc[::-1]
    (OUT / "tables").mkdir(parents=True, exist_ok=True)
    t.to_csv(OUT / f"tables/{table}.csv", index_label="program")
    print(f"wrote {png} and tables/{table}.csv ({n} programs x {M.shape[1]} cells)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--explore", action="store_true")
    ap.add_argument("--splits", action="store_true", help="show which cluster splits at each k")
    ap.add_argument("--metric", choices=[m for m in SCALES if m != "pct"],
                    help="comparison render: colour by this statistic, rows as in the percentile panel")
    ap.add_argument("--compare", action="store_true", help="numbers: each statistic against the percentile")
    ap.add_argument("--cmap", choices=["even", "old"], default=COLOR["cmap"])
    ap.add_argument("--vmax", type=float, help="symmetric colour limit (raw statistics)")
    ap.add_argument("--gamma", type=float, default=COLOR["gamma"], help="power curve on |value| (raw statistics)")
    ap.add_argument("--suffix", default="", help="file-name suffix for a colour variant")
    a = ap.parse_args()
    COLOR.update(cmap=a.cmap, vmax=a.vmax, gamma=a.gamma)
    M = load(MAIN)
    Z = cluster(M)
    if a.compare:
        compare_metrics(M, Z)
        return
    if a.metric:
        Mm = load(MAIN, a.metric).reindex(index=M.index, columns=M.columns)
        draw(Mm, Z, "b", f"compare/fig2b_landscape_{a.metric}{a.suffix}", f"compare_2b_{a.metric}", a.metric)
        return
    if a.splits:
        prev = fcluster(Z, 6, "maxclust")
        for k in range(7, 12):
            cur = fcluster(Z, k, "maxclust")
            for c in np.unique(prev):
                parts = np.unique(cur[prev == c])
                if len(parts) > 1:
                    print(f"k={k}: splits n={int((prev == c).sum())} into " + " | ".join(
                        ", ".join(u.split(":")[1] for u in M.index[(prev == c) & (cur == q)]) for q in parts))
            prev = cur
        return
    if a.explore:
        explore(M, Z)
        return
    draw(M, Z, "b", "fig2b_landscape", "2b_landscape")
    S = load(SUPP).reindex(M.index)
    draw(S, Z, None, "figS2_landscape_goblet_myeloid", "S2_landscape_goblet_myeloid")


if __name__ == "__main__":
    main()
