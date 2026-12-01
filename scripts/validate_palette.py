"""Palette checks for figure colours: a Python port of the dataviz skill's
validate_palette.js (thresholds and formulas unchanged; Node is not installed
here). Categorical: lightness band, chroma floor, CVD separation (Machado 2009,
protan / deutan), normal-vision floor, contrast vs surface. Ordinal (--ordinal):
monotone lightness, adjacent delta L, light-end contrast, single hue.

    python scripts/validate_palette.py "#hex,#hex,..." [--ordinal] [--surface "#fcfcfb"] [--pairs all]
"""
import math
import sys

BAND = {"light": (0.43, 0.78), "dark": (0.48, 0.7)}
CHROMA_FLOOR = 0.10
CVD_TARGET, CVD_FLOOR, NORMAL_FLOOR, CONTRAST_MIN = 8.0, 6.0, 15.0, 3.0
ORDINAL_MIN_DL, ORDINAL_LIGHT_FLOOR = 0.06, 2.0
MACHADO = {"protan": [[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216], [-0.003882, -0.048116, 1.051998]],
           "deutan": [[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413], [-0.011820, 0.042940, 0.968881]],
           "tritan": [[1.255528, -0.076749, -0.178779], [-0.078411, 0.930809, 0.147602], [0.004733, 0.691367, 0.303900]]}


def srgb(h):
    h = h.strip().lstrip("#")
    return [int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)]


def s2lin(c):
    return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4


def lin(h):
    return [s2lin(c) for c in srgb(h)]


def lum(h):
    r, g, b = lin(h)
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def contrast(a, b):
    hi, lo = sorted([lum(a), lum(b)], reverse=True)
    return (hi + 0.05) / (lo + 0.05)


def oklab_lin(c):
    r, g, b = c
    l = (0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b) ** (1 / 3)
    m = (0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b) ** (1 / 3)
    s = (0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b) ** (1 / 3)
    return [0.2104542553 * l + 0.7936177850 * m - 0.0040720468 * s,
            1.9779984951 * l - 2.4285922050 * m + 0.4505937099 * s,
            0.0259040371 * l + 0.7827717662 * m - 0.8086757660 * s]


def oklch(h):
    L, a, b = oklab_lin(lin(h))
    return L, math.hypot(a, b)


def okhue(h):
    _, a, b = oklab_lin(lin(h))
    return (math.degrees(math.atan2(b, a)) % 360 + 360) % 360


def sim(h, k):
    r, g, b = lin(h)
    M = MACHADO[k]
    return [min(1, max(0, M[i][0] * r + M[i][1] * g + M[i][2] * b)) for i in range(3)]


def dE(a, b, k=None):
    x = oklab_lin(sim(a, k) if k else lin(a))
    y = oklab_lin(sim(b, k) if k else lin(b))
    return 100 * math.dist(x, y)


def categorical(p, mode="light", surface="#ffffff", pairs="adjacent"):
    lo, hi = BAND[mode]
    out = []
    off = [(c, round(oklch(c)[0], 3)) for c in p if not lo <= oklch(c)[0] <= hi]
    out.append(("Lightness band", not off, off or f"all inside L {lo}-{hi}"))
    lowc = [(c, round(oklch(c)[1], 3)) for c in p if oklch(c)[1] < CHROMA_FLOOR]
    out.append(("Chroma floor", not lowc, lowc or f"all >= {CHROMA_FLOOR}"))
    n = len(p)
    pl = [(i, j) for i in range(n) for j in range(i + 1, n)] if pairs == "all" else [(i, i + 1) for i in range(n - 1)]
    w = min((dE(p[i], p[j], k), k, p[i], p[j]) for k in ("protan", "deutan") for i, j in pl)
    st = "PASS" if w[0] >= CVD_TARGET else "WARN" if w[0] >= CVD_FLOOR else "FAIL"
    out.append(("CVD separation", st, f"worst {w[2]}-{w[3]} dE {w[0]:.1f} ({w[1]})"))
    nw = min((dE(p[i], p[j]), p[i], p[j]) for i, j in pl)
    out.append(("Normal-vision floor", nw[0] >= NORMAL_FLOOR, f"worst {nw[1]}-{nw[2]} dE {nw[0]:.1f}"))
    low = [(c, round(contrast(c, surface), 2)) for c in p if contrast(c, surface) < CONTRAST_MIN]
    out.append(("Contrast vs surface", "WARN" if low else "PASS", low or f"all >= {CONTRAST_MIN}:1"))
    return out


def ordinal(p, mode="light", surface="#ffffff"):
    out = []
    Ls = [oklch(c)[0] for c in p]
    mono = Ls == sorted(Ls) or Ls == sorted(Ls, reverse=True)
    out.append(("Lightness monotone", mono, [round(l, 3) for l in Ls]))
    thin = [(p[i], p[i + 1], round(abs(Ls[i + 1] - Ls[i]), 3)) for i in range(len(p) - 1)
            if abs(Ls[i + 1] - Ls[i]) < ORDINAL_MIN_DL]
    out.append(("Adjacent dL", not thin, thin or f"all gaps >= {ORDINAL_MIN_DL}"))
    lightest = max(p, key=lambda c: oklch(c)[0]) if mode == "light" else min(p, key=lambda c: oklch(c)[0])
    cr = contrast(lightest, surface)
    out.append(("Light-end contrast", cr >= ORDINAL_LIGHT_FLOOR, f"{lightest} {cr:.2f}:1"))
    hs = [okhue(c) for c in p]
    sp = max(hs) - min(hs)
    sp = 360 - sp if sp > 180 else sp
    out.append(("Single hue", sp <= 40, f"hue spread {sp:.0f} deg"))
    return out


if __name__ == "__main__":
    pal = sys.argv[1].split(",")
    a = sys.argv[2:]
    mode = a[a.index("--mode") + 1] if "--mode" in a else "light"
    surface = a[a.index("--surface") + 1] if "--surface" in a else "#ffffff"
    pairs = a[a.index("--pairs") + 1] if "--pairs" in a else "adjacent"
    kind = "ordinal" if "--ordinal" in a else "categorical"
    res = ordinal(pal, mode, surface) if kind == "ordinal" else categorical(pal, mode, surface, pairs)
    print(f"Palette ({mode}, surface {surface}, {kind}): {len(pal)} slots")
    for name, st, d in res:
        g = {True: "PASS", False: "FAIL"}.get(st, st)
        print(f"  [{g:4}] {name:22} {d}")
