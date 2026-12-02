"""The paper's palette: one colour per meaning, shared by every figure (user
2026-12-02: "no strong preference on palette selection as long as the colors
are used well to discriminate adjacent data"; dataviz skill). Panel scripts
import roles from here, never hex values.

Roles
    ANTXR2      the gene itself: its row, line, box and label mark (2a, 2c, 3c,
                3f human, S1); SEQ_ANTXR2 is its sequential ramp (1a levels)
    IFN_I       type I interferon, and the interferon response it drives (ISG
                score, IFN programs; 2a score strip via SEQ_IFN, 2b, 2e, 3a-e)
    IFN_II      IFN-gamma            IFN_III   IFN-lambda
    STATE       disease state, an ordinal ramp: healthy -> CD uninflamed -> CD
                inflamed (2d, 3a, 3b, Extended Data)
    REF         control / reference condition, and data shown but not
                highlighted (1b other organs, 3f other species)
    BACKGROUND  context point clouds behind the data (2b, 2e, S1)
    HFS         HFS-involved organs fixed a priori: emphasis by ink, no hue (1a
                labels, 1b)
    DIV         correlation polarity (2c only): blue <-> red, grey midpoint;
                defined in fig2b_landscape (DIV_EVEN), a separate job from the
                categorical hues

Validation (validate_palette.py, a port of the dataviz skill's checks; light
surface SURF):
- ANTXR2, IFN_I, IFN_II, IFN_III, all pairs: lightness band, chroma floor,
  CVD and normal-vision floors pass (worst: IFN_III vs IFN_I, normal 16.5,
  deutan 9.6). IFN_III is 2.06:1 against the surface: relief is the axis
  label every IFN-lambda mark carries.
- ANTXR2 was #6250d6 (Figure 2) / #7464d8 (Figure 3): both collapse onto the
  IFN-gamma blue (normal 8.9-11.5, below the 15 floor). A joint search over
  violet and blue inside the band, both >= 3:1 contrast, against every other
  role, gave ANTXR2 #6022ad and IFN_II #537de2 (worst pair over all roles:
  normal 16.9, CVD 16.3).
- STATE passes the ordinal checks (monotone, gaps >= 0.06, light end 2.17:1,
  single hue).
- BACKGROUND clears 15 (normal and CVD) against every role it sits behind
  (IFN_III 15.6, REF 19.1).
- Known, accepted: IFN_I vs REF deutan 7.4 (floor band: legal with labels;
  every control / interferon pair is labelled on its axis); STATE vs the greys
  collapses under CVD (teal is the one hue family left; states are read by
  lightness, always labelled, and never share a panel with REF).
"""
import math

import numpy as np

SURF, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"
STRIPE = "#f4f3f0"            # alternate-column band
REF = "#928e87"
BACKGROUND = "#cccac5"
ANTXR2 = "#6022ad"
IFN_I = "#e76f51"
IFN_II = "#537de2"
IFN_III = "#d6ae2b"
STATE = {"normal": "#82b8ad", "cd_uninflamed": "#4f9a8f", "cd_inflamed": "#1f665d"}
HFS = INK
WASH = 0.32                   # box fill alpha: a pastel tint of the mark colour
SCHEMATIC_FILL, SCHEMATIC_EDGE = "#f0efec", "#b9b7b2"   # drawn tissue, dishes (3a)


def _lin(c):
    return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4


def oklch(hx):
    """OKLCH (L, C, h in degrees) of a hex colour."""
    r, g, b = (_lin(int(hx[i:i + 2], 16) / 255) for i in (1, 3, 5))
    l_, m_, s_ = (np.cbrt(0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b),
                  np.cbrt(0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b),
                  np.cbrt(0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b))
    L = 0.2104542553 * l_ + 0.7936177850 * m_ - 0.0040720468 * s_
    a = 1.9779984951 * l_ - 2.4285922050 * m_ + 0.4505937099 * s_
    bb = 0.0259040371 * l_ + 0.7827717662 * m_ - 0.8086757660 * s_
    return L, math.hypot(a, bb), math.degrees(math.atan2(bb, a)) % 360


def from_oklch(L, C, h):
    """Hex for an OKLCH colour; chroma is reduced until the colour is in gamut."""
    for c in np.linspace(C, 0, 41):
        a, b = c * math.cos(math.radians(h)), c * math.sin(math.radians(h))
        l_, m_, s_ = (L + 0.3963377774 * a + 0.2158037573 * b, L - 0.1055613458 * a - 0.0638541728 * b,
                      L - 0.0894841775 * a - 1.2914855480 * b)
        l3, m3, s3 = l_ ** 3, m_ ** 3, s_ ** 3
        rgb = [4.0767416621 * l3 - 3.3077115913 * m3 + 0.2309699292 * s3,
               -1.2684380046 * l3 + 2.6097574011 * m3 - 0.3413193965 * s3,
               -0.0041960863 * l3 - 0.7034186147 * m3 + 1.7076147010 * s3]
        if min(rgb) >= -1e-6 and max(rgb) <= 1 + 1e-6:
            enc = [12.92 * x if x <= 0.0031308 else 1.055 * max(x, 0) ** (1 / 2.4) - 0.055 for x in rgb]
            return "#" + "".join(f"{int(round(min(max(x, 0), 1) * 255)):02x}" for x in enc)
    raise ValueError((L, C, h))


def ramp(hx, lightness=(0.78, 0.68, 0.58, 0.48, 0.38, 0.29)):
    """One-hue sequential ramp through a role colour: its hue held fixed,
    lightness stepped light -> dark, chroma at most the colour's own (so the
    light end stays a tint and the dark end does not over-saturate)."""
    _, C, h = oklch(hx)
    return [from_oklch(L, C * min(1.0, 0.35 + 1.1 * (1 - abs(L - 0.5) / 0.5)), h) for L in lightness]


SEQ_ANTXR2 = ramp(ANTXR2)      # discrete dots (1a): light end kept >= 2:1 so every dot shows
SEQ_IFN = ramp(IFN_I, lightness=(0.92, 0.84, 0.74, 0.64, 0.54, 0.44))   # continuous strip (2a): light end recedes


if __name__ == "__main__":
    for k in ("ANTXR2", "IFN_I", "IFN_II", "IFN_III", "REF", "BACKGROUND"):
        L, C, h = oklch(globals()[k])
        print(f"{k:<11} {globals()[k]}  L {L:.2f} C {C:.3f} h {h:.0f}")
    print("SEQ_ANTXR2", ",".join(SEQ_ANTXR2))
    print("SEQ_IFN   ", ",".join(SEQ_IFN))
