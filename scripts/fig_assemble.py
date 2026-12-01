"""Stack panel files into a figure, with panel letters (Figures 2-4; Figure 1 keeps
fig1_assemble.py, whose panels draw their own letters).

Three-figure plan (user 2026-11-30; the four-figure trial's epithelium figure is split):
  fig2  what ANTXR2 co-varies with: a screen + UMAP, b IBDverse x GCA scatter | c gene-gene
        heatmap (b and c swapped, user 2026-11-30: global before specific), d gut epithelial
        IFN coupling per donor by state | e airway HTEC by stimulus
  fig3  what raises its level (means): a study design (fig3a_setup.py; user 2026-12-01), b per
        donor by state | c same patient (in vivo), d by cell type then interferon, two rows:
        cultured cells (full width) and blood cells (fig3_blood, no letter; user 2026-12-01)
        | e human-only (fig3_stim.py)
  Extended Data: fibroblast IFN in every state (fig2c_fib_ifn), skin scatter, type I vs gamma
        (fig3_typeI), matched-gene count sensitivity

Same method as fig1_assemble.py: the SVG master nests each panel's SVG at a y
offset with ids prefixed (text stays editable) and adds the letters as SVG text;
the PNG preview is stacked with PIL at a common pixel width, letters drawn on.
Every row must have the same width (7.0 in).

    python scripts/fig_assemble.py fig2 -> /data/antxr2/fig2/panels/fig2.{svg,png}
"""
import re
import sys
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

FIGS = {   # rows of panels; a row may hold several panels side by side (widths sum to 7.0 in)
    "fig2": (Path("/data/antxr2/fig2/panels"),
             [[("a", "fig2a_screen")], [("b", "fig2_fib_scatter_gca"), ("c", "fig2c_heatmap")],
              [("d", "fig2d_coupling"), ("e", "fig2e_htec")]]),
    "fig3": (Path("/data/antxr2/fig2/panels"),
             [[("a", "fig3a_setup")],
              [("b", "fig3_mean_by_state"), ("c", "fig3_paired")],
              [("d", "fig3_byifn")],
              [("", "fig3_blood"), ("e", "fig3_species")]]),
}
SURF = (252, 252, 251)
LETTER_PT = 10
FONT = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"


def unit(v):
    return float(re.sub(r"[a-z]+$", "", v))


def svg_parts(pan, name, i):
    head = re.compile(r"<svg[^>]*>", re.S)
    s = (pan / f"{name}.svg").read_text()
    s = s[s.index("<svg"):]
    tag = head.search(s).group(0)
    w = unit(re.search(r'width="([^"]+)"', tag).group(1))
    h = unit(re.search(r'height="([^"]+)"', tag).group(1))
    for k in sorted(set(re.findall(r'id="([^"]+)"', s)), key=len, reverse=True):
        s = (s.replace(f'id="{k}"', f'id="p{i}_{k}"').replace(f"url(#{k})", f"url(#p{i}_{k})")
              .replace(f'xlink:href="#{k}"', f'xlink:href="#p{i}_{k}"'))
    return s, tag, w, h


def svg_master(pan, rows, out):
    head = re.compile(r"<svg[^>]*>", re.S)
    placed, width, y, i = [], None, 0.0, 0
    for row in rows:
        x, hmax = 0.0, 0.0
        for letter, name in row:
            s, _, w, h = svg_parts(pan, name, i)
            placed.append((letter, s, x, y))
            x, hmax, i = x + w, max(hmax, h), i + 1
        width = width or x
        if abs(x - width) > 0.5:
            raise SystemExit(f"row {[n for _, n in row]}: width {x} != {width}")
        y += hmax
    o = ['<?xml version="1.0" encoding="utf-8" standalone="no"?>',
         f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
         f'width="{width}pt" height="{y:.2f}pt" viewBox="0 0 {width} {y:.2f}" version="1.1">',
         f'<rect width="{width}" height="{y:.2f}" fill="#fcfcfb"/>']
    for letter, s, x0, y0 in placed:
        tag = head.search(s).group(0)
        o.append(s.replace(tag, tag[:-1] + f' x="{x0:.2f}" y="{y0:.2f}">', 1))
        if letter:    # a panel's continuation row carries no letter
            o.append(f'<text x="{x0 + 3:.2f}" y="{y0 + LETTER_PT + 1:.2f}" font-family="DejaVu Sans" '
                     f'font-weight="bold" font-size="{LETTER_PT}" fill="#0b0b0b">{letter}</text>')
    o.append("</svg>")
    out.with_suffix(".svg").write_text("\n".join(o))
    return width, y


def png_preview(pan, rows, out, width_pt):
    ims = [[Image.open(pan / f"{n}.png").convert("RGB") for _, n in row] for row in rows]
    W = max(sum(im.width for im in r) for r in ims)
    px_per_pt = W / width_pt
    H = sum(max(im.height for im in r) for r in ims)
    canvas = Image.new("RGB", (W, H), SURF)
    draw = ImageDraw.Draw(canvas)
    font = ImageFont.truetype(FONT, round(LETTER_PT * px_per_pt))
    y = 0
    for row, r in zip(rows, ims):
        x = 0
        for (letter, _), im in zip(row, r):
            canvas.paste(im, (x, y))
            draw.text((x + round(3 * px_per_pt), y + round(1 * px_per_pt)), letter, fill=(11, 11, 11), font=font)
            x += im.width
        y += max(im.height for im in r)
    canvas.save(out.with_suffix(".png"))
    return canvas.size


def main(name):
    pan, rows = FIGS[name]
    out = pan / name
    w, h = svg_master(pan, rows, out)
    pw, ph = png_preview(pan, rows, out, w)
    print(f"{name}: " + " | ".join(", ".join(f"{l}={n}" for l, n in row) for row in rows))
    print(f"svg {w / 72:.2f} x {h / 72:.2f} in; png {pw} x {ph} px -> {out}.svg / {out}.png")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "fig2")
