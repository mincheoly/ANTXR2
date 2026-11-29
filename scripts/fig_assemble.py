"""Stack panel files into a figure, with panel letters (Figures 2-4; Figure 1 keeps
fig1_assemble.py, whose panels draw their own letters).

Four-figure layout (user 2026-11-29, "for now"):
  fig2  fibroblasts:  a screen + UMAP, b cross-dataset scatter, c IFN in every state
  fig3  epithelium:   added when its rows are drawn
  fig4  stimulation:  added when its rows are drawn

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

FIGS = {
    "fig2": (Path("/data/antxr2/fig2/panels"),
             [("a", "fig2a_screen"), ("b", "fig2_fib_scatter_nontf"), ("c", "fig2c_fib_ifn")]),
}
SURF = (252, 252, 251)
LETTER_PT = 10
FONT = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"


def unit(v):
    return float(re.sub(r"[a-z]+$", "", v))


def svg_master(pan, rows, out):
    head = re.compile(r"<svg[^>]*>", re.S)
    bodies, heights, width = [], [], None
    for i, (_, name) in enumerate(rows):
        s = (pan / f"{name}.svg").read_text()
        s = s[s.index("<svg"):]
        tag = head.search(s).group(0)
        w = unit(re.search(r'width="([^"]+)"', tag).group(1))
        h = unit(re.search(r'height="([^"]+)"', tag).group(1))
        width = width or w
        if abs(w - width) > 0.5:
            raise SystemExit(f"{name}: width {w} != {width}")
        ids = set(re.findall(r'id="([^"]+)"', s))
        for k in sorted(ids, key=len, reverse=True):
            s = (s.replace(f'id="{k}"', f'id="p{i}_{k}"').replace(f"url(#{k})", f"url(#p{i}_{k})")
                  .replace(f'xlink:href="#{k}"', f'xlink:href="#p{i}_{k}"'))
        bodies.append(s)
        heights.append(h)
    total = sum(heights)
    o = ['<?xml version="1.0" encoding="utf-8" standalone="no"?>',
         f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
         f'width="{width}pt" height="{total:.2f}pt" viewBox="0 0 {width} {total:.2f}" version="1.1">',
         f'<rect width="{width}" height="{total:.2f}" fill="#fcfcfb"/>']
    y = 0.0
    for (letter, _), s, h in zip(rows, bodies, heights):
        tag = head.search(s).group(0)
        o.append(s.replace(tag, tag[:-1] + f' x="0" y="{y:.2f}">', 1))
        o.append(f'<text x="3" y="{y + LETTER_PT + 1:.2f}" font-family="DejaVu Sans" font-weight="bold" '
                 f'font-size="{LETTER_PT}" fill="#0b0b0b">{letter}</text>')
        y += h
    o.append("</svg>")
    out.with_suffix(".svg").write_text("\n".join(o))
    return width, total


def png_preview(pan, rows, out, width_pt):
    ims = [Image.open(pan / f"{n}.png").convert("RGB") for _, n in rows]
    W = max(im.width for im in ims)
    ims = [im if im.width == W else im.resize((W, round(im.height * W / im.width)), Image.LANCZOS) for im in ims]
    canvas = Image.new("RGB", (W, sum(im.height for im in ims)), SURF)
    draw = ImageDraw.Draw(canvas)
    px_per_pt = W / width_pt
    font = ImageFont.truetype(FONT, round(LETTER_PT * px_per_pt))
    y = 0
    for (letter, _), im in zip(rows, ims):
        canvas.paste(im, (0, y))
        draw.text((round(3 * px_per_pt), y + round(1 * px_per_pt)), letter, fill=(11, 11, 11), font=font)
        y += im.height
    canvas.save(out.with_suffix(".png"))
    return canvas.size


def main(name):
    pan, rows = FIGS[name]
    out = pan / name
    w, h = svg_master(pan, rows, out)
    pw, ph = png_preview(pan, rows, out, w)
    print(f"{name}: rows {', '.join(f'{l}={n}' for l, n in rows)}")
    print(f"svg {w / 72:.2f} x {h / 72:.2f} in; png {pw} x {ph} px -> {out}.svg / {out}.png")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "fig2")
