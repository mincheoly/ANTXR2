"""Stack the Figure 1 panels into one figure (user 2026-11-23).

Rows, top to bottom: 1a (body + Tabula Sapiens dot plot), 1b (fibroblast
collagen / ANTXR2 by organ). The old 1c-d row (`fig1cd`) was folded into
other figures (UMAP -> 2a, ileal crypt-to-surface level -> 3b); add it back
with FIG1_ROWS=fig1a_dots,fig1b_collagen,fig1cd.

The master is SVG: each panel's SVG is nested inside one outer <svg> at a y
offset, with its ids prefixed so clip paths from different panels cannot
collide. Text stays editable. The PNG is a preview, stacked with PIL at a
common pixel width.
    -> /data/antxr2/fig1/panels/fig1.{svg,png}
"""
import re
from pathlib import Path

from PIL import Image

import os
PAN = Path(os.environ.get("FIG1_PANELS", "/data/antxr2/fig1/panels"))
ROWS = os.environ.get("FIG1_ROWS", "fig1a_dots,fig1b_collagen").split(",")
OUT = PAN / os.environ.get("FIG1_OUT", "fig1")
SURF = (252, 252, 251)


def unit(v):
    return float(re.sub(r"[a-z]+$", "", v))


def svg_master():
    head = re.compile(r"<svg[^>]*>", re.S)
    bodies, heights, width = [], [], None
    for i, name in enumerate(ROWS):
        s = (PAN / f"{name}.svg").read_text()
        s = s[s.index("<svg"):]                      # drop xml decl + doctype
        tag = head.search(s).group(0)
        w = unit(re.search(r'width="([^"]+)"', tag).group(1))
        h = unit(re.search(r'height="([^"]+)"', tag).group(1))
        width = width or w
        if abs(w - width) > 0.5:
            raise SystemExit(f"{name}: width {w} != {width}")
        # prefix every id so nested panels cannot share clip-path / def names
        ids = set(re.findall(r'id="([^"]+)"', s))
        for k in sorted(ids, key=len, reverse=True):
            s = (s.replace(f'id="{k}"', f'id="p{i}_{k}"')
                  .replace(f"url(#{k})", f"url(#p{i}_{k})")
                  .replace(f'xlink:href="#{k}"', f'xlink:href="#p{i}_{k}"'))
        bodies.append(s)
        heights.append(h)
    total = sum(heights)
    out = ['<?xml version="1.0" encoding="utf-8" standalone="no"?>',
           f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
           f'width="{width}pt" height="{total:.2f}pt" viewBox="0 0 {width} {total:.2f}" version="1.1">',
           f'<rect width="{width}" height="{total:.2f}" fill="#fcfcfb"/>']
    y = 0.0
    for s, h in zip(bodies, heights):
        tag = head.search(s).group(0)
        out.append(s.replace(tag, tag[:-1] + f' x="0" y="{y:.2f}">', 1))
        y += h
    out.append("</svg>")
    OUT.with_suffix(".svg").write_text("\n".join(out))
    return width, total


def png_preview(width_pt, total_pt):
    ims = [Image.open(PAN / f"{n}.png").convert("RGB") for n in ROWS]
    W = max(im.width for im in ims)
    ims = [im if im.width == W else im.resize((W, round(im.height * W / im.width)), Image.LANCZOS)
           for im in ims]
    H = sum(im.height for im in ims)
    canvas = Image.new("RGB", (W, H), SURF)
    y = 0
    for im in ims:
        canvas.paste(im, (0, y))
        y += im.height
    canvas.save(OUT.with_suffix(".png"))
    return W, H


if __name__ == "__main__":
    w, h = svg_master()
    pw, ph = png_preview(w, h)
    print(f"rows: {', '.join(ROWS)}")
    print(f"svg  {w / 72:.2f} x {h / 72:.2f} in   ({w:.0f} x {h:.0f} pt)")
    print(f"png  {pw} x {ph} px")
    print(f"-> {OUT}.svg / {OUT}.png")
