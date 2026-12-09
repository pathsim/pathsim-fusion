"""Write public/logo.svg and public/favicon.svg.

The wordmark is "Fusion" in Gill Sans MT Bold, the face of the PathSim logos,
drawn as outlines so the file needs no font. The atom follows the geometry of
the PathSim-Fusion logo. Needs fontTools and the font file, which ships with
Microsoft Office:

    python docs/site/scripts/logo.py docs/site/public [path/to/GILB____.TTF]
"""

import sys
from pathlib import Path

from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen
from fontTools.ttLib import TTFont

out = sys.argv[1]
f = TTFont(sys.argv[2] if len(sys.argv) > 2 else "/mnt/c/Windows/Fonts/GILB____.TTF")
gs = f.getGlyphSet()
cmap = f.getBestCmap()
print("upm", f["head"].unitsPerEm)
# bounds of F to calibrate
from fontTools.pens.boundsPen import BoundsPen

bp = BoundsPen(gs)
gs[cmap[ord("F")]].draw(bp)
print("F bounds", bp.bounds)
capu = bp.bounds[3]
scale = 113 / capu
x = 108 - bp.bounds[0] * scale
base = 345
d = []
for ch in "Fusion":
    g = cmap[ord(ch)]
    pen = SVGPathPen(gs, ntos=lambda v: f"{v:.1f}".rstrip("0").rstrip("."))
    gs[g].draw(TransformPen(pen, (scale, 0, 0, -scale, x, base)))
    d.append(pen.getCommands())
    x += f["hmtx"][g][0] * scale
print("text end x", x)
BLUE, GREY = "#0070c0", "#808090"
cx, cy = 795, 205


def atom(cx, cy, k=1.0, sw=13, n=1.0):
    e = "".join(
        f'<ellipse cx="{cx}" cy="{cy}" rx="{205 * k:g}" ry="{80 * k:g}" transform="rotate({a} {cx} {cy})"/>'
        for a in (10, 70, 130)
    )
    s = f'<g fill="none" stroke="{GREY}" stroke-width="{sw * k:g}">{e}</g>'
    k = k * n
    s += f'<g fill="none" stroke="{BLUE}" stroke-width="{9 * k:g}"><circle cx="{cx - 11 * k:g}" cy="{cy - 33 * k:g}" r="{17 * k:g}"/><circle cx="{cx - 33 * k:g}" cy="{cy + 19 * k:g}" r="{17 * k:g}"/></g>'
    s += f'<circle cx="{cx + 29 * k:g}" cy="{cy + 9 * k:g}" r="{25 * k:g}" fill="{BLUE}"/>'
    return s


logo = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="90 0 920 420" role="img" aria-label="PathSim-Fusion"><path fill="{BLUE}" d="{" ".join(d)}"/>{atom(cx, cy)}</svg>\n'
Path(out, "logo.svg").write_text(logo)
# favicon: the atom alone, heavier strokes so it reads at 16 px
k = 0.145
fav = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 64 64">{atom(32, 32, k, sw=22, n=1.7)}</svg>\n'
Path(out, "favicon.svg").write_text(fav)
