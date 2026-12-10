"""Write public/logo.svg and the favicons: favicon.svg, favicon.ico (16, 32 and
48 px) and apple-touch-icon.png.

The wordmark is "Fusion" in Gill Sans MT Bold, the face of the PathSim logos,
drawn as outlines so the file needs no font. The atom follows the geometry of
the PathSim-Fusion logo. Needs fontTools and the font file, which ships with
Microsoft Office, and Pillow for the PNG and ICO favicons:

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
# ---- favicon -----------------------------------------------------------------
# The atom alone, simplified so it reads at 16 px: the three orbits with heavy
# strokes and two solid nuclei off centre, the fusing pair of the logo (its
# hollow circles vanish at that size). Mid grey and blue read on light and dark browser tabs; the SVG
# also switches to the dark-mode tokens when the system is dark.
FAV_ORBIT = {"rx": 28.5, "ry": 10.5, "sw": 6.0, "angles": (10, 70, 130)}
FAV_NUCLEI = ((36.5, 34.5, 8.5), (24.5, 25.5, 6.0))  # (cx, cy, r)


def favicon_svg():
    o = FAV_ORBIT
    e = "".join(
        f'<ellipse cx="32" cy="32" rx="{o["rx"]:g}" ry="{o["ry"]:g}" transform="rotate({a} 32 32)"/>'
        for a in o["angles"]
    )
    nuclei = "".join(
        f'<circle cx="{x:g}" cy="{y:g}" r="{r:g}"/>' for x, y, r in FAV_NUCLEI
    )
    style = (
        f".o{{fill:none;stroke:{GREY};stroke-width:{o['sw']:g}}}.n{{fill:{BLUE}}}"
        "@media (prefers-color-scheme:dark){.o{stroke:#a6a6b6}.n{fill:#56b4e9}}"
    )
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 64 64"><style>{style}</style>'
        f'<g class="o">{e}</g><g class="n">{nuclei}</g></svg>\n'
    )


def favicon_png(size, background=None, inset=0.0):
    """The favicon drawn with Pillow at 8x and scaled down, so no SVG renderer is needed."""
    import math

    from PIL import Image, ImageDraw

    ss = 8
    n = size * ss
    img = Image.new("RGBA", (n, n), background or (0, 0, 0, 0))
    draw = ImageDraw.Draw(img)
    unit = n * (1 - 2 * inset) / 64
    off = n * inset
    o = FAV_ORBIT
    for a in o["angles"]:
        t = math.radians(a)
        pts = []
        for i in range(361):
            p = math.radians(i)
            x, y = o["rx"] * math.cos(p), o["ry"] * math.sin(p)
            pts.append(
                (
                    off + (32 + x * math.cos(t) - y * math.sin(t)) * unit,
                    off + (32 + x * math.sin(t) + y * math.cos(t)) * unit,
                )
            )
        draw.line(pts, fill=GREY, width=round(o["sw"] * unit), joint="curve")
    for x, y, r in FAV_NUCLEI:
        x, y, r = off + x * unit, off + y * unit, r * unit
        draw.ellipse((x - r, y - r, x + r, y + r), fill=BLUE)
    return img.resize((size, size), Image.LANCZOS)


def write_favicons(out):
    Path(out, "favicon.svg").write_text(favicon_svg())
    favicon_png(48).save(Path(out, "favicon.ico"), sizes=[(16, 16), (32, 32), (48, 48)])
    # iOS puts the touch icon on its own tile, so it gets an opaque background
    favicon_png(180, background="#ffffff", inset=0.1).save(
        Path(out, "apple-touch-icon.png")
    )


write_favicons(out)
