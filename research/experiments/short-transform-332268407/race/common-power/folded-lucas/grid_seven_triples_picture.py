"""Show the two maximal prime runs and their neighboring blocked positions."""
from base64 import b64decode
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle
import numpy as np

from grid_proth_patterns import BG, DARK, GREEN, GRID, MUTED, TEAL, WHITE
from grid_seven_pixels import EXPECTED
from grid_seven_triples import holdout, visible

OUTPUT = GRID.with_name("Three prime pairs in a row.png")


def draw(fonts):
    panels = [visible(e) for e in (23, 27)]
    assert panels[0][0].keys() & panels[1][0].keys() == {205}
    cases, hits, prediction = holdout()
    fig = plt.figure(figsize=(16, 10), facecolor=BG)

    def text(x, y, word, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, word, ha=align, va="center", fontsize=size,
                 color=color, fontproperties=fonts[int(bold)])

    def box(x, y, width, height, color, edge="none", stroke=0):
        fig.add_artist(Rectangle((x, y), width, height, facecolor=color,
                                 edgecolor=edge, linewidth=stroke, transform=fig.transFigure))

    text(.046, .937, "Three prime pairs in a row", 29, WHITE, True)
    text(.046, .882, "Each row shows 2ᵉ − 7x² from Prime Grid. The upper row uses x = 3 + 6i. The lower row uses twice that x plus 615.", 14, MUTED)
    blocked = "#684da4"
    for x, color, description in ((.046, GREEN, "Both prime"), (.22, TEAL, "One prime"),
                                  (.39, blocked, "Divisible by 5"), (.58, DARK, "Other composite")):
        box(x, .805, .014, .0224, color)
        text(x+.021, .816, description, 12.3)
    for e, top, panel in zip((23, 27), (.739, .492), panels, strict=True):
        _, start, n, m, p, q = panel
        text(.046, top, f"i = {start} to {start+2}", 15, WHITE, True)
        text(.211, top, f"{int((p & q).sum())} prime pairs across {len(p)} positions", 12.6, MUTED)
        text(.663, top, "Prime pairs", 14.4, WHITE, True)
        for k in range(3):
            y = top-.057-.045*k
            text(.663, y, str(start+k), 11.5, MUTED)
            text(.797, y, f"{n[start+k]:,}", 13.1, GREEN, True, "right")
            text(.947, y, f"{m[start+k]:,}", 13.1, GREEN, True, "right")
        x0, step = .130, .0232
        for offset, i in enumerate(range(start-9, start+12)):
            left = x0+step*offset
            both = p[i] and q[i]
            assert (n[i] % 5 == 0) == (m[i] % 5 == 0)
            for row, flag in enumerate((p[i], q[i])):
                color = DARK
                if n[i] % 5 == 0:
                    color = blocked
                if flag:
                    color = GREEN if both else TEAL
                box(left, top-.090-.038*row, step-.0021, .0335, color)
            if offset in (0, 4, 9, 11, 16, 20):
                text(left+.0104, top-.155, str(i), 10.5, GREEN if both else MUTED, align="center")
        for k in (0, 1):
            text(.046, top-.073-.038*k, f"e = {e+2*k}", 12.3, MUTED, True)
        box(x0+step*9-.002, top-.133, step*3+.002, .082, "none", GREEN, 1.3)
    box(.046, .290, .904, .002, DARK)
    text(.046, .235, f"{cases:,} fresh positions", 17, WHITE, True)
    text(.046, .179, f"The same offset gave {hits[0]:,} prime pairs and {hits[1]} triples.", 13.1)
    text(.046, .133, "After filtering small factors, 15 similar offsets predicted", 13.1, MUTED)
    text(.046, .087, f"about {prediction:,.0f} pairs for this sample.", 13.1, MUTED)
    text(.523, .235, "At the two prize-size exponents", 17, WHITE, True)
    survivors = sum(row[0][2] for row in EXPECTED)
    text(.523, .179, f"Small factors ruled out {541_115_017-survivors:,} candidates.", 13.1)
    text(.523, .133, f"{survivors:,} passed trial division through 1,048,575.", 13.1, MUTED)
    text(.523, .087, "Their primality is still unknown.", 13.1, MUTED)
    fig.savefig(OUTPUT, facecolor=BG, dpi=240)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    with TemporaryDirectory() as folder:
        fonts = []
        for weight in (400, 600):
            path = Path(folder) / f"Inter-{weight}.ttf"
            pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
            path.write_bytes(b64decode(re.search(pattern, source).group(1)))
            fonts.append(FontProperties(fname=path))
        draw(fonts)
