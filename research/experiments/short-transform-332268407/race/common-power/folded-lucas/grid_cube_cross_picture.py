"""Magnify a diagonal of paired Prime Grid values and its two full-size exclusions."""
from base64 import b64decode
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle
import numpy as np

from grid_cube_cross import LAST, RECORDS, scan
from grid_proth_patterns import BG, GREEN, GRID, MUTED, PURPLE, TEAL, WHITE

OUTPUT = GRID.with_name("Every fourth diagonal in Prime Grid.png")
EMPTY, DARK = "#0c1a2c", "#385069"


def draw(folder):
    y, z, col, row, cp, rp = scan(29)
    inside = (row <= LAST) & (col <= LAST)
    xbin, ybin = (z-1)//4 % 64, (y-1)//4 % 64
    index = ybin*64+xbin
    rank = 1+cp.astype(int)+rp.astype(int)
    cells = np.zeros(64*64, np.uint8)
    np.maximum.at(cells, index[inside], rank[inside])
    cells = cells.reshape(64, 64)
    assert np.bincount(cells.ravel()).tolist() == [3073, 115, 735, 173]
    assert np.all((xbin-ybin) % 4 == 1)
    x, y0 = 33, 36
    focus = np.flatnonzero(inside & (xbin == x) & (ybin == y0))
    match, = focus[rank[focus] == 3]
    q = int(col[match])
    records = np.loadtxt(RECORDS, dtype=np.int64)
    labels = records[(records[:, 1] == q) & (records[:, 5] == 0), 0]
    assert len(focus) == 5 and len(labels) == 2 and labels[1]-labels[0] == 2*q
    assert q == 58_005_223 and int(row[match]) == 515_468_189

    source = GRID.with_name("Explore Prime Grid.html").read_text()
    fonts = []
    for weight in (400, 600):
        path = Path(folder) / f"Inter-{weight}.ttf"
        pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
        path.write_bytes(b64decode(re.search(pattern, source).group(1)))
        fonts.append(FontProperties(fname=path))

    fig = plt.figure(figsize=(16, 10.5), facecolor=BG)

    def label(x, y, message, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, message, ha=align, va="center", color=color,
                 fontsize=size, fontproperties=fonts[int(bold)])

    def box(x, y, w, h, color):
        fig.add_artist(Rectangle((x, y), w, h, color=color, lw=0, transform=fig.transFigure))

    label(.045, .943, "Only every fourth diagonal contains pairs", 27, bold=True)
    label(.045, .889, "At exponent 29, both numbers are prime in 188 of 8,060 pairs. The grid groups pairs by their row and column remainders modulo 64.", 13.6, MUTED)
    left = .060
    width = .441
    ax = fig.add_axes([left, .161, width, width*16/10.5])
    ax.imshow(cells, cmap=ListedColormap([EMPTY, DARK, TEAL, GREEN]), vmin=0, vmax=3, interpolation="nearest")
    for spine in ax.spines.values():
        spine.set_visible(False)
    ticks = [0, 8, 16, 24, 32, 40, 48, 56, 63]
    ax.set_xticks(ticks, list(map(str, ticks)), fontproperties=fonts[0], fontsize=10.5, color=MUTED)
    ax.set_yticks(ticks, list(map(str, ticks)), fontproperties=fonts[0], fontsize=10.5, color=MUTED)
    ax.set_xticks(np.arange(-.5, 64), minor=True)
    ax.set_yticks(np.arange(-.5, 64), minor=True)
    ax.tick_params(which="both", length=0, pad=7)
    ax.grid(which="minor", color=BG, linewidth=.65)
    ax.add_patch(Rectangle((x-.5, -.5), 1, 64, facecolor=PURPLE, alpha=.2, zorder=3))
    ax.add_patch(Rectangle((-.5, y0-.5), 64, 1, facecolor=PURPLE, alpha=.2, zorder=3))
    ax.add_patch(Rectangle((x-.63, y0-.63), 1.26, 1.26, facecolor=GREEN,
                           edgecolor=WHITE, linewidth=1.6, zorder=5))
    label(.061, .080, "Best pair in each cell", 11, MUTED, True)
    for pos, color, name in ((.202, GREEN, "Both prime"), (.302, TEAL, "One prime"), (.402, DARK, "Neither")):
        box(pos, .071, .012, .018, color)
        label(pos+.017, .080, name, 11.5)

    label(.554, .811, "Column 33, row 36", 20, bold=True)
    label(.554, .764, "Five pairs fall under the crosshairs.", 13.4, MUTED)
    for pos, name in ((.692, "Column value"), (.854, "Row value")):
        label(pos, .692, name, 11.5, MUTED, True, "right")
    label(.874, .692, "Primes", 11.5, MUTED, True)
    for j, i in enumerate(focus):
        h = .64-.052*j
        if i == match:
            box(.551, h-.023, .406, .046, "#1c322c")
        for pos, n, prime in ((.692, col[i], cp[i]), (.854, row[i], rp[i])):
            color = GREEN if i == match else TEAL if prime else WHITE
            label(pos, h, f"{n:,}", 14.4, color, prime, "right")
        label(.894, h, str(rank[i]-1), 14.4, GREEN if i == match else MUTED, True, "center")
    box(.554, .377, .398, .0018, DARK)
    label(.554, .323, "One factor rules out two candidates", 17.6, WHITE, True)
    label(.554, .269, "58,005,223 divides the prize-size numbers at labels", 12.8, MUTED)
    label(.554, .223, f"{labels[0]:,}   and   {labels[1]:,}".replace("-", "−"), 18.6, GREEN, True)
    label(.554, .175, "The labels are exactly twice the factor apart.", 12.8, MUTED)
    label(.554, .098, "Across exponents 25, 27 and 29, the column primes", 12.4)
    label(.554, .064, "eliminated 851 additional candidates.", 12.4)
    fig.savefig(OUTPUT, facecolor=BG, dpi=240)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        draw(folder)
