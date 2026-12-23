"""Draw the measured two-band alignment using Prime Grid colors and fonts."""
from base64 import b64decode
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle
import numpy as np

from grid_proth_patterns import BG, DARK, GREEN, GRID, MUTED, PURPLE, TEAL, WHITE
from grid_strip_alignment import EXPONENTS, columns, curves, learn, validate

OUTPUT = GRID.with_name("Aligned gaps in Prime Grid.png")
PERIOD = 47


def draw(samples, blocked, folder):
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    fonts = []
    for weight in (400, 600):
        path = Path(folder) / f"Inter-{weight}.ttf"
        pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
        path.write_bytes(b64decode(re.search(pattern, source).group(1)))
        fonts.append(FontProperties(fname=path))
    figure = plt.figure(figsize=(16, 12), facecolor=BG)

    def label(x, y, text, size=13, color=WHITE, bold=False, align="left"):
        figure.text(x, y, text, ha=align, va="center", color=color,
                    fontsize=size, fontproperties=fonts[int(bold)])

    def box(x, y, width, height, color):
        figure.add_artist(Rectangle((x, y), width, height, color=color, lw=0,
                                    transform=figure.transFigure, zorder=0))

    def matrix(bottom, height, data, cmap, high, highlight=False):
        rows = len(data)
        ax = figure.add_axes([.106, bottom, .793, height], facecolor=BG)
        ax.imshow(data, cmap=cmap, vmin=0, vmax=high, interpolation="nearest", aspect="auto")
        ax.set_xticks(np.arange(-.5, PERIOD), minor=True)
        ax.set_yticks(np.arange(-.5, rows), minor=True)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.tick_params(which="both", length=0)
        ax.grid(which="minor", color=BG, linewidth=1.55)
        for spine in ax.spines.values():
            spine.set_visible(False)
        if highlight:
            for gap in pair:
                ax.add_patch(Rectangle((gap-.5, -.5), 1, rows, lw=1.25,
                                       edgecolor=WHITE, fill=False, clip_on=False, zorder=5))
        return ax

    label(.048, .949, "Two empty columns line up across four prime grids", 27, bold=True)
    label(.048, .902, "For each power of two, subtract odd squares z² and count prime pixels by the remainder of z when divided by 47.", 14, MUTED)
    pair = learn(samples, PERIOD)
    assert pair.tolist() == [7, 40]
    heat = LinearSegmentedColormap.from_list("rates", ["#14293e", "#1a636f", TEAL])
    heat.set_under(PURPLE)
    for phase, (heading, top) in enumerate((
        ("Before alignment", .839),
        ("After dividing z by the matching power of two modulo 47", .621)
    )):
        label(.048, top, heading, 16, bold=True)
        label(.954, top, "Empty columns", 11.5, PURPLE, True, "right")
        rates = []
        for i, e in enumerate(EXPONENTS):
            z, prime = samples[e]
            x = columns(e, z, PERIOD) if phase else z % PERIOD
            hits = np.bincount(x[prime], minlength=PERIOD)
            ratios = np.where(hits, hits / np.bincount(x, minlength=PERIOD), -1)
            rates.append(ratios)
            gaps = np.flatnonzero(hits == 0)
            y = top-.045-i*.029
            label(.048, y, ("2²³", "2²⁵", "2²⁷", "2²⁹")[i], 14, GREEN if i == 3 else WHITE, True)
            label(.952, y, "  ·  ".join(map(str, gaps)), 12, PURPLE, True, "right")
        matrix(top-.1465, .116, rates, heat, .42, bool(phase))
        ticks = (0, 5, 10, 15, 20, 25, 30, 35, 40, 46) if not phase else (0, 7, 10, 15, 20, 25, 30, 35, 40, 46)
        for j in ticks:
            mark = phase and j in pair
            label(.106+.793*(j+.5)/PERIOD, top-.161, str(j), 10.6,
                  WHITE if mark else MUTED, bool(mark), "center")
    label(.048, .420, "Brighter teal means a higher prime fraction. Purple marks columns with zero primes. The fourth row tests the first three.", 12.6, MUTED)
    box(.048, .391, .906, .0015, DARK)
    label(.048, .353, "Test grid   ·   2²⁹ − z²", 17.6, bold=True)
    for x, text, color in ((.343, "Prime", GREEN), (.457, "Divisible by 47", PURPLE),
                           (.636, "Other factor ≤ 251", "#4676a0"), (.821, "Other composite", DARK)):
        box(x, .345, .011, .015, color)
        label(x+.016, .352, text, 11.8)

    z, prime = samples[29]
    x = columns(29, z, PERIOD)
    codes = np.select([prime, np.isin(x, pair), blocked], [3, 2, 1], default=0)
    small = np.stack([codes[x == j][:8] for j in range(PERIOD)], axis=1)
    assert np.all(small[:, pair] == 2)
    matrix(.161, .162, small, ListedColormap([DARK, "#4676a0", PURPLE, GREEN]), 3, True)
    label(.048, .127, "The first eight visible values in each aligned column, ordered by z. All 52 prime widths from 5 through 251 were tested.", 12.7, MUTED)
    label(.048, .069, f"Across {len(z):,} positions, the rule removed {blocked.sum():,} composites and kept all {prime.sum():,} primes.", 18, WHITE, True)
    figure.savefig(OUTPUT, facecolor=BG, dpi=200)
    plt.close(figure)
    print(OUTPUT)


if __name__ == "__main__":
    data = curves()
    with TemporaryDirectory() as temporary:
        draw(data, validate(data), temporary)
