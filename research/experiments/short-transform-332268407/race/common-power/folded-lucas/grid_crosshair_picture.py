"""Plot the two verified Prime Grid crosses and the spacing scan."""
from base64 import b64decode
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle
import numpy as np

from grid_crosshair import check_map, scan, WIDTH
from grid_proth_patterns import BG, DARK, GREEN, GRID, MUTED, PURPLE, TEAL, WHITE
from grid_strip_holdout import small_primes

OUTPUT = GRID.with_name("Prime crosshairs at 990 pixels.png")
CORAL = "#ff998a"


def draw(folder):
    groups = check_map()
    ranking = scan()
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    fonts = []
    for weight in (400, 600):
        path = Path(folder) / f"Inter-{weight}.ttf"
        pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
        path.write_bytes(b64decode(re.search(pattern, source).group(1)))
        fonts.append(FontProperties(fname=path))
    fig = plt.figure(figsize=(16, 11), facecolor=BG)

    def label(x, y, text, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, text, ha=align, va="center", color=color,
                 fontsize=size, fontproperties=fonts[int(bold)])

    def rectangle(x, y, w, h, color):
        fig.add_artist(Rectangle((x, y), w, h, color=color, lw=0,
                                 transform=fig.transFigure, zorder=0))

    label(.05, .945, "Eight prime neighbors, two different centers", 28, bold=True)
    label(.05, .891, "Each step moves 990 pixels along a row, column or diagonal. The two grids sample the same nine positions around different numbers.", 13.5, MUTED)
    tests = list(small_primes(23000))
    for side, group in enumerate(groups):
        left = .05+.47*side
        x, y = group[4, :2]
        accent = (GREEN, CORAL)[side]
        label(left, .831, ("Prime center", "Composite center")[side], 16.5, accent, True)
        label(left+.43, .831, f"Column {x:,}   Row {y:,}", 12, MUTED, align="right")
        for i, (_, _, n, bit) in enumerate(group):
            row, col = divmod(i, 3)
            cx = left+.073+col*.142
            cy = .76-.095*row
            central = i == 4
            rectangle(cx-.069, cy-.044, .138, .088, ("#122337" if not central else DARK))
            # Five actual rows of 31 pixels around each sampled point.
            region = n - WIDTH*np.arange(-2, 3)[:, None] - np.arange(-15, 16)
            active = np.ones_like(region, bool)
            assert region.max() < 23000**2
            for p in tests:
                active &= region % p != 0
            assert active[2, 15] == bit
            lit = accent if central else GREEN
            for r, c in zip(*np.nonzero(active)):
                if (r, c) != (2, 15):
                    rectangle(cx+(c-15)*.00383-.0015, cy+.014+(2-r)*.0056-.0022,
                              .003, .0044, TEAL)
            rectangle(cx-.0044, cy+.0076, .0088, .0128, lit)
            label(cx, cy-.021, f"{n:,}", 12.8, lit if central else WHITE, True, "center")
        label(left, .491, ("419,875,217 is prime.", "430,530,473 = 3,571 × 120,563.")[side],
              13.7, accent, True)
    rectangle(.05, .447, .9, .0016, DARK)
    label(.05, .406, "Prime rate when at least three neighbors are prime", 16.8, bold=True)
    label(.95, .406, "All 34 leading spacings are multiples of 30", 12.5, PURPLE, align="right")
    ax = fig.add_axes([.095, .222, .85, .147], facecolor=BG)
    rate, distance, _, _ = np.array(ranking).T
    for pick, color, size in ((distance % 30 != 0, "#67a6c7", 10),
                              (distance % 30 == 0, PURPLE, 25)):
        ax.scatter(distance[pick], 100*rate[pick], c=color, s=size, lw=0)
    ax.scatter([distance[0]], [100*rate[0]], c=GREEN, s=58, lw=0)
    ax.annotate("990 px   22.85%", (distance[0], 100*rate[0]), xytext=(-12, 4),
                textcoords="offset points", ha="right", color=GREEN,
                fontproperties=fonts[1], fontsize=12)
    ax.set_xlim(-5, 1030)
    ax.set_ylim(0, 26)
    ax.set_xticks(range(0, 1001, 100))
    ax.set_yticks([0, 10, 20], ["0%", "10%", "20%"])
    ax.tick_params(axis="both", colors=MUTED, length=0, pad=7)
    for tick in (*ax.get_xticklabels(), *ax.get_yticklabels()):
        tick.set_fontproperties(fonts[0])
        tick.set_fontsize(11)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=DARK, linewidth=.8)
    for spine in ax.spines.values():
        spine.set_visible(False)
    label(.52, .155, "Spacing in pixels", 11.7, MUTED, align="center")
    label(.05, .102, "On 5,390,550 new centers, the 990-pixel pattern picked primes at 2.14 times the local rate.", 14, WHITE, True)
    label(.05, .057, "After excluding centers with factors through 251, the pattern picked 119,513 primes. The expected count for random picks was 119,655.", 13.6, MUTED)
    fig.savefig(OUTPUT, facecolor=BG, dpi=200)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    with TemporaryDirectory() as temp:
        draw(temp)
