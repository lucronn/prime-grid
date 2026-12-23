"""Rearrange one Prime Grid curve into strips and magnify the matches at residue one."""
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

from grid_proth_patterns import AMBER, BG, DARK, GREEN, GRID, MUTED, PURPLE, TEAL, WHITE
from grid_twist_thirteen import points, scan

OUTPUT = GRID.with_name("Six primes in one strip.png")


def draw(fonts):
    x, values, hits, single, prime = scan(27)
    signed = np.where(x % 162 <= 81, x, -x)
    j, r = np.divmod(signed, 162)
    assert j.min() == -20 and j.max() == 19
    assert np.array_equal(values % 81 == 1, r == 29)
    cells = np.zeros((40, 41), np.uint8)
    cells[j+20, r//2] = np.where(prime, 2, np.where(hits, 3, 1))
    assert np.bincount(cells.ravel()).tolist() == [33, 1334, 227, 46]
    match = np.flatnonzero((r == 29) & hits)
    assert len(match) == 7 and single[match].all()
    points_x, y, z = points(27)
    assert (int(y[points_x == 191].item()), int(z[points_x == 191].item())) == (10495, 3435)
    fig = plt.figure(figsize=(16, 10.6), facecolor=BG)

    def label(left, base, message, size=13, color=WHITE, bold=False, align="left"):
        fig.text(left, base, message, fontsize=size, color=color, ha=align, va="center",
                 fontproperties=fonts[int(bold)])

    def box(left, base, width, height, color):
        fig.add_artist(Rectangle((left, base), width, height, fc=color, lw=0,
                                 transform=fig.transFigure))

    label(.049, .942, "Six of the seven matches in this strip are prime", 27, bold=True)
    label(.049, .887, "Each cell is a value of 2²⁷ − 13x² from Prime Grid. A match has an odd number of representations as y² + 2z².", 14, MUTED)

    ax = fig.add_axes([.069, .176, .448, .448*16/10.6*40/41])
    ax.imshow(cells, interpolation="nearest", vmin=0, vmax=3,
              cmap=ListedColormap([BG, DARK, TEAL, AMBER]))
    for spine in ax.spines.values():
        spine.set_visible(False)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_tick_params(length=0, which="both", pad=7)
    marks = (1, 9, 17, 25, 29, 33, 41, 49, 57, 65, 73, 81)
    ax.set_xticks([a//2 for a in marks], [str(a) for a in marks])
    ax.set_yticks([0, 5, 10, 15, 20, 25, 30, 35, 39], ["−20", "−15", "−10", "−5", "0", "5", "10", "15", "19"])
    for tick in [*ax.get_xticklabels(), *ax.get_yticklabels()]:
        tick.set_fontproperties(fonts[0])
        tick.set_fontsize(11)
        tick.set_color(PURPLE if tick.get_text() == "29" else MUTED)
    ax.set_xticks(np.arange(-.5, 41), minor=True)
    ax.set_yticks(np.arange(-.5, 40), minor=True)
    ax.grid(which="minor", color=BG, lw=1.1)
    ax.add_patch(Rectangle((13.45, -.5), 1.1, 40, fc="none", ec=PURPLE, lw=2, zorder=3))
    for i in match:
        ax.add_patch(Rectangle((13.55, j[i]+19.55), .90, .90, ec=WHITE, lw=.65,
                               fc=GREEN if prime[i] else AMBER, zorder=4))
    label(.069, .095, "Columns give r and rows give j in x = |r + 162j|.", 12.7, MUTED)
    for left, color, word in ((.069, TEAL, "227 primes"), (.208, AMBER, "46 composite matches"), (.418, DARK, "Other values")):
        box(left, .043, .0115, .0174, color)
        label(left+.0175, .052, word, 11.2)

    label(.575, .810, "Column 29", 21, PURPLE, True)
    label(.575, .755, "All 40 values leave remainder 1 when divided by 81.", 12.9, MUTED)
    label(.575, .714, "Seven have exactly one representation.", 12.9, MUTED)
    for pos, word in ((.608, "Row j"), (.696, "x"), (.854, "Grid value")):
        label(pos, .650, word, 11.5, MUTED, True, "right")
    label(.883, .650, "Result", 11.5, MUTED, True)
    for row, i in enumerate(match[np.argsort(j[match])]):
        base = .601-.049*row
        color = GREEN if prime[i] else AMBER
        if not prime[i]:
            box(.566, base-.022, .403, .044, "#34291f")
        label(.608, base, str(j[i]).replace("-", "−"), 13, MUTED, align="right")
        label(.696, base, f"{x[i]:,}", 13, WHITE, align="right")
        label(.854, base, f"{values[i]:,}", 14, color, True, "right")
        label(.883, base, "Prime" if prime[i] else "Composite", 12, color)
    box(.575, .257, .382, .0016, DARK)
    label(.575, .208, "A shared factor exposes the composite", 16.7, bold=True)
    label(.575, .154, "133,743,475 = 10,495² + 2 × 3,435²", 15.5, AMBER, True)
    label(.575, .105, "Both coordinates are divisible by 5, so the grid", 12.9, MUTED)
    label(.575, .066, "value is divisible by 25. It equals 25 × 5,349,739.", 12.9, MUTED)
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
