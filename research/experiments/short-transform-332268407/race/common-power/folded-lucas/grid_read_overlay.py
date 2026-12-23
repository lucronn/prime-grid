"""Plot the two displaced copies on the visible Prime Grid center diagonal."""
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

from grid_proth_patterns import BG, DARK, GRID, GREEN, MUTED, PURPLE, TEAL, WHITE
from grid_read_repair import build, diagonal

OUTPUT = GRID.with_name("Shifted copies in Prime Grid.png")
CORAL = "#ff8a72"
SLATE = "#4c789b"


def draw(fonts, data):
    numbers, prime, exact, first, second = data
    both = first & second
    changed = first ^ second
    before = exact ^ changed
    lost = prime & changed
    status = np.zeros(len(prime), np.uint8)
    status[changed] = 1
    status[lost] = 2
    status[both] = 3
    assert list(np.bincount(status)) == [4241, 970, 160, 90]
    assert (numbers[2335], numbers[2336]) == (229605377, 229703681)
    assert lost[2335] and both[2336] and prime[2336]
    fig = plt.figure(figsize=(16, 11.5), facecolor=BG)

    def label(x, y, text, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, text, color=color, va="center", ha=align,
                 fontproperties=fonts[int(bold)], fontsize=size)

    def matrix(x, y, w, values, colors, line):
        rows, cols = values.shape
        height = w*rows/cols*16/11.5
        ax = fig.add_axes([x, y, w, height])
        ax.imshow(values, cmap=ListedColormap(colors), interpolation="nearest",
                  vmin=0, vmax=len(colors)-1)
        ax.set_xticks(np.arange(-.5, cols))
        ax.set_yticks(np.arange(-.5, rows))
        ax.grid(color=BG, linewidth=line)
        ax.tick_params(length=0, labelbottom=False, labelleft=False)
        for side in ax.spines.values():
            side.set_visible(False)
        return ax

    label(.047, .943, "Two shifted copies hid 160 primes", 28, bold=True)
    label(.047, .894, "Shortening the two-square calculation introduces two copies of its hit pattern. One match flips a result. Two matches cancel.", 13.3, MUTED)
    label(.047, .829, "5,461 positions on the upper-left diagonal", 16, bold=True)
    label(.749, .829, "Start at step 2, take every third pixel, wrap at 127", 12, MUTED, align="right")
    ax = matrix(.047, .468, .702, status.reshape(43, 127), [DARK, SLATE, CORAL, PURPLE], .55)
    start, stop = 2314, 2366
    row, col = divmod(start, 127)
    ax.add_patch(Rectangle((col-.75, row-.78), stop-start+.5, 1.56,
                           lw=1.25, edgecolor=WHITE, facecolor="none", zorder=4))
    for j, (count, text, color) in enumerate((
            ("160", "Primes hidden by one copy", CORAL),
            ("970", "Other results flipped", SLATE),
            ("90", "Both copies cancel", PURPLE),
            ("4,241", "Neither copy hits", DARK))):
        y = .77-j*.084
        fig.add_artist(Rectangle((.776, y-.008), .012, .0167, color=color,
                                 transform=fig.transFigure, lw=0))
        label(.797, y, count, 18, WHITE, True)
        label(.776, y-.032, text, 12, MUTED)
    label(.047, .407, "Inside the white strip", 16, bold=True)
    label(.95, .407, "Diagonal steps 6,944 to 7,097", 12, MUTED, align="right")
    label(.047, .369, "Teal shows hits. Purple shows overlaps. Coral marks the primes the correction recovered. Green marks the other verified primes.", 13, MUTED)
    rows = np.stack((first, second, before, exact, prime)).astype(np.uint8)
    rows[:2, both] = 2
    rows[3, lost] = 3
    rows[4, prime] = 4
    rows[4, lost] = 3
    rows[4, prime & both] = 2
    left, width, bottom = .222, .728, .2
    matrix(left, bottom, width, rows[:, start:stop], [DARK, TEAL, PURPLE, CORAL, GREEN], 1.25)
    cell = width/(stop-start)
    for j, title in enumerate(("Shift −114,791,256", "Shift −229,582,512", "Before correction",
                               "Corrected hits", "Verified primes")):
        label(.047, bottom+(4.5-j)*cell*16/11.5, title, 11.6, WHITE if j >= 2 else MUTED)
    for offset in [0, 10, 21, 30, 40, 51]:
        label(left+(offset+.5)*cell, bottom-.017, f"{3*(start+offset)+2:,}", 10.5,
              CORAL if offset == 21 else MUTED, align="center")
    label(.047, .122, "One shift hid 229,605,377. At the next position, two shifts left 229,703,681 visible.", 16.5, WHITE, True)
    label(.047, .069, "The correction restored all 939 two-square hits. Removing multiples of prime squares left the same 829 primes as the viewer.", 13.1, MUTED)
    fig.savefig(OUTPUT, dpi=200, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    html = GRID.with_name("Explore Prime Grid.html").read_text()
    with TemporaryDirectory() as folder:
        fonts = []
        for weight in (400, 600):
            path = Path(folder) / f"Inter-{weight}.ttf"
            pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
            path.write_bytes(b64decode(re.search(pattern, html).group(1)))
            fonts.append(FontProperties(fname=path))
        draw(fonts, diagonal(build(folder)))
