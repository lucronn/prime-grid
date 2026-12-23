"""Plot the two predicted shifts using fresh pixels from the Prime Grid viewer."""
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

from grid_proth_patterns import BG, DARK, GREEN, MUTED, WHITE, GRID
from grid_run_theta import LINES, SHIFT, viewer

OUTPUT = GRID.with_name("Square bands in Prime Grid.png")
BLUE = "#267981"
COLORS = [DARK, BLUE, GREEN]


def fold(raw, extra, width, start, direction):
    def counts(mask):
        return np.stack([np.bincount((np.flatnonzero(row)+1) % width, minlength=width)
                         for row in mask])
    hits, false = counts(raw), counts(extra)
    groups = (hits > 0).astype(int)
    groups[(hits > 0) & (hits == false)] = 2
    rows, cols = np.where(groups == 2)
    assert np.array_equal(rows, np.arange(LINES))
    assert np.array_equal(cols, (start + direction*(rows+1)) % width)
    return groups, int(false[rows, cols].sum())


def draw(fonts):
    raw, extra = viewer()
    left, multiples25 = fold(raw, extra, 25, 18, 1)
    right, multiples49 = fold(raw, extra, 49, 34, -1)
    s = np.arange(1, LINES+1)[:, None]
    k = np.arange(1, raw.shape[1]+1)[None, :]
    shared = int((extra & ((k-18-s) % 25 == 0) & ((k-34+s) % 49 == 0)).sum())
    caught = multiples25 + multiples49 - shared
    assert (shared, caught, extra.sum(), (raw & ~extra).sum()) == (28, 1342, 2124, 15603)
    fig = plt.figure(figsize=(16, 11), facecolor=BG)

    def label(x, y, text, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, text, color=color, va="center", ha=align,
                 fontproperties=fonts[int(bold)], fontsize=size)

    label(.05, .937, "Two square factors trace opposite diagonals", 28, bold=True)
    label(.05, .887, f"Each row follows a line starting {SHIFT} columns farther left. Each step up and left adds 32,768. Columns group steps by remainder.", 14, MUTED)
    for x, color, word in ((.05, GREEN, "All hits composite"), (.285, BLUE, "At least one prime"), (.53, DARK, "No hits")):
        fig.add_artist(Rectangle((x, .817), .0125, .0182, color=color, lw=0,
                                 transform=fig.transFigure))
        label(x+.02, .826, word, 12.5)
    label(.949, .826, "32 lines  /  8,959 steps each", 12.5, MUTED, align="right")
    cell = .01115
    bottom = .181
    for x, values, title, text, stride in [
        (.05, left, "25   /   One step right", f"{multiples25:,} false hits at step 18 + line number, modulo 25", 5),
        (.403, right, "49   /   One step left", f"{multiples49:,} false hits at step 34 − line number, modulo 49", 7),
    ]:
        width = values.shape[1]
        label(x, .766, title, 17, WHITE, True)
        label(x, .730, text, 11.8, MUTED)
        ax = fig.add_axes([x, bottom, cell*width, cell*LINES*16/11])
        ax.imshow(values, cmap=ListedColormap(COLORS), vmin=0, vmax=2, interpolation="nearest")
        ax.set_xticks([*range(0, width, stride), width-1])
        ax.set_yticks([0, 7, 15, 23, 31], labels=["1", "8", "16", "24", "32"])
        ax.set_xticks(np.arange(-.5, width), minor=True)
        ax.set_yticks(np.arange(-.5, LINES), minor=True)
        ax.grid(which="minor", color=BG, linewidth=.9)
        ax.tick_params(which="both", length=0, pad=7, colors=MUTED)
        for tick in ax.get_xticklabels()+ax.get_yticklabels():
            tick.set_fontproperties(fonts[0])
            tick.set_fontsize(11)
        for side in ax.spines.values():
            side.set_visible(False)
    label(.05, .095, f"The two bands catch {caught:,} of {extra.sum():,} false hits. They share {shared} pixels.", 18, GREEN, True)
    label(.05, .049, "A hit has an odd number of ways to add an odd square and a positive even square. Removing all square multiples leaves 15,603 primes.", 13, MUTED)
    fig.savefig(OUTPUT, facecolor=BG, dpi=200)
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
        draw(fonts)
