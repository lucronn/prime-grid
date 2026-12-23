"""Show the two 64-class answers and their combined 128-class parity."""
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

from grid_cube_pole import CLASSES
from grid_cube_verify import class_order, evaluate
from grid_proth_patterns import BG, DARK, GREEN, GRID, MUTED, PURPLE, TEAL, WHITE

OUTPUT = GRID.with_name("Overlapping parity groups in Prime Grid.png")


def draw(folder):
    binary = CLASSES.read_bytes()
    assert binary == class_order(evaluate(CLASSES.with_name("grid_cube_pole.bits").read_bytes()))
    first, second = np.split(np.unpackbits(np.frombuffer(binary, np.uint8), bitorder="little"), 2)
    overlay = 2*first+second
    combined = first ^ second
    assert np.bincount(overlay).tolist() == [1059, 972, 1060, 1005]
    assert np.array_equal(combined, np.tile(combined[:1024], 4))
    assert combined[:1024].sum() == 508 and overlay[0] == 2
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    fonts = []
    for weight in (400, 600):
        path = Path(folder) / f"Inter-{weight}.ttf"
        pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
        path.write_bytes(b64decode(re.search(pattern, source).group(1)))
        fonts.append(FontProperties(fname=path))

    fig = plt.figure(figsize=(16, 11), facecolor=BG)

    def label(x, y, text, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, text, color=color, fontproperties=fonts[int(bold)], fontsize=size,
                 va="center", ha=align)

    label(.045, .949, "Four identical bands emerge when the two halves combine", 25, bold=True)
    label(.045, .902, "Each position compares two sets of 64 residue classes at exponent 332,192,841. A lit half has an odd count of divisor-pair hits.", 13, MUTED)
    label(.046, .835, "Both halves overlaid", 16, bold=True)
    label(.548, .835, "Combined parity", 16, bold=True)
    label(.451, .835, "4,096 paired offsets", 11.5, MUTED, align="right")
    label(.953, .835, "508 odd sums per band", 11.5, MUTED, align="right")
    for x, data, palette in ((.046, overlay, [DARK, PURPLE, TEAL, GREEN]),
                             (.548, combined, [DARK, "#87d5ff"])):
        ax = fig.add_axes([x, .21, .405, .405*16/11])
        ax.imshow(data.reshape(64,64), cmap=ListedColormap(palette), vmin=0,
                  vmax=len(palette)-1, interpolation="nearest")
        ax.set_xticks(np.arange(-.5, 64), minor=True)
        ax.set_yticks(np.arange(-.5, 64), minor=True)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.tick_params(which="both", length=0)
        ax.grid(which="minor", color=BG, linewidth=.57)
        for j in (16, 32, 48):
            ax.axhline(j-.5, color=WHITE, linewidth=1.15)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.add_patch(Rectangle((-.5, -.5), 1, 1, lw=1.65, fill=False, edgecolor=WHITE, clip_on=False))
    for j in range(4):
        y = .21+(.405*16/11)*(3.5-j)/4
        label(.50, y+.012, f"{1024*j:,}", 11, MUTED, align="center")
        label(.50, y-.012, f"–{1024*(j+1)-1:,}", 11, MUTED, align="center")

    keys = ((.046, TEAL, "First only  1,060"), (.196, PURPLE, "Second only  972"),
            (.348, GREEN, "Both  1,005"), (.548, "#87d5ff", "Odd total  2,032"), (.737, DARK, "Even total  2,064"))
    for x, color, name in keys:
        fig.add_artist(Rectangle((x, .160), .012, .017, transform=fig.transFigure, color=color, lw=0))
        label(x+.017, .1685, name, 11.8)
    label(.046, .110, "The target is in the outlined top-left cell. The first half is odd and the second is even.", 15, WHITE, True)
    label(.046, .063, "Offsets increase left to right, then down. Green overlaps cancel in the combined sum. A hit can be a prime or a prime times a square.", 12.6, MUTED)
    fig.savefig(OUTPUT, facecolor=BG, dpi=220)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    with TemporaryDirectory() as temporary:
        draw(temporary)
