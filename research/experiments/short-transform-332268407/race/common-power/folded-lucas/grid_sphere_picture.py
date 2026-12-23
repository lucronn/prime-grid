"""Draw the actual reflected prime pixels from the two visualizer scans."""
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

from grid_proth_patterns import BG, DARK, GREEN, GRID, MUTED, PURPLE, TEAL, WHITE
from grid_sphere_mirror import CENTER, CENTERS, visual

OUTPUT = GRID.with_name("Mirror pairs in Prime Grid.png")


def draw(folder):
    data = [visual(29, 7800), visual(27, 3240)]
    offsets, primes, _, pairs, _ = data[0]
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    fonts = []
    for weight in (400, 600):
        path = Path(folder) / f"Inter-{weight}.ttf"
        pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
        path.write_bytes(b64decode(re.search(pattern, source).group(1)))
        fonts.append(FontProperties(fname=path))

    fig = plt.figure(figsize=(16, 12), facecolor=BG)

    def label(x, y, text, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, text, ha=align, va="center", color=color,
                 fontsize=size, fontproperties=fonts[int(bold)])

    def box(x, y, w, h, color):
        fig.add_artist(Rectangle((x, y), w, h, color=color, lw=0,
                                 transform=fig.transFigure, zorder=0))

    label(.048, .953, "Prime pairs peak at mirror center 8,211", 27, bold=True)
    label(.048, .905, "Each square compares two Prime Grid numbers. Subtract the squares of c − u and c + u from 536,870,912.", 14, MUTED)
    for x, key, color in zip((.048, .226, .405, .565),
                             ("c − u side only", "c + u side only", "Both prime", "Neither prime"),
                             (TEAL, PURPLE, GREEN, DARK)):
        box(x, .86, .0115, .0153, color)
        label(x+.018, .868, key, 12)
    label(.953, .868, "Pairs in 2,600 comparisons", 12.2, WHITE, True, "right")

    at = len(CENTERS)//2
    cols = 78
    matrix = primes[0, :, :cols]+2*primes[1, :, :cols]
    ax = fig.add_axes([.101, .465, .655, .373], facecolor=BG)
    ax.imshow(matrix, cmap=ListedColormap([DARK, TEAL, PURPLE, GREEN]),
              interpolation="nearest", aspect="auto", vmin=0, vmax=3)
    ax.set_yticks(range(len(CENTERS)), [f"{c:,}" if (i-at) % 3 == 0 else ""
                                       for i, c in enumerate(CENTERS)],
                  fontproperties=fonts[0], fontsize=10, color=MUTED)
    ax.get_yticklabels()[at].set_color(GREEN)
    ticks = np.arange(0, cols, 5)
    ax.set_xticks(ticks, offsets[ticks], fontproperties=fonts[0], fontsize=10, color=MUTED)
    ax.set_xticks(np.arange(-.5, cols), minor=True)
    ax.set_yticks(np.arange(-.5, len(CENTERS)), minor=True)
    ax.tick_params(which="both", length=0, pad=8)
    ax.grid(which="minor", color=BG, linewidth=1.15)
    ax.add_patch(Rectangle((-.5, at-.5), cols, 1, lw=1.3, fill=False, edgecolor=GREEN,
                           clip_on=False, zorder=5))
    match = np.flatnonzero(matrix[at] == 3)[0]
    assert offsets[match] == 46
    ax.add_patch(Rectangle((match-.5, at-.5), 1, 1, lw=1.6, fill=False, edgecolor=WHITE, zorder=6))
    ax.set_ylabel("Mirror center  c", fontproperties=fonts[0], fontsize=11.8, labelpad=10, color=MUTED)
    ax.set_xlabel("Offset  u   ·   First 78 of 2,600", fontproperties=fonts[0], fontsize=11.8, labelpad=9, color=MUTED)
    for spine in ax.spines.values():
        spine.set_visible(False)

    bars = fig.add_axes([.78, .465, .18, .373], facecolor=BG)
    bars.set_xlim(0, 195)
    bars.set_ylim(len(CENTERS)-.5, -.5)
    bars.barh(np.arange(len(CENTERS)), pairs, height=.66,
              color=np.where(CENTERS == CENTER, GREEN, "#4984a4"))
    for i, count in enumerate(pairs):
        if i == at or i % 3 == 0 or count >= 110:
            bars.text(count+5, i, str(count), ha="left", va="center", color=GREEN if i == at else MUTED,
                      fontproperties=fonts[int(i == at)], fontsize=11)
    bars.set_axis_off()
    label(.048, .373, "At the outlined match, u = 46. The viewer shows 470,203,687 and 468,692,863, both prime.", 14, WHITE, True)
    box(.048, .34, .906, .0013, DARK)
    label(.048, .303, "The same center leads on a second grid", 17.7, bold=True)
    label(.048, .264, "The two numbers have identical remainders modulo 7, 17 and 23 at c = 8,211. Screening for those factors shrinks the difference.", 13.2, MUTED)
    label(.048, .215, "Prime pair rate", 12.5, WHITE, True)
    label(.319, .215, "All comparisons", 12.5, WHITE, True)
    label(.662, .215, "After screening both sides", 12.5, WHITE, True)
    for index, (offsets, _, _, pairs, eligible) in enumerate(data):
        for side in range(2):
            y = .176-index*.083-side*.031
            mask = CENTERS != CENTER if side else CENTERS == CENTER
            count = pairs[mask].sum()
            raw = count/(len(offsets)*mask.sum())
            screened = count/eligible[mask].sum()
            color = "#639dc0" if side else GREEN
            if not side:
                label(.048, y-.015, ("2²⁹", "2²⁷")[index], 16, WHITE, True)
            label(.111, y, ("Center 8,211", "30 other centers")[side], 11.6, MUTED if side else WHITE)
            for start, value in ((.319, raw), (.662, screened)):
                width = value*1.48
                box(start, y-.007, width, .014, color)
                label(start+width+.009, y, f"{value:.2%}", 11.6, color if not side else WHITE, not side)
    fig.savefig(OUTPUT, facecolor=BG, dpi=225)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    with TemporaryDirectory() as temporary:
        draw(temporary)
