"""Plot the two unique height records from the step-30,030 scan."""

from math import isqrt
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Rectangle

from prime_line_13 import GAP, START

INK = "#f2f7ff"
MUTED = "#b4c6da"
DARK = "#091323"
BASE = "#21354d"
TEAL = "#46e4cb"
BLUE = "#82bfff"
GOLD = "#ffc270"


def draw(panel, start, row0, columns, height):
    panel.set(xlim=(-.6, 17.6), ylim=(12.65, -1.7), aspect="equal")
    panel.axis("off")
    reference = columns[0]
    for x in range(13):
        delta = x - reference
        label = str(delta) if delta <= 0 else f"+{delta}"
        panel.text(x, -1.05, label, color=TEAL if x in columns else MUTED,
                   ha="center", va="center", size=10, family="monospace")
    panel.text(17.35, -1.05, "Column 0", color=MUTED,
               ha="right", va="center", size=10, family="monospace")
    strikes = []
    for row in range(13):
        value = start + (row - row0) * GAP
        active = row0 <= row < row0 + height
        panel.text(17.35, row, f"{value:,}", ha="right", va="center",
                   family="monospace", color=INK if active else MUTED, size=11)
        for x in range(13):
            n = value + x - reference
            prime = all(n % p for p in range(2, isqrt(n)+1))
            marked = active and x in columns
            assert not marked or prime
            panel.add_patch(Rectangle((x-.454, row-.454), .908, .908,
                                      color=TEAL if marked else BASE, lw=0))
            if prime and not marked:
                panel.add_patch(Circle((x, row), .36, color=BLUE, lw=0))
            if start == START and x-reference in (-6, -2, 4, 6) and n % 17 == 0:
                strikes.append(row + 1)
                panel.plot(x, row, marker="x", color=GOLD, ms=10, mew=2.5)
    if start == START:
        assert strikes == [3, 6, 10, 11]


def main():
    fig = plt.figure(figsize=(14.4, 8.3), facecolor=DARK)
    def label(x, y, text, size, color=INK, weight="normal"):
        fig.text(x, y, text, size=size, color=color, weight=weight)

    label(.045, .918, "Two ways primes line up at a step of 30,030", 26, weight="bold")
    label(.045, .862, "Each row adds 30,030. Each column adds 1. Both patterns are unique in the scan from 1 to 536,838,145.", 14, MUTED)
    label(.045, .769, "13 primes in one column", 19, weight="bold")
    label(.53, .769, "14 primes in seven pairs", 19, weight="bold")
    draw(fig.add_axes([.04, .188, .439, .555]), START, 0, (6,), 13)
    draw(fig.add_axes([.525, .188, .439, .555]), 13_064_633, 3, (2, 10), 7)
    label(.045, .14, "A multiple of 17 breaks each of the four nearby prime columns.", 11.6, MUTED)
    label(.53, .14, "The first pair is 13,064,633 and 13,064,641. Each pair is consecutive.", 11.6, MUTED)
    handles = [Line2D([], [], color=color, marker=mark, linestyle="none", markersize=10,
                      markeredgewidth=2, label=title)
               for color, mark, title in ((TEAL, "s", "Primes in the highlighted run"),
                                           (BLUE, "o", "Other primes"),
                                           (GOLD, "x", "Forced multiples of 17 at left"),
                                           (BASE, "s", "Other composites"))]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(.033, .032),
               ncol=4, frameon=False, labelcolor=INK, fontsize=12, handletextpad=.3)
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=180, facecolor=DARK)
    plt.close(fig)


if __name__ == "__main__":
    main()
