"""Plot the held-out visualizer diagonals and one verified full-size divisor."""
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

from grid_companion_powers import SHIFTS, overlap, viewer_lines
from grid_proth_windows import exclusions
from mersenne_grid_selection import GRID
from proth_binary_interval import COUNT, offset

OUTPUT = GRID.with_name("Prime spacing and divisor matches.png")
BG, WHITE, MUTED = "#07111e", "#f5f8ff", "#afc1d7"
DARK, TEAL, AMBER, GREEN, PURPLE = "#192b40", "#44e8d0", "#ffb754", "#b6ff00", "#bc9bff"


def example():
    records = exclusions()
    primes, counts = np.unique(records[:, 1], return_counts=True)
    q = int(primes[np.argmax(counts)])
    positions = [divmod(int(key), COUNT) for key in records[records[:, 1] == q, 0]]
    t, j = positions[0]
    r = offset(j) * pow(4, -t, q) % q
    s = (r + ((2 - r) * q % 6) * q) // 2
    bits = f"{(s << 70) // (3 * q):070b}"
    stamps = [t for t in range(32) if bits[2*t:2*t+7] == "1000000"]
    assert stamps == [t for t, _ in positions]
    assert all((r * 4**t) % q == offset(j) for t, j in positions)
    return q, bits, stamps


def draw(rows, fonts):
    fig = plt.figure(figsize=(16, 11), facecolor=BG)

    def label(x, y, text, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, text, color=color, va="center", ha=align,
                 fontproperties=fonts[int(bold)], fontsize=size)

    def box(x, y, width, height, color):
        fig.add_artist(Rectangle((x, y), width, height, color=color, lw=0,
                                 transform=fig.transFigure))

    label(.046, .944, "Prime pairs peak at an exponent gap of 12", 27, bold=True)
    label(.046, .894, "Each square compares two offsets that are signed powers of 3. Moving right adds 196,608 to both numbers.", 14, MUTED)
    for i, word in enumerate(("First prime only", "Second prime only", "Both prime", "Both composite")):
        x = (.046, .228, .434, .585)[i]
        box(x, .838, .012, .017, (TEAL, AMBER, GREEN, DARK)[i])
        label(x + .019, .8465, word, 12)
    values = np.array([p for _, p, _ in rows[:64]], np.uint8)
    data = (values[:, 1:9] + 2 * values[:, 25:33]).T
    ax = fig.add_axes([.132, .656, .819, .149])
    ax.imshow(data, cmap=ListedColormap([DARK, TEAL, AMBER, GREEN]),
              interpolation="nearest", aspect="auto", vmin=0, vmax=3)
    ax.set_xticks(np.arange(-.5, 64), minor=True)
    ax.set_yticks(np.arange(-.5, 8), minor=True)
    ax.grid(which="minor", color=BG, linewidth=1.0)
    ax.set_yticks(range(8), [f"{u:+,}  /  {v:+,}" for u, v in zip(SHIFTS[1:9], SHIFTS[25:33])],
                  fontproperties=fonts[0], fontsize=10, color=WHITE)
    ax.set_xticks([])
    ax.tick_params(which="both", bottom=False, left=False, pad=9)
    for side in ax.spines.values():
        side.set_visible(False)
    start = rows[0][0] << 15
    label(.132, .631, f"Offsets at left are added to {start:,} in the first column. The grid shows the first 64 of {len(rows):,} test columns.", 11, MUTED)

    ratios = []
    for d in range(1, 16):
        _, found, expected, _ = overlap(rows, d)
        ratios.append(found / expected)
    label(.046, .559, "Pairs observed divided by pairs expected", 16, bold=True)
    chart = fig.add_axes([.085, .355, .481, .163])
    chart.set_facecolor(BG)
    chart.set_ylim(.70, 1.66)
    chart.set_xlim(.38, 15.62)
    chart.axhline(1, color=MUTED, lw=1, ls=(0, (4, 4)))
    for d, value in enumerate(ratios, 1):
        chart.bar(d, value - 1, bottom=1, width=.61, color=GREEN if d == 12 else TEAL)
    chart.set_xticks(range(1, 16), [str(i) for i in range(1, 16)], fontproperties=fonts[0], fontsize=11)
    chart.set_yticks([.8, 1, 1.2, 1.4, 1.6], ["0.8×", "1.0×", "1.2×", "1.4×", "1.6×"],
                     fontproperties=fonts[0], fontsize=11)
    chart.tick_params(axis="both", length=0, colors=MUTED, pad=6)
    chart.get_xticklabels()[11].set_color(GREEN)
    for side in chart.spines.values():
        side.set_visible(False)
    label(.326, .298, "Difference between exponents", 12, MUTED, align="center")
    _, actual, base, _ = overlap(rows, 12)
    _, _, adjusted, _ = overlap(rows, 12, 5 * 7 * 13 * 73)
    label(.61, .554, "What explains the peak?", 16, bold=True)
    label(.61, .498, f"{actual:,} pairs", 23, GREEN, True)
    label(.61, .456, f"Local prime rates predicted {base:.0f} pairs.", 13)
    label(.61, .407, "At gap 12, both numbers have identical", 12, MUTED)
    label(.61, .377, "remainders modulo 5, 7, 13 and 73.", 12, MUTED)
    label(.61, .33, "Accounting for these shared divisors", 12, MUTED)
    label(.61, .30, f"raises the prediction to {adjusted:.0f} pairs.", 12, MUTED)

    q, bits, starts = example()
    box(.046, .259, .905, .0013, "#344761")
    label(.046, .213, "A binary pattern that flags 100-million-digit composites", 17, bold=True)
    label(.046, .168, f"Step t starts at bit 2t, counting from zero. For the prime {q:,}, all four copies of 1000000 flagged verified divisors.", 13, MUTED)
    gap = .905 / len(bits)
    for i, bit in enumerate(bits):
        matched = any(2*t <= i < 2*t + 7 for t in starts)
        box(.046 + i*gap, .099, gap*.9, .029, GREEN if matched else DARK)
        label(.046 + (i+.45)*gap, .113, bit, 11, BG if matched else MUTED, matched, "center")
    for t in starts:
        label(.046 + (2*t+3.45)*gap, .068, f"t = {t}", 12, GREEN, True, "center")
    fig.savefig(OUTPUT, facecolor=BG, dpi=180)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    rows = viewer_lines(2)
    html = GRID.with_name("Explore Prime Grid.html").read_text()
    with TemporaryDirectory() as folder:
        fonts = []
        for weight in (400, 600):
            path = Path(folder) / f"Inter-{weight}.ttf"
            pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
            path.write_bytes(b64decode(re.search(pattern, html).group(1)))
            fonts.append(FontProperties(fname=path))
        draw(rows, fonts)
