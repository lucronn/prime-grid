"""Show the measured two-track overlap and the aligned divisor positions."""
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

from grid_joint_diagonals import LENGTH, OFFSET, compare, first_labels, scan, tracks
from grid_proth_patterns import AMBER, BG, DARK, GREEN, GRID, MUTED, PURPLE, TEAL, WHITE

OUTPUT = GRID.with_name("Matching diagonals in Prime Grid.png")


def draw(fonts):
    numbers, prime = tracks(0, LENGTH)
    shifts, scores = scan(prime)
    outside = compare(*tracks(2*LENGTH, 32768))
    left, _ = first_labels()
    fig = plt.figure(figsize=(16, 11), facecolor=BG)

    def label(x, y, text, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, text, color=color, va="center", ha=align,
                 fontproperties=fonts[int(bold)], fontsize=size)

    def box(x, y, w, h, color):
        fig.add_artist(Rectangle((x, y), w, h, color=color, lw=0, transform=fig.transFigure))

    label(.05, .94, "Why prime pairs line up 298 steps apart", 28, bold=True)
    label(.05, .886, "Of 1,001 shifts between two diagonals, −298 gave the most matches. Each point counts pairs where both pixels are prime.", 13.6, MUTED)
    ax = fig.add_axes([.093, .632, .857, .195], facecolor=BG)
    aligned = (2*shifts+1) % 35 == 0
    for mask, color, size in ((~aligned, "#6791ad", 10), (aligned, PURPLE, 26)):
        ax.scatter(shifts[mask], scores[mask], color=color, s=size, linewidths=0)
    ax.scatter([-OFFSET], [scores.max()], color=GREEN, s=60, linewidths=0)
    ax.annotate(f"−298   /   {scores.max()} pairs", (-OFFSET, scores.max()), xytext=(12, -1),
                textcoords="offset points", color=GREEN, va="center",
                fontsize=12.5, fontproperties=fonts[1])
    ax.set_xlim(-505, 505)
    ax.set_ylim(55, 224)
    ax.set_xticks(np.arange(-500, 501, 100))
    ax.set_yticks([75, 100, 125, 150, 175, 200])
    ax.tick_params(axis="both", colors=MUTED, length=0, pad=7)
    for tick in [*ax.get_xticklabels(), *ax.get_yticklabels()]:
        tick.set_fontproperties(fonts[0])
        tick.set_fontsize(11)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=DARK, linewidth=.8)
    for spine in ax.spines.values():
        spine.set_visible(False)
    label(.05, .553, "Purple and green mark shifts that align multiples of both 5 and 7.", 13, PURPLE, True)
    label(.95, .553, "Shift along the second diagonal  (steps)", 12, MUTED, align="right")

    # Select the first 66-position window with the most overlaps for the close-up.
    even, odd = prime[0, OFFSET:], prime[1, :-OFFSET]
    count = 66
    totals = np.convolve(even & odd, np.ones(count, dtype=int), mode="valid")
    start = int(totals.argmax())
    indices = np.arange(start, start+count)
    a, b = numbers[0, indices+OFFSET], numbers[1, indices]
    both = (even & odd)[indices]
    assert int(both.sum()) == 8
    label(.05, .481, "Eight prime pairs in a magnified stretch", 18.5, bold=True)
    for x, name, color in ((.59, "One prime", TEAL), (.717, "Both prime", GREEN), (.84, "Divisible", AMBER)):
        box(x, .472, .012, .0175, color)
        label(x+.019, .481, name, 12)
    rows = [np.where(both, 2, even[indices]), np.where(both, 2, odd[indices])]
    for q in (5, 7, 17):
        assert np.array_equal(a % q, b % q)
        rows.append(3*(a % q == 0))
    names = [f"Steps {start+OFFSET}–{indices[-1]+OFFSET}", f"Steps {start}–{indices[-1]}",
             "Multiples of 5", "Multiples of 7", "Multiples of 17"]
    tile = .777/count
    height = tile*16/11
    for r, (name, row) in enumerate(zip(names, rows)):
        y = .427-.024*r-(.010 if r >= 2 else 0)
        label(.05, y, name, 12, WHITE if r < 2 else MUTED)
        for c, code in enumerate(row):
            box(.173+c*tile, y-height/2, tile-.0013, height, (DARK, TEAL, GREEN, AMBER)[code])
    label(.05, .266, "Each pair differs by 29,245,440. An orange mark rules out both pixels in that column.", 13.5, MUTED)
    box(.05, .217, .9, .0015, DARK)
    raw, checked = outside
    label(.05, .168, "Beyond the picture", 16.5, WHITE, True)
    label(.05, .119, f"The same shift matched {raw.hits:,} prime pairs in {raw.eligible:,} fresh pairs.", 12.8, MUTED)
    label(.05, .079, f"After screening factors through 251, we expected {checked.expected:.1f}.", 12.8, MUTED)
    label(.532, .168, "At 100 million digits", 16.5, WHITE, True)
    label(.532, .119, f"Sharing divisor checks ruled out {285564-len(left):,} more positions.", 12.8, MUTED)
    label(.532, .079, f"The first calculation still has {len(left):,} unresolved inputs.", 12.8, MUTED)
    fig.savefig(OUTPUT, facecolor=BG, dpi=200)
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
