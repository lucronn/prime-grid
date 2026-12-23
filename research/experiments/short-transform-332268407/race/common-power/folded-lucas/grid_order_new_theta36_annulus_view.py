"""Magnify one aligned pair and plot both follow-up tests of the chosen shift."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
from flint import ctx

from grid_order_new_theta36_annulus_check import END, MID, run
from grid_proth_patterns import BG, GREEN, WHITE, AMBER, MUTED, GRID
from grid_record_ternary_view import with_grid_fonts

OUTPUT = GRID.with_name("Prime Grid sixfold overlap test.png")
ELIGIBLE = "#416989"
OTHER = "#41c7c5"


def draw(fonts):
    p, b, a, c, hit, comparisons, shuffled = run()
    training, test, fresh = comparisons
    da, dc = test[1:3]
    assert (da, dc, training[4], test[4]) == (4, -1, 84, 56)
    tail = int((shuffled >= fresh[4]).sum())
    # Pick the first complete test window with a matched pair near the center.
    points = {(a[i], c[i]): i for i in np.flatnonzero(hit & (p > MID) & (p <= END))}
    for (x, y), first in points.items():
        if min(x, y) > 30 and MID+800_000 < p[first] < END-800_000 and (x+da, y+dc) in points:
            second = points[x+da, y+dc]
            break
    else:
        raise RuntimeError("No complete test window")
    print("Selected pair (a,c,p,b)", *[(int(a[i]), int(c[i]), int(p[i]), int(b[i]))
                                          for i in (first, second)])
    fig = plt.figure(figsize=(16, 10), facecolor=BG)
    panel = fig.add_axes((0, 0, 1, 1), xlim=(0, 1600), ylim=(1000, 0))
    panel.set_axis_off()

    def text(x, y, message, size=14, color=WHITE, bold=False, align="left"):
        panel.text(x, y, message, ha=align, va="center", fontsize=size, color=color,
                   fontproperties=fonts[int(bold)])

    def box(x, y, w, h, color):
        panel.add_patch(Rectangle((x, y), w, h, facecolor=color, lw=0))

    text(65, 64, "Two follow-up tests found 165 matches against 166.74 expected", 26, bold=True)
    text(66, 119, "Prime Grid   /   Move four columns right and one row down. Count pairs where both trial primes rule out a candidate.", 14.5, MUTED)
    box(65, 161, 1470, 1, "#30465d")
    text(65, 212, "One pair from the second interval", 18, bold=True)
    for left, color, label in ((67, ELIGIBLE, "Eligible trial prime"), (304, OTHER, "Divides a candidate"),
                               (559, AMBER, "First"), (674, GREEN, "Match")):
        box(left, 251, 15, 15, color)
        text(left+23, 259, label, 12.5)

    left, top, pitch = 67, 296, 25
    x0, y0 = int(x)-13, int(y)+9
    xx = np.arange(x0, x0+31)[None, :]
    yy = np.arange(y0, y0-19, -1)[:, None]
    values = xx*xx+xx*yy+yy*yy
    assert values.min() > MID and values.max() < END
    index = np.searchsorted(p, values)
    eligible = (p[index] == values) & (a[index] == xx) & (c[index] == yy)
    for row, col in np.ndindex(values.shape):
        mark = index[row, col]
        if eligible[row, col]:
            color = OTHER if hit[mark] else ELIGIBLE
            if mark == first:
                color = AMBER
            elif mark == second:
                color = GREEN
        else:
            color = "#30294e" if row == 9 or col == 13 else "#132438"
        box(left+pitch*col, top+pitch*row, pitch-2, pitch-2, color)
    x1, y1 = left+13*pitch+11.5, top+9*pitch+11.5
    panel.annotate("", xy=(x1+da*pitch, y1-dc*pitch), xytext=(x1, y1),
                   arrowprops=dict(arrowstyle="-|>", color=WHITE, lw=2.2,
                                   shrinkA=11, shrinkB=11, mutation_scale=15))
    for row, (i, color) in enumerate(((first, AMBER), (second, GREEN))):
        at = 823+row*44
        box(left, at-9, 17, 17, color)
        text(left+28, at, f"({a[i]:,}, {c[i]:,})", 13.2, color, True)
        text(left+205, at, f"Prime {p[i]:,} divides candidate b = {b[i]:,}", 13.2)

    text(920, 212, "Testing the same shift", 18, bold=True)
    for xx, label, ha in ((920, "Prime interval", "left"), (1367, "Observed", "right"),
                          (1531, "Expected", "right")):
        text(xx, 268, label, 12.6, MUTED, align=ha)
    for row, (band, stats, color) in enumerate((("150M to 154M", training, AMBER),
                                               ("154M to 158M", test, GREEN),
                                               ("158M to 166M", fresh, GREEN))):
        at = 319+54*row
        box(920, at-27, 611, 1, "#30465d")
        text(920, at, band, 15)
        text(1367, at, str(stats[4]), 19, color, True, "right")
        text(1531, at, f"{stats[5]:.2f}", 17, WHITE, True, "right")
    text(920, 502, "Matches after reshuffling the third interval", 14.5, bold=True)
    hist = fig.add_axes((.584, .311, .364, .143), facecolor=BG)
    bins = np.arange(64.5, 151, 2)
    assert bins[0] < shuffled.min() and shuffled.max() < bins[-1]
    hist.hist(shuffled, bins=bins, color=ELIGIBLE, rwidth=.89)
    hist.axvline(fresh[4], color=GREEN, lw=2)
    hist.set_xlim(64, 151)
    hist.set_xticks([70, 83, 96, 109, 122, 135, 148])
    hist.set_yticks([])
    hist.spines[:].set_visible(False)
    hist.tick_params(axis="x", length=0, pad=7, labelsize=12, colors=MUTED)
    for tick in hist.get_xticklabels():
        tick.set_fontproperties(fonts[0])
        if tick.get_text() == str(fresh[4]):
            tick.set_color(GREEN)
    text(920, 761, f"{tail} of {len(shuffled):,} reshuffles", 18, GREEN, True)
    text(920, 804, f"produced at least {fresh[4]} matches.", 15)
    text(920, 856, "The first interval selected the best of 30 shifts.", 13, MUTED)
    text(920, 888, "Both follow-up tests used that same shift.", 13, MUTED)
    box(65, 922, 1470, 1, "#30465d")
    text(66, 958, "Each eligible cell (a, c) represents the prime a² + ac + c². Reshuffling preserves the number of marked cells in each 500,000-wide band.", 12.6, MUTED)
    fig.savefig(OUTPUT, dpi=200, facecolor=BG)
    plt.close(fig)


if __name__ == "__main__":
    ctx.threads = 1
    with_grid_fonts(draw)
