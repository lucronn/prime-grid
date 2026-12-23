"""Plot two repeated 65-column windows before and after earlier exclusions."""

from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
import numpy as np

from grid_aurif_pixels import build, pixels
from grid_aurif_stripes import Q
from grid_aurif_tower import first_columns, initial_mask, label
from grid_proth_patterns import AMBER, BG, DARK, GREEN, MUTED, TEAL, WHITE
from grid_record_ternary_view import with_grid_fonts
from mersenne_grid_selection import GRID

OUTPUT = GRID.with_name("Prime Grid diagonal 25918751.png")
FIRST = 132_925
HEIGHT = 24


def windows():
    primes = pixels()
    index = int(np.searchsorted(primes, Q))
    assert primes[index] == Q
    starts = np.fromiter(first_columns(), dtype=np.int32)
    shifts = np.array([(5**u).bit_length()-1 for u in range(6)], dtype=np.int32)
    mask = initial_mask(starts)
    stats = np.zeros((index+1, 4), dtype=np.uint64)
    a = np.arange(FIRST, FIRST+130, dtype=np.int32)[None, :]
    rows = np.arange(HEIGHT, dtype=np.int32)[:, None]
    cols = a - starts[rows]
    assert 0 <= cols.min() and cols.max() < 512
    with TemporaryDirectory() as folder:
        apply = build(folder)
        apply(primes, index, starts, shifts, mask, stats)
        before = mask[rows, cols]
        apply(primes[index:], 1, starts, shifts, mask, stats[index:])
        after = mask[rows, cols]
    assert stats[index, 2:].tolist() == [113694, 113746]
    bands = (a - 3*(rows+5)) % 65
    codes = np.zeros_like(bands, dtype=np.uint8)
    codes[np.isin(bands, [21, 47])] = 1
    codes[np.isin(bands, [8, 60])] = 2
    for (row, col), value in np.ndenumerate(codes):
        t = pow(2, 625*(FIRST+col), Q)*pow(5, 625*(row+5)+312, Q) % Q
        assert (label(t) % Q == 0) == (value == 1)
        assert (label(-t) % Q == 0) == (value == 2)
    assert np.array_equal(before ^ after, before & codes)
    assert np.array_equal(codes[:, :65], codes[:, 65:])
    assert np.array_equal(codes[1:, 3:], codes[:-1, :-3])
    return codes, before ^ after


def draw(fonts):
    codes, new = windows()
    fig = plt.figure(figsize=(16, 10.4), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1600), ylim=(1040, 0))
    ax.set_axis_off()

    def text(x, y, value, size=14, color=WHITE, bold=False, align="left"):
        ax.text(x, y, value, fontsize=size, color=color, fontproperties=fonts[int(bold)],
                ha=align, va="center")

    def box(x, y, w, h, color):
        ax.add_patch(Rectangle((x, y), w, h, facecolor=color, edgecolor="none"))

    text(82, 59, "One prime rules out 227,440 more candidates", 28, WHITE, True)
    text(84, 112, "Divisor   25,918,751", 16, GREEN, True)
    text(385, 112, "Move three columns right and one row down to follow a diagonal.", 15, MUTED)
    for x, color, word in [(1085, TEAL, "Positive T"), (1305, AMBER, "Negative T")]:
        box(x, 168, 17, 17, color)
        text(x+28, 176, word, 14)
    text(84, 176, "Every multiple in this window", 18, WHITE, True)
    text(84, 595, "New eliminations after earlier checks", 18, WHITE, True)
    text(1514, 595, f"{np.count_nonzero(new):,} of {np.count_nonzero(codes):,} matches are new",
         14, GREEN, True, "right")
    pitch = 11
    left = 84
    tile = np.ones((10, 10), np.uint8)
    tile[-1, :] = tile[:, -1] = 0
    for top, data in [(217, codes), (636, new)]:
        bottom = top+pitch*HEIGHT
        ax.imshow(np.kron(data+1, tile), origin="upper", extent=(left, left+1430, bottom, top),
                  cmap=ListedColormap([BG, DARK, TEAL, AMBER]), vmin=0, vmax=3,
                  aspect="auto", interpolation="nearest")
        box(left+714, top-7, 1.5, bottom-top+14, MUTED)
        for j in (0, 5, 10, 15, 20, 23):
            text(left-13, top+pitch*(j+0.5), str(5+j), 11.5, MUTED, align="right")
        text(26, top+pitch*12, "b", 15, bold=True)
        for j in (0, 26, 52, 65, 78, 104, 129):
            text(left+pitch*(j+0.5), bottom+27, f"{FIRST+j:,}", 11.5, MUTED, align="center")
        text(1547, bottom+27, "a", 15, bold=True)
    text(84, 995, "The pattern repeats every 65 columns.", 15, WHITE, True)
    text(651, 995, "Remainder of a − 3b modulo 65", 14, MUTED)
    text(1090, 995, "21 or 47", 15, TEAL, True)
    text(1336, 995, "8 or 60", 15, AMBER, True)
    fig.savefig(OUTPUT, dpi=240, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with_grid_fonts(draw)
