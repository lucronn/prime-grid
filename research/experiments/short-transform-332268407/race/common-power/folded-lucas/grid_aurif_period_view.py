"""Show a square of adjacent sites in the verified period-979 lattice."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
import numpy as np

from grid_aurif_lattice import Q
from grid_aurif_lcm import survivor_mask
from grid_aurif_tower import ROWS, WIDTH, first_columns, label
from grid_proth_patterns import AMBER, BG, DARK, GREEN, MUTED, TEAL, WHITE
from grid_record_ternary_view import with_grid_fonts
from mersenne_grid_selection import GRID

OUTPUT = GRID.with_name("Prime Grid diagonal 2888050001.png")
SIZE = 28


def window():
    v, u = np.indices((SIZE, SIZE))
    a = 133020-140*u-113*v
    b = 36+57*u+53*v
    assert 140*53-113*57 == 979
    assert np.array_equal(a-119*(2*b+1), 979*(127-14*u-13*v))
    row = b-ROWS.start
    assert 0 <= row.min() and row.max() < len(ROWS)
    col = a-np.array(list(first_columns()))[row]
    assert 0 <= col.min() and col.max() < WIDTH

    signs = np.array([0, 1, -1, -1, 1])[(3-u+v) % 5]*(1-2*(v%2))
    raw = np.where(signs < 0, 2, signs)
    assert np.array_equal(raw[:, 5:], raw[:, :-5])
    assert np.array_equal(raw[10:], raw[:-10])
    for (j, i), bit in np.ndenumerate(raw):
        t = pow(2, 625*int(a[j, i]), Q)*pow(5, 625*int(b[j, i])+312, Q) % Q
        assert (label(t) % Q == 0) == (bit == 1)
        assert (label(-t) % Q == 0) == (bit == 2)
    new = raw & survivor_mask()[row, col]
    assert np.bincount(raw.ravel()).tolist() == [156, 313, 315]
    assert np.bincount(new.ravel()).tolist() == [554, 123, 107]
    return raw, new


def draw(fonts):
    raw, new = window()
    fig = plt.figure(figsize=(16, 10.7), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1600), ylim=(1070, 0))
    ax.set_axis_off()

    def text(x, y, message, size=14, color=WHITE, bold=False, align="left"):
        ax.text(x, y, message, fontproperties=fonts[int(bold)], fontsize=size,
                color=color, ha=align, va="center")

    def box(x, y, width, height, color):
        ax.add_patch(Rectangle((x, y), width, height, facecolor=color, edgecolor="none"))

    text(72, 59, "A repeating diagonal eliminates 2,651 candidates", 28, WHITE, True)
    text(74, 113, "Divisor    2,888,050,001", 16, GREEN, True)
    text(414, 113, "The sign repeats every 5 columns and every 10 rows in this view.", 15, MUTED)
    for x, color, caption in [(77, TEAL, "Positive T"), (266, AMBER, "Negative T"),
                               (469, DARK, "Neither sign"), (897, GREEN, "New exclusion")]:
        box(x, 160, 17, 17, color)
        text(x+29, 168, caption, 13.5)
    text(75, 226, "628 multiples in this window", 18, WHITE, True)
    text(894, 226, "230 survived the earlier screen", 18, WHITE, True)

    pitch, top = 22, 265
    tile = np.ones((16, 16), dtype=np.uint8)
    tile[-1, :] = tile[:, -1] = 0
    for x, pattern, palette in [(75, raw, [BG, DARK, TEAL, AMBER]),
                                (895, (new > 0).astype(int), [BG, DARK, GREEN])]:
        edge = x+pitch*SIZE
        bottom = top+pitch*SIZE
        ax.imshow(np.kron(pattern+1, tile), extent=(x, edge, bottom, top), origin="upper",
                  cmap=ListedColormap(palette), vmin=0, vmax=len(palette)-1,
                  aspect="auto", interpolation="nearest")
        for tick in (0, 5, 10, 15, 20, 25, 27):
            text(x-13, top+pitch*(tick+.5), str(tick), 11, MUTED, align="right")
            text(x+pitch*(tick+.5), bottom+22, str(tick), 11, MUTED, align="center")
        text(x-30, top-14, "v", 13, WHITE, True)
        text(edge+20, bottom+22, "u", 13, WHITE, True)
    box(75, 938, 1436, 1, DARK)
    text(75, 976, "Grid origin", 14, WHITE, True)
    text(75, 1016, "a = 133,020     b = 36", 14, MUTED)
    text(534, 976, "One column right", 14, WHITE, True)
    text(534, 1016, "Subtract 140 from a and add 57 to b.", 14, MUTED)
    text(1061, 976, "One row down", 14, WHITE, True)
    text(1061, 1016, "Subtract 113 from a and add 53 to b.", 14, MUTED)
    fig.savefig(OUTPUT, dpi=240, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    with_grid_fonts(draw)
