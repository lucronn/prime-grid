"""Show the modulo-11 obstruction on the first vertical ten-prime track."""
from flint import ctx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

from grid_proth_patterns import AMBER, BG, DARK, GREEN, MUTED, TEAL, WHITE
from grid_record_ternary_view import with_grid_fonts
from grid_reciprocal_ten import GRID, MOVES, read_pixels, tracks


OUTPUT = GRID.with_name("Ten primes on a line.png")


def draw(fonts):
    lines, flags, blocked = read_pixels(tracks())
    vertical = [i for i, (_, _, slope, _) in enumerate(lines) if slope == 0]
    index = vertical[0]
    anchor, span, _, primes = lines[index]
    remainders = (np.array(primes) + MOVES[:, None]) % 11
    assert anchor % 11 == 0 and span % 11 != 0 and min(primes)+min(MOVES) > 11
    assert np.array_equal(remainders == 0, blocked[index])
    assert sorted(remainders[MOVES == 0].ravel()) == list(range(1, 11))

    width, height = 1920, 1210
    fig = plt.figure(figsize=(width/100, height/100), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, width), ylim=(height, 0))
    ax.set_axis_off()

    def text(x, y, value, size=14, color=WHITE, bold=False, align="left"):
        ax.text(x, y, value, fontsize=size, color=color, ha=align, va="center",
                fontproperties=fonts[int(bold)])

    def box(x, y, w, h, color):
        ax.add_patch(Rectangle((x, y), w, h, color=color, linewidth=0))

    left, right = 60, width-60
    text(left, 57, "Ten primes on a line", 33, WHITE, True)
    text(right, 57, "n = A + T / d + shift", 25, WHITE, True, "right")
    text(left, 113, f"Prime Grid has {len(vertical)} vertical and {len(lines)-len(vertical)} diagonal "
          "lines of this form. These ten primes share a column.", 16, MUTED)
    text(right, 113, f"A = {anchor:,}      T = {span:,}", 16, MUTED, align="right")

    legend = [(left, GREEN, "Prime at shift 0"), (325, TEAL, "Nearby prime"),
              (560, AMBER, "Multiple of 11"), (794, DARK, "Other composite")]
    for x, color, label in legend:
        box(x, 159, 20, 20, color)
        text(x+31, 169, label, 14)
    text(right, 169, "Each nonzero shift shown creates exactly one multiple of 11.",
         14, MUTED, align="right")

    start, pitch = 204, 155
    columns = [start+(j+0.5)*pitch for j in range(len(primes))]
    text(left, 238, "Divisor d", 14, MUTED, True)
    text(left, 277, "n at shift 0", 14, GREEN, True)
    for d, (x, prime) in enumerate(zip(columns, primes, strict=True), 1):
        text(x, 238, d, 16, WHITE, True, "center")
        text(x, 277, f"{prime:,}", 13, GREEN, True, "center")
    box(left, 309, right-left, 2, "#425770")
    text(left+56, 343, "Shift", 14, MUTED, True, "center")
    text(right-43, 343, "Primes", 14, MUTED, True, "center")
    text(start+5*pitch, 343, "Remainder after division by 11", 15, WHITE, True, "center")
    for i, move in enumerate(MOVES):
        y = 399+65*i
        offset = f"{move:+d}".replace("-", "−") if move else "0"
        text(left+56, y, offset, 17, GREEN if move == 0 else WHITE, True, "center")
        for j, x in enumerate(columns):
            color = DARK
            if move == 0:
                color = GREEN
            elif blocked[index, i, j]:
                color = AMBER
            elif flags[index, i, j]:
                color = TEAL
            box(x-pitch/2+3, y-29.5, pitch-6, 59, color)
            text(x, y, remainders[i, j], 19, MUTED if color == DARK else BG,
                 color != DARK, "center")
        count = int(flags[index, i].sum())
        text(right-43, y, count, 18, GREEN if move == 0 else WHITE, True, "center")

    box(left, 1100, right-left, 2, "#425770")
    text(left, 1151, "T / d covers all ten nonzero remainders.", 18, AMBER, True)
    text(right, 1151, "For all ten numbers to be prime, A + shift must be divisible by 11.",
         18, WHITE, True, "right")
    fig.savefig(OUTPUT, dpi=200, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    ctx.threads = 1
    with_grid_fonts(draw)
