"""Draw exact windows of the two-row diagonal, with independently verified pixels."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
from flint import ctx, fmpz

from grid_octic import GRID, LAST, WIDTH, viewer_rows
from grid_octic_strips import STRIDE
from grid_proth_patterns import BG, DARK, GREEN, MUTED, TEAL, WHITE, AMBER
from grid_record_ternary_view import with_grid_fonts

OUTPUT = GRID.with_name("Five prime pairs in Prime Grid.png")


def window(first, length, margin_x, margin_y):
    cols = 2*margin_x+7+14*(length-1)
    rows = 2*margin_y+1+2*(length-1)
    y, x = divmod(LAST-first, WIDTH)
    x0, y0 = x-6-margin_x, y-2*(length-1)-margin_y
    assert 0 <= x0 <= WIDTH-cols and 0 <= y0 and y0+rows <= WIDTH//2
    top = LAST-y0*WIDTH-x0
    raw = viewer_rows(f"""
        for(let y=0;y<{rows};y++)
            process.stdout.write(primeProgression({top}-y*{WIDTH},{cols},1));
    """)
    grid = np.frombuffer(raw, np.uint8).copy().reshape(rows, cols)
    for (row, col), flag in np.ndenumerate(grid):
        assert bool(fmpz(top-row*WIDTH-col).is_prime()) == bool(flag)
    for k in range(length):
        row = rows-1-margin_y-2*k
        left = margin_x+14*k
        assert top-row*WIDTH-left == first+k*STRIDE+6
        assert grid[row, left] == grid[row, left+6] == 1
        grid[row, left] = grid[row, left+6] = 2
    return grid


def draw(fonts):
    fig = plt.figure(figsize=(16, 11), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1600), ylim=(1100, 0))
    ax.set_axis_off()

    def text(x, y, message, size=14, color=WHITE, bold=False, align="left"):
        ax.text(x, y, message, ha=align, va="center", color=color, fontsize=size,
                fontproperties=fonts[int(bold)])

    def box(x, y, width, height, color):
        ax.add_patch(Rectangle((x, y), width, height, facecolor=color, linewidth=0))

    def mosaic(data, x, y, pitch):
        for (i, j), cell in np.ndenumerate(data):
            box(x+pitch*j, y+pitch*i, pitch-2, pitch-2, [DARK, TEAL, GREEN][cell])
        for i, j in np.argwhere(data == 2)[::2]:
            for k in range(1, 6):
                box(x+pitch*(j+k)+pitch/2-3, y+pitch*i+pitch/2-3, 4, 4, GREEN)

    text(70, 59, "Five prime pairs on one diagonal", 28, WHITE, True)
    text(70, 113, "Start at 258,949,297. Its partner is six pixels to the left. Move both points 14 pixels right and two rows up.", 15, MUTED)
    mosaic(window(258949297, 5, 5, 2), 70, 165, 20)
    for x, shade, label in [(70, DARK, "Composite"), (254, TEAL, "Other prime"), (459, GREEN, "Matched primes")]:
        box(x, 452, 18, 18, shade)
        text(x+29, 461, label, 13)
    text(1530, 461, "This ten-prime run ruled out two candidates.", 14, GREEN, True, "right")
    box(70, 508, 1460, 1, "#344d68")

    text(70, 564, "A shorter run ruled out 383", 21, WHITE, True)
    text(70, 610, "The same spacing at smaller divisors reaches more candidates.", 13.8, MUTED)
    mosaic(window(1104241, 3, 3, 2), 70, 655, 18)
    text(70, 857, "Start at 1,104,241 in the upper half of the grid.", 13, MUTED)
    text(892, 659, "Right pixel", 13.4, MUTED, True)
    text(1100, 659, "Left pixel", 13.4, MUTED, True)
    text(1530, 659, "New exclusions", 13.4, MUTED, True, "right")
    for i, hits in enumerate((133, 128, 122)):
        y = 714+54*i
        value = 1104241+STRIDE*i
        text(892, y, f"{value:,}", 15, GREEN)
        text(1100, y, f"{value+6:,}", 15, GREEN)
        text(1530, y, str(hits), 15, WHITE, True, "right")
    box(70, 904, 1460, 1, "#344d68")
    text(70, 961, "The full screen eliminated 2,730,629 additional candidates", 20, AMBER, True)
    text(70, 1018, "Across both divisor classes, 6,072,399 candidates passed the screen through 536,838,145. Their primality is still open.", 14, MUTED)
    fig.savefig(OUTPUT, dpi=240, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with_grid_fonts(draw)
