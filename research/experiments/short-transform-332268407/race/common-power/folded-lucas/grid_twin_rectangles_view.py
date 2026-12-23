"""Render the 16 paired neighborhoods and the original positions of the 32 primes."""
import matplotlib
matplotlib.use("Agg")
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt
import numpy as np

from grid_proth_patterns import BG, WHITE, MUTED, DARK, TEAL, PURPLE, GREEN
from grid_record_ternary_view import with_grid_fonts
from grid_twin_rectangles import A, B, GRID, HEIGHT, LAST, WIDTH, TILE, RADIUS, windows

OUTPUT = GRID.with_name("Two matching prime rectangles.png")


def draw(fonts):
    first, second = windows()
    codes = first.astype(int) + 2*second
    assert (codes[:, :, RADIUS, RADIUS] == 3).all()
    assert (codes == 3).sum() == 26
    width, height = 1800, 1220
    fig = plt.figure(figsize=(width/100, height/100), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, width), ylim=(height, 0))
    ax.set_axis_off()

    def text(x, y, title, size=14, color=WHITE, bold=False, align="left"):
        ax.text(x, y, title, ha=align, va="center", fontsize=size, color=color,
                fontproperties=fonts[int(bold)])

    def box(x, y, w, h, color):
        ax.add_patch(Rectangle((x, y), w, h, facecolor=color, linewidth=0))

    def tile(x, y, data):
        grid = np.zeros((TILE*3-1, TILE*3-1), int)
        for sy in range(2):
            for sx in range(2):
                grid[sy::3, sx::3] = data+1
        edge = grid.shape[0]*4
        ax.imshow(grid, extent=(x, x+edge, y+edge, y), interpolation="nearest",
                  cmap=ListedColormap([BG, DARK, TEAL, PURPLE, GREEN]), vmin=0, vmax=4)
        ax.add_patch(Rectangle((x+68, y+68), 16, 16, fill=False, edgecolor=GREEN, linewidth=1.2))

    text(62, 61, "Two matching rectangles of primes", 32, bold=True)
    text(1732, 64, "16 of 16 pairs", 26, GREEN, True, "right")
    text(63, 119, "Move rectangle A 11,688 pixels right and 454 up. Each prime lands on a prime 14,864,530 higher.", 17, MUTED)
    box(62, 162, 1670, 1.5, "#324860")
    for x, label, color in [(65, "A only", TEAL), (236, "B only", PURPLE), (406, "Both prime", GREEN),
                            (627, "Neither", DARK)]:
        box(x, 201, 18, 18, color)
        text(x+30, 210, label, 14.5)
    for (j, i), prime in np.ndenumerate(A):
        x, y = 70+213*i, 260+235*j
        tile(x, y, codes[j, i])
        text(x+76, y+177, f"{prime:,}", 14, TEAL, True, "center")
        text(x+76, y+202, f"{B[j,i]:,}", 14, PURPLE, True, "center")

    right = 957
    text(right, 210, "Positions in the upper half", 18, bold=True)
    top, scale = 260, 770/WIDTH
    box(right, top, WIDTH*scale, HEIGHT*scale, "#101f30")
    for i in range(1, 8):
        box(right+i*WIDTH*scale/8, top, 1, HEIGHT*scale, "#21364c")
    for j in range(1, 4):
        box(right, top+j*HEIGHT*scale/4, WIDTH*scale, 1, "#21364c")
    for values, color, name in [(A, TEAL, "A"), (B, PURPLE, "B")]:
        row, col = np.divmod(LAST-values, WIDTH)
        x = right+scale*col
        y = top+scale*row
        text(x[0, 0], y[0, 0]-31, name, 17, color, True, "center")
        for i in range(4):
            ax.plot(x[i], y[i], color=color, alpha=.48, linewidth=1.1)
            ax.plot(x[:, i], y[:, i], color=color, alpha=.48, linewidth=1.1)
        ax.scatter(x, y, s=73, marker="s", color=color, zorder=3, linewidth=0)
    text(right+385, top+68, "4,620 pixels across  ·  2,886 pixels down", 16, WHITE, True, "center")
    text(right+385, top+104, "The lower half shows the same numbers in reverse.", 14, MUTED, align="center")

    text(right, 693, "Each tile overlays two 13 × 13 neighborhoods.", 15, bold=True)
    text(right, 732, "Every center matches. At any other offset, at most two pairs match.", 14, MUTED)
    box(right, 777, 770, 1.5, "#324860")
    text(right, 829, "Does the spacing predict another prime?", 19, bold=True)
    text(right, 879, "59,136,000 fresh pairs outside Prime Grid", 15, MUTED)
    for x, amount, label, color in [(right, "1.83×", "Raw match rate", WHITE),
                                    (right+385, "1.0008×", "After screening through 251", GREEN)]:
        text(x, 950, amount, 30, color, True)
        text(x, 997, label, 14, color)
    text(right, 1062, "Each rate is relative to random pairing within local groups.", 14, MUTED)
    text(right, 1112, "After screening, random pairing predicts 258,608 overlaps.", 14.5)
    text(right, 1152, "We found 258,806, just 0.76 standard deviations higher.", 14.5)
    fig.savefig(OUTPUT, dpi=200, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    with_grid_fonts(draw)
