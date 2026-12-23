"""Draw the matching windows with the viewer's own prime flags."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
from flint import ctx, fmpz

from grid_companion_powers import viewer_sieve
from grid_octic import GRID, R, WIDTH, value
from grid_octic_layers import END, LAYERS, PERIOD, pixel
from grid_proth_patterns import AMBER, BG, DARK, GREEN, MUTED, TEAL, WHITE
from grid_record_ternary_view import with_grid_fonts

OUTPUT = GRID.with_name("Eight aligned primes in Prime Grid.png")
BASE = 71_472_337
EXCLUDED = 516_890_595
ROWS, COLS = 11, 21
CROSSHAIR = "#574987"


def windows():
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    row = source[source.index("function sieveRow("):source.index("const centerComposite")]
    first = BASE+(ROWS//2)*WIDTH+COLS//2
    raw = viewer_sieve(END, row+f"""
        for(let layer=0;layer<{LAYERS};layer++){{
            const high={first}+layer*{PERIOD};
            for(let i=0;i<{ROWS};i++)
                process.stdout.write(primeProgression(high-i*{WIDTH},{COLS},1));
        }}
    """)
    grid = np.frombuffer(raw, np.uint8).reshape(LAYERS, ROWS, COLS)
    for (layer, y, x), flag in np.ndenumerate(grid):
        n = first+layer*PERIOD-y*WIDTH-x
        assert bool(flag) == bool(fmpz(n).is_prime())
    assert np.all(grid[:, ROWS//2, COLS//2])
    assert pixel(BASE) == (8874, 14202)
    p = BASE+PERIOD
    assert p == 606_229_777 and value(EXCLUDED*pow(2, R, p)) % p == 0
    return grid


def draw(fonts):
    fig = plt.figure(figsize=(16, 10), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1600), ylim=(1000, 0))
    ax.set_axis_off()

    def text(x, y, msg, size=14, color=WHITE, bold=False, align="left"):
        ax.text(x, y, msg, ha=align, va="center", fontsize=size,
                fontproperties=fonts[int(bold)], color=color)

    def box(x, y, width, height, color):
        ax.add_patch(Rectangle((x, y), width, height, facecolor=color, linewidth=0))

    text(64, 61, "Eight primes at the same grid position", 29, WHITE, True)
    text(65, 119, "Start at pixel (8,874, 14,202). Each new layer adds 534,757,440 to every value, a shift of 16,320 row widths.", 15, MUTED)
    for layer, grid in enumerate(windows()):
        left = 65+377*(layer % 4)
        top = 176+259*(layer//4)
        for (row, col), flag in np.ndenumerate(grid):
            center = (row, col) == (ROWS//2, COLS//2)
            color = TEAL if flag else DARK
            if center:
                color = GREEN
            elif not flag and (row == ROWS//2 or col == COLS//2):
                color = CROSSHAIR
            box(left+16*col, top+16*row, 14, 14, color)
        text(left+167, top+204, f"{BASE+layer*PERIOD:,}", 16,
             AMBER if layer == 1 else WHITE, True, "center")
    for x, shade, name in [(65, GREEN, "Prime on every layer"), (347, TEAL, "Other prime"),
                           (548, DARK, "Composite"), (735, CROSSHAIR, "Crosshairs")]:
        box(x, 704, 16, 16, shade)
        text(x+26, 712, name, 12.5)
    text(1531, 712, "38 eligible positions matched on all eight layers", 14, GREEN, True, "right")
    box(65, 759, 1466, 1, "#395069")
    text(65, 815, "606,229,777 divides the candidate at grid label 516,890,595", 21, AMBER, True)
    text(65, 876, "The extended screen ruled out 567,836 more candidates. The 38 complete matches supplied eight of their smallest divisors.", 14.7)
    text(65, 928, "5,504,563 candidates with over 100 million digits passed this screen. Their primality is still unknown.", 14.7, MUTED)
    fig.savefig(OUTPUT, dpi=240, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with_grid_fonts(draw)
