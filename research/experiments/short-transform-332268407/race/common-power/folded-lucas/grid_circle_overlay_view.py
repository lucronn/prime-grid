"""Draw two diagonal shifts and a verified six-prime witness in the viewer's palette."""
from struct import iter_unpack

from flint import arb, ctx, fmpz
import matplotlib
matplotlib.use("Agg")
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt
import numpy as np

from grid_circle_overlay import (BEST, END, PAIR_FILE, SHIFT, STEPS, diagonal, extensions,
                                 remaining_mask)
from grid_companion_powers import viewer_sieve
from grid_octic import GRID, LAST, WIDTH
from grid_proth_patterns import AMBER, BG, DARK, GREEN, MUTED, PURPLE, TEAL, WHITE
from grid_record_ternary_view import with_grid_fonts
from proth_eta import EXPONENT

OUTPUT = GRID.with_name("Six matching primes on the diagonal.png")
BASE = 49_202_117
INDEX = 28_220_470
ROWS, COLS = 11, 25
MOVES = (0, BEST, STEPS)


def windows():
    assert (INDEX, BASE+SHIFT) in set(iter_unpack("<IQ", PAIR_FILE.read_bytes()))
    log_n = (EXPONENT*arb(2).log()+arb(2+3*INDEX).log())/arb(10).log()
    assert 100_000_007 < log_n < 100_000_008-arb("0.01")
    assert pow(2, EXPONENT, BASE+SHIFT) == 9_050_151_484
    assert 1+(2+3*INDEX)*9_050_151_484 == 44_465_853*(BASE+SHIFT)
    centers = [BASE+layer+step*(WIDTH+1) for layer in (0, SHIFT) for step in MOVES]
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    sieve = source[source.index("function sieveRow("):source.index("const centerComposite")]
    raw = viewer_sieve(END, sieve+f"""
        for(const n of {centers}) {{
            const top=n+{ROWS//2*WIDTH+COLS//2};
            for(let y=0;y<{ROWS};y++)
                process.stdout.write(primeProgression(top-y*{WIDTH},{COLS},1));
        }}
    """)
    masks = np.frombuffer(raw, np.uint8).reshape(6, ROWS, COLS)
    for (i, y, x), flag in np.ndenumerate(masks):
        n = centers[i]+(ROWS//2-y)*WIDTH+COLS//2-x
        assert fmpz(n).is_prime() == flag
    common = np.all(masks, axis=0)
    assert common.sum() == 1 and common[ROWS//2, COLS//2]
    return centers, masks


def draw(fonts):
    best, long = diagonal()
    totals = extensions()
    centers, masks = windows()
    fig = plt.figure(figsize=(16, 12.65), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1600), ylim=(1265, 0))
    ax.set_axis_off()

    def label(x, y, msg, size=14, color=WHITE, bold=False, align="left"):
        ax.text(x, y, msg, ha=align, va="center", fontsize=size,
                fontproperties=fonts[int(bold)], color=color)

    def box(x, y, width, height, color):
        ax.add_patch(Rectangle((x, y), width, height, facecolor=color, linewidth=0))

    def matrix(codes, left, top, pitch, colors):
        h, w = codes.shape
        # One gap per cell keeps isolated coincidences distinct after zooming.
        tile = np.ones((9, 9), np.uint8)
        tile[-1, :] = tile[:, -1] = 0
        data = np.kron(codes, tile)
        ax.imshow(data, extent=(left, left+w*pitch, top+h*pitch, top),
                  cmap=ListedColormap([BG, *colors]), vmin=0, vmax=len(colors),
                  aspect="auto", interpolation="nearest")

    label(62, 56, "Six primes line up across two grid layers", 28, WHITE, True)
    label(64, 109, "Start at 49,202,117 in Prime Grid. Move up and left by the same number of pixels on each axis.", 15, MUTED)
    for x, name, color in ((65, "Prime at all six centers", GREEN), (339, "Other prime", TEAL),
                           (532, "Composite", DARK), (704, "Crosshairs", "#574987")):
        box(x, 145, 16, 16, color)
        label(x+26, 153, name, 12.5)
    label(1534, 153, "The second layer adds 17,181,966,336 to each value.", 13, MUTED, False, "right")
    for i, (center, grid) in enumerate(zip(centers, masks)):
        row, col = divmod(i, 3)
        x = 64+col*504
        y = 241+row*276
        if row == 0:
            py, px = divmod(LAST-center, WIDTH)
            title = "Starting pixel" if not col else f"{MOVES[col]:,} pixels up and left"
            label(x, 206, title, 15, WHITE, True)
            label(x+446, 206, f"({px:,}, {py:,})", 13, MUTED, False, "right")
        codes = np.ones_like(grid)
        codes[ROWS//2, :] = codes[:, COLS//2] = 2
        codes[grid > 0] = 3
        codes[ROWS//2, COLS//2] = 4
        matrix(codes, x, y, 18, [DARK, "#574987", TEAL, GREEN])
        label(x+224, y+222, f"{center:,}", 17, AMBER if i == 3 else WHITE, True, "center")
    box(64, 780, 1472, 1, "#33485f")
    label(64, 827, "17,231,168,453 divides a 100,000,008-digit candidate", 21, AMBER, True)
    label(64, 875, "The extended sieve ruled out 6,289 candidates. The six-prime pattern accounted for one of those exclusions.", 15)
    label(64, 942, "2,310 pixels", 16, WHITE, True)
    label(746, 942, "115 prime pairs", 15, GREEN, True, "right")
    label(850, 942, "8,193 pixels", 16, WHITE, True)
    label(1535, 942, "51 prime pairs", 15, GREEN, True, "right")
    for x, code in ((64, best), (850, long)):
        matrix(code.reshape(21, 130)+1, x, 965, 5.25, [DARK, TEAL, PURPLE, GREEN])
    label(64, 1118, "Center diagonal", 14, WHITE, True)
    label(64, 1155, "Each panel compares the same 2,730 starts, read left to right and then down.", 13, MUTED)
    for x, name, color in ((877, "First only", TEAL), (1036, "Second only", PURPLE),
                           (1224, "Both prime", GREEN), (1400, "Neither", DARK)):
        box(x, 1126, 16, 16, color)
        label(x+26, 1134, name, 12.5)
    label(64, 1210, f"Across six more stretches combined, 2,310 pixels ranked first among 2,731 shifts with {totals.max()} pairs. The median was {np.median(totals):.0f}.",
          15, WHITE, True)
    fig.savefig(OUTPUT, dpi=240, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    remaining_mask()
    with_grid_fonts(draw)
