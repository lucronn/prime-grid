"""Show the sixteen magnified windows as computed by Prime Grid itself."""
from flint import ctx, fmpz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
import numpy as np

from grid_proth_patterns import BG, DARK, GREEN, MUTED, TEAL, WHITE
from grid_record_pixels import GRID, LAST, WIDTH, viewer_rows
from grid_record_ternary_view import with_grid_fonts
from grid_straight_runs import RECORD, direction, pixel

OUTPUT = GRID.with_name("16 equally spaced primes.png")
LENGTH, FIRST, GAP = RECORD
ROWS, COLS = 9, 23
CENTERS = [FIRST+i*GAP for i in range(LENGTH)]
CROSS = "#4d4278"


def windows():
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    raw = viewer_rows(f"""
        const both=true, W={WIDTH}, C=(W-1)/2;
        {mapping}
        for(const n of {CENTERS}) {{
            const x=(last-n)%W, y=Math.floor((last-n)/W);
            for(let j=-{ROWS//2};j<={ROWS//2};j++) {{
                for(let i=-{COLS//2};i<={COLS//2};i++) {{
                    const value=n-i-W*j;
                    if(numberAt(x+i,y+j)!==value || numberAt(2*C-x-i,2*C-y-j)!==value)
                        throw Error("Pixel mismatch");
                }}
                process.stdout.write(primeProgression(n+{COLS//2}-W*j,{COLS},1));
            }}
        }}
    """)
    bits = np.frombuffer(raw, np.uint8).reshape(LENGTH, ROWS, COLS)
    for (i, y, x), flag in np.ndenumerate(bits):
        n = CENTERS[i]+(ROWS//2-y)*WIDTH+COLS//2-x
        assert 1 <= n <= LAST and int(fmpz(n).is_prime()) == flag
    assert np.all(bits[:, ROWS//2, COLS//2])
    assert np.count_nonzero(np.all(bits, axis=0)) == 1
    return bits


def draw(fonts):
    flags = windows()
    fig = plt.figure(figsize=(16, 13), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1600), ylim=(1300, 0))
    ax.set_axis_off()

    def label(x, y, message, size=14, color=WHITE, bold=False, align="left"):
        ax.text(x, y, message, fontsize=size, color=color, fontproperties=fonts[int(bold)],
                ha=align, va="center")

    def box(x, y, w, h, color):
        ax.add_patch(Rectangle((x, y), w, h, linewidth=0, facecolor=color))

    dx, dy = direction(GAP)
    label(60, 64, "16 equally spaced primes", 31, WHITE, True)
    label(63, 128, f"Start at {FIRST:,}. Move {dx} pixels left and {dy} up.", 17)
    label(63, 174, f"Each step adds {GAP:,} = 2 × 3 × 5 × 7 × 11 × 13 × 17 × 19.", 15, MUTED)
    label(63, 226, "This is the longest straight run in one half of Prime Grid.", 15)
    label(63, 261, "In the lower half, move right and down to visit the same primes.", 15, MUTED)

    # Equal horizontal and vertical scale preserves the real slope of the line.
    xy = np.array([pixel(n) for n in CENTERS])
    x, y = ((xy-xy[-1]) * (490/(xy[0, 0]-xy[-1, 0]))).T
    x, y = x+1000, y+49
    ax.plot(x, y, lw=1.8, color="#527836")
    ax.scatter(x, y, s=78, color=GREEN, edgecolors=BG, linewidths=1.8, zorder=4)
    label(x[-1]+23, y[-1]-3, f"End    {CENTERS[-1]:,}", 14, GREEN, True)
    label(x[0]-27, y[0]+4, f"Start    {FIRST:,}", 14, GREEN, True, "right")
    box(62, 317, 1476, 1.4, "#33485f")
    label(62, 366, "Magnified stops", 19, WHITE, True)
    label(311, 367, "Read left to right, then down.", 14, MUTED)
    for x, name, color in ((782, "All 16 overlap", GREEN), (1004, "Other prime", TEAL),
                            (1196, "Composite", DARK), (1370, "Crosshairs", CROSS)):
        box(x, 357, 17, 17, color)
        label(x+27, 366, name, 13)
    pitch = 14
    tile = np.ones((10, 10), np.uint8)
    tile[-1, :] = tile[:, -1] = 0
    palette = ListedColormap([BG, DARK, CROSS, TEAL, GREEN])
    for index, window in enumerate(flags):
        row, col = divmod(index, 4)
        x, y = 63+384*col, 453+207*row
        value = CENTERS[index]
        px, py = pixel(value)
        label(x, y-29, f"{value:,}", 16, WHITE, True)
        label(x+COLS*pitch-1, y-28, f"({px:,}, {py:,})", 12, MUTED, False, "right")
        codes = np.ones_like(window)
        codes[ROWS//2, :] = codes[:, COLS//2] = 2
        codes[window > 0] = 3
        codes[ROWS//2, COLS//2] = 4
        ax.imshow(np.kron(codes, tile), extent=(x, x+COLS*pitch, y+ROWS*pitch, y),
                  cmap=palette, vmin=0, vmax=4, interpolation="nearest", aspect="auto")
    label(63, 1252, "Coordinates are (column, row) from the upper left, starting at zero.", 13, MUTED)
    label(1537, 1252, "In Prime Grid, select “Trace 16 primes” to step through the run.", 13, WHITE, False, "right")
    fig.savefig(OUTPUT, dpi=240, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with_grid_fonts(draw)
