"""Magnify nine Prime Grid locations and count aligned hits at every offset."""
from math import gcd, isqrt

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

OUTPUT = GRID.with_name("Nine primes in a lattice.png")
ROWS, COLS = 13, 23
ACROSS = 8456 + 112 * WIDTH
DOWN = 7680 * WIDTH
CENTERS = [277_238_417 - i * ACROSS - j * DOWN
           for j in range(-1, 2) for i in range(-1, 2)]


def pixel(n):
    y, x = divmod(LAST - n, WIDTH)
    return x, y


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
                        throw Error("Mirror mismatch");
                }}
                process.stdout.write(primeProgression(n+{COLS//2}-W*j,{COLS},1));
            }}
        }}
    """)
    flags = np.frombuffer(raw, np.uint8).reshape(9, ROWS, COLS)
    assert (ACROSS, DOWN) == (3_678_360, 251_650_560)
    for k, n in enumerate(CENTERS):
        j, i = divmod(k, 3)
        assert pixel(n) == (11_098 + 8456 * i, 130 + 112 * i + 7680 * j)
        assert n % 120 == 17 and n % 1057 == 1 and n < 1057**3
        assert pow(2, n-1, n) == 1
        assert all(gcd(pow(2, (n-1)//p, n)-1, n) == 1 for p in (7, 151))
        # A composite passing the order checks would have factors 1+1057u
        # and 1+1057v. The cubic bound gives uv < 1057 and u+v <= 1057.
        quotient, residue = divmod((n-1)//1057 - 1, 1057)
        discriminant = (residue+1)**2 - 4*quotient
        assert quotient == 0 or discriminant < 0 or isqrt(discriminant)**2 != discriminant
        for (row, col), flag in np.ndenumerate(flags[k]):
            num = n + (ROWS//2 - row) * WIDTH + COLS//2 - col
            assert 1 <= num <= LAST and fmpz(num).is_prime() == flag
    hits = flags.sum(axis=0)
    assert np.argwhere(hits >= 5).tolist() == [[1, 2], [6, 11]]
    assert hits[1, 2] == 5 and hits[6, 11] == 9
    print("Checked pixels, prime pixels, offsets by overlap", flags.size,
          flags.sum(), np.bincount(hits.ravel().astype(int)))
    return flags


def draw(fonts):
    flags = windows()
    fig = plt.figure(figsize=(16.5, 10.8), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1650), ylim=(1080, 0), aspect="equal")
    ax.set_axis_off()

    def label(x, y, message, size=14, color=WHITE, bold=False, align="left"):
        ax.text(x, y, message, fontsize=size, color=color, fontproperties=fonts[int(bold)],
                ha=align, va="center")

    def box(x, y, w, h, color):
        ax.add_patch(Rectangle((x, y), w, h, linewidth=0, facecolor=color))

    def pixels(x, y, codes, pitch, colors):
        tile = np.ones((12, 12), np.uint8)
        tile[-1, :] = tile[:, -1] = 0
        ax.imshow(np.kron(codes, tile), extent=(x, x+COLS*pitch, y+ROWS*pitch, y),
                  cmap=ListedColormap(colors), vmin=0, vmax=len(colors)-1,
                  interpolation="nearest", aspect="equal")

    label(55, 57, "Nine primes on one lattice", 31, WHITE, True)
    label(57, 112, "Of 299 offsets, only the center is prime in all nine windows.", 16, MUTED)
    for x, name, color in ((980, "All nine match", GREEN), (1210, "Other prime", TEAL),
                           (1420, "Composite", DARK)):
        box(x, 76, 20, 20, color)
        label(x+32, 86, name, 14)
    box(57, 157, 1540, 1.5, "#33485f")

    # One common scale preserves both the true slope and the upper half's aspect.
    label(57, 203, "Upper half of Prime Grid", 18, WHITE, True)
    left, top, span = 131, 271, 431
    scale = span / WIDTH
    height = (WIDTH // 2) * scale
    box(left, top, span, height, "#0e2136")
    for i in range(1, 8):
        box(left + span*i/8, top, 1, height, "#1b3149")
    for j in range(1, 4):
        box(left, top + span*j/8, span, 1, "#1b3149")
    xy = np.array([pixel(n) for n in CENTERS]).reshape(3, 3, 2)
    plot = xy * scale + (left, top)
    for i in range(3):
        label(plot[0, i, 0], 245, f"{xy[0, i, 0]:,}", 11, MUTED, align="center")
        label(left-15, plot[i, 1, 1], f"{xy[i, 1, 1]:,}", 11, MUTED, align="right")
        for line in (plot[i], plot[:, i]):
            ax.plot(*line.T, lw=1.6, color="#799d49")
    ax.scatter(*plot.reshape(-1, 2).T, s=95, color=GREEN, edgecolors=BG, linewidths=1.7, zorder=4)
    label(57, 538, "Across", 14, WHITE, True)
    label(157, 538, "8,456 pixels right and 112 down", 14, MUTED)
    label(57, 574, "Down", 14, WHITE, True)
    label(157, 574, "7,680 pixels", 14, MUTED)

    label(57, 650, "Prime counts after alignment", 18, WHITE, True)
    hits = flags.sum(axis=0)
    palette = [BG, DARK, "#22485a", "#286172", "#207c83", "#31b2ab", TEAL, GREEN]
    codes = np.where(hits == 9, 7, hits + 1).astype(np.uint8)
    pixels(57, 694, codes, 22, palette)
    for (row, col), count in np.ndenumerate(hits):
        if count:
            label(67 + 22*col, 704 + 22*row, str(count), 10,
                  BG if count >= 4 else WHITE, True, "center")
    label(57, 1015, "Five primes overlap 9 pixels left and 5 up.", 14, MUTED)

    label(635, 203, "23 × 13 windows", 18, WHITE, True)
    label(1597, 203, "Columns and rows start at zero in the upper left.", 13, MUTED, align="right")
    for k, window in enumerate(flags):
        row, col = divmod(k, 3)
        x, y = 635 + 332*col, 300 + 273*row
        px, py = pixel(CENTERS[k])
        label(x, y-34, f"{CENTERS[k]:,}", 16, WHITE, True)
        label(x+COLS*13-1, y-33, f"({px:,}, {py:,})", 12, MUTED, align="right")
        codes = window + 1
        codes[ROWS//2, COLS//2] = 3
        pixels(x, y, codes, 13, [BG, DARK, TEAL, GREEN])

    fig.savefig(OUTPUT, dpi=240, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with_grid_fonts(draw)
