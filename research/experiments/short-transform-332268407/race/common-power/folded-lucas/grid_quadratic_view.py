"""Measure the seven-stop curve in Prime Grid and plot its held-out comparison."""
from flint import ctx, fmpz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
import numpy as np

from grid_proth_patterns import BG, DARK, GREEN, MUTED, TEAL, WHITE
from grid_quadratic_paths import EXTENSION, ranked_paths, screens, viewer_flags, compare
from grid_record_pixels import GRID, LAST, WIDTH, viewer_rows
from grid_record_ternary_view import with_grid_fonts
from grid_straight_runs import pixel
from grid_straight_view import CROSS

OUTPUT = GRID.with_name("Seven primes on a curve.png")
STEPS = range(15_660, 15_667)
CENTERS = [t*(t+1)+2141 for t in STEPS]
ROWS, COLS = 11, 19
RULE = "#33485f"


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
    flags = np.frombuffer(raw, np.uint8).reshape(len(STEPS), ROWS, COLS)
    for (i, y, x), flag in np.ndenumerate(flags):
        n = CENTERS[i]+(ROWS//2-y)*WIDTH+COLS//2-x
        assert 1 <= n <= LAST and int(fmpz(n).is_prime()) == flag
    assert np.all(flags[:, ROWS//2, COLS//2])
    assert np.count_nonzero(np.all(flags, axis=0)) == 1
    print("Verified pixels and common prime locations", flags.size, 1)
    return flags


def held_out():
    constants, _ = ranked_paths()
    t = np.arange(EXTENSION.start, EXTENSION.stop)[:, None, None]
    labels = t*(t+1)+constants
    assert labels.min() > LAST
    flags = viewer_flags(EXTENSION, constants)
    rows = [compare(flags, eligible, cutoff)
            for eligible, cutoff in zip(screens(labels), (251, 4096), strict=True)]
    assert [row.picks for row in rows] == [200_559, 143_276]
    assert all(row.hits == 103_179 for row in rows)
    return rows


def draw(fonts):
    flags = windows()
    scores = held_out()
    xy = np.array([pixel(n) for n in CENTERS])
    delta = np.diff(xy, axis=0)
    assert np.all(delta[:, 1] == -1) and np.all(np.diff(delta[:, 0]) == -2)
    assert np.array_equal(np.diff(CENTERS), WIDTH-delta[:, 0])
    offsets = xy[:, 0]-xy[0, 0]-1440*np.arange(len(STEPS))
    assert offsets.tolist() == [0, 5, 8, 9, 8, 5, 0]

    fig = plt.figure(figsize=(16.4, 11.7), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1640), ylim=(1170, 0))
    ax.set_axis_off()

    def label(x, y, message, size=14, color=WHITE, bold=False, align="left"):
        ax.text(x, y, message, fontsize=size, color=color, fontproperties=fonts[int(bold)],
                ha=align, va="center")

    def box(x, y, width, height, color):
        ax.add_patch(Rectangle((x, y), width, height, linewidth=0, facecolor=color))

    label(58, 66, "Seven primes on a curve", 31, bold=True)
    label(1580, 66, "n = t(t + 1) + 2,141", 21, TEAL, True, "right")
    label(60, 128, "Move up one row per step. Move 1,445 pixels right on the first step, then two fewer on each following step.", 16)
    box(60, 174, 1520, 1.4, RULE)
    label(60, 218, "Horizontal drift", 18, bold=True)
    label(305, 218, "Height shows how far each stop sits to the right of a straight path moving 1,440 pixels per row.", 14, MUTED)
    xs = 160+220*np.arange(len(STEPS))
    baseline = 448
    ys = baseline-16*offsets
    ax.plot([xs[0], xs[-1]], [baseline, baseline], color=MUTED, lw=0.9, ls=(0, (4, 5)))
    curve = np.linspace(0, 6, 181)
    ax.plot(160+220*curve, baseline-16*curve*(6-curve), color=GREEN, lw=2.2)
    for x, y, offset in zip(xs, ys, offsets, strict=True):
        box(x-0.6, y+3, 1.2, baseline-y+8, RULE)
        label(x, y-32, f"{offset:+d} px" if offset else "0 px", 14, GREEN, True, "center")
    ax.scatter(xs, ys, s=96, color=GREEN, edgecolors=BG, linewidths=1.8, zorder=4)

    tile = np.ones((10, 10), np.uint8)
    tile[-1, :] = tile[:, -1] = 0
    palette = ListedColormap([BG, DARK, CROSS, TEAL, GREEN])
    for x, t, n, (px, py), window in zip(xs, STEPS, CENTERS, xy, flags, strict=True):
        label(x, 494, f"t = {t:,}", 12.5, MUTED, align="center")
        label(x, 527, f"{n:,}", 16, WHITE, True, "center")
        codes = np.ones_like(window)
        codes[ROWS//2, :] = codes[:, COLS//2] = 2
        codes[window > 0] = 3
        codes[ROWS//2, COLS//2] = 4
        ax.imshow(np.kron(codes, tile), extent=(x-95, x+95, 664, 554),
                  cmap=palette, vmin=0, vmax=4, interpolation="nearest", aspect="auto")
        label(x, 691, f"({px:,}, {py:,})", 12.5, MUTED, align="center")

    for x, dx, gap in zip(xs[:-1]+110, delta[:, 0], np.diff(CENTERS), strict=True):
        ax.plot([x-94, x-47], [742, 742], lw=1.2, color=MUTED)
        ax.annotate("", xy=(x+94, 742), xytext=(x+45, 742),
                    arrowprops=dict(arrowstyle="->", lw=1.2, color=MUTED))
        label(x, 742, f"{dx:,} px", 13, align="center")
        label(x, 776, f"+{gap:,}", 15, GREEN, True, "center")
    label(60, 742, "Right", 12, MUTED)
    label(60, 776, "Gap", 12, MUTED)
    label(60, 838, "The numerical gap grows by two at each step.", 15, bold=True)
    for x, name, color in ((802, "All 7 overlap", GREEN), (1002, "Other prime", TEAL),
                            (1200, "Composite", DARK), (1393, "Crosshairs", CROSS)):
        box(x, 829, 17, 17, color)
        label(x+27, 838, name, 13)
    box(60, 884, 1520, 1.4, RULE)

    label(60, 931, "Do the best paths find more primes?", 18, bold=True)
    label(60, 977, "We tested the top 64 paths on numbers beyond the grid.", 14)
    label(60, 1013, "The advantage disappeared after screening for all", 14, MUTED)
    label(60, 1046, "the small prime divisors used to rank the paths.", 14, MUTED)
    for x, title in ((849, "Sieve limit"), (994, "Picks"), (1142, "Primes"), (1370, "Matched mean"), (1580, "Difference")):
        label(x, 932, title, 13, MUTED, True, "right")
    for y, cutoff, score in zip((982, 1030), (251, 4096), scores, strict=True):
        label(849, y, f"{cutoff:,}", 15, align="right")
        label(994, y, f"{score.picks:,}", 15, align="right")
        label(1142, y, f"{score.hits:,}", 15, align="right")
        label(1370, y, f"{score.expected:,.1f}", 15, align="right")
        ratio = score.hits/score.expected-1
        label(1580, y, f"{ratio:+.2%}".replace("-", "−"), 16, TEAL, True, "right")
    box(60, 1080, 1520, 1.4, RULE)
    label(60, 1123, "Coordinates are (column, row) from the upper left, starting at zero.", 13, MUTED)
    label(1580, 1123, "Select “Trace 7 primes” in Prime Grid to follow the curve.", 13, WHITE, False, "right")
    fig.savefig(OUTPUT, dpi=240, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with_grid_fonts(draw)
