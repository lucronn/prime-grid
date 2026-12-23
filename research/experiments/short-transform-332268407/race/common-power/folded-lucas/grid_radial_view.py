"""Draw the two seven-prime 5/3 sequences with the viewer's true neighboring pixels."""
from flint import ctx, fmpz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
import numpy as np

from grid_companion_powers import viewer_sieve
from grid_proth_patterns import BG, DARK, GREEN, MUTED, PURPLE, TEAL, WHITE
from grid_record_pixels import GRID, LAST, WIDTH, viewer_rows
from grid_record_ternary_view import with_grid_fonts

OUTPUT = GRID.with_name("Seven prime pairs in Prime Grid.png")
SCALES = [3**(6-j)*5**j for j in range(7)]
START = 9282
GAP = 310
RUNS = [[1+k*c for c in SCALES] for k in (START, START+GAP)]
COLS, ROWS = 17, 11


def windows():
    data = viewer_rows(f"""
        for(const line of {RUNS})
            for(const n of line)
                for(let j=-{ROWS//2};j<={ROWS//2};j++)
                    process.stdout.write(primeProgression(n-j*{WIDTH}+{COLS//2},{COLS},1));
    """)
    flags = np.frombuffer(data, np.uint8).reshape(2, 7, ROWS, COLS)
    for (r, j, y, x), flag in np.ndenumerate(flags):
        n = RUNS[r][j]+(ROWS//2-y)*WIDTH+COLS//2-x
        assert 0 <= (LAST-RUNS[r][j]) % WIDTH+x-COLS//2 < WIDTH
        assert fmpz(n).is_prime() == flag
    assert flags[:, :, ROWS//2, COLS//2].all()
    print("Prime pairs per window", (flags[0] & flags[1]).sum(axis=(1, 2)))
    return flags


def alignment():
    charts = []
    split = (LAST-1)//SCALES[-1]
    for lo, hi in ((1, split), (split+1, (2**32-2)//SCALES[-1])):
        raw = viewer_sieve(1+hi*SCALES[-1], f"""
            for(const c of {SCALES})
                process.stdout.write(primeProgression(1+{hi}*c,{hi-lo+1},c).reverse());
        """)
        flags = np.frombuffer(raw, np.uint8).reshape(7, -1)
        matches = flags[:, :-GAP]+2*flags[:, GAP:]
        counts = (matches == 3).sum(axis=0).astype(int)
        hist = np.bincount(counts, minlength=8)
        print("Window", lo, hi, "matches", hist, "winning k", np.flatnonzero(counts == counts.max())+lo)
        origin = int(np.argmax(counts))+lo
        if lo == 1:
            assert origin == START and hist.tolist() == [29879, 3696, 437, 33, 1, 0, 0, 1]
        else:
            assert origin == 75084 and hist.tolist() == [216498, 21653, 1964, 91, 3, 1, 0, 0]
        around = origin+2*np.arange(-26, 27)
        for k in around.tolist():
            for j, c in enumerate(SCALES):
                assert fmpz(1+k*c).is_prime() == flags[j, k-lo]
                assert fmpz(1+(k+GAP)*c).is_prime() == flags[j, k+GAP-lo]
        charts.append((origin, matches[:, around-lo], len(counts), counts.max()))
    return charts


def draw(fonts):
    flags = windows()
    charts = alignment()
    fig = plt.figure(figsize=(16.4, 10.4), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1640), ylim=(1040, 0), aspect="equal")
    ax.set_axis_off()

    def label(x, y, message, size=14, color=WHITE, bold=False, align="left"):
        ax.text(x, y, message, fontsize=size, color=color, fontproperties=fonts[int(bold)],
                ha=align, va="center")

    def box(x, y, w, h, color):
        ax.add_patch(Rectangle((x, y), w, h, color=color, linewidth=0))

    def mosaic(x, y, data, pitch):
        tile = np.ones((12, 12), np.uint8)
        tile[-1, :] = tile[:, -1] = 0
        h, w = data.shape
        ax.imshow(np.kron(data+1, tile), extent=(x, x+w*pitch, y+h*pitch, y),
                  cmap=ListedColormap([BG, DARK, TEAL, PURPLE, GREEN]),
                  vmin=0, vmax=4, interpolation="nearest", aspect="equal")

    label(49, 54, "Two runs of seven primes", 30, WHITE, True)
    label(50, 108, "At each step, subtract 1, multiply by 5/3 and add 1. Both runs stay prime for seven steps.", 15, MUTED)
    for x, color, word in ((1050, TEAL, "First run"), (1208, PURPLE, "Second run"), (1395, GREEN, "Both prime")):
        box(x, 49, 17, 17, color)
        label(x+27, 57, word, 13)
    box(50, 147, 1540, 1, "#30445a")

    for j, c in enumerate(SCALES):
        left = 126+212*j
        for r, top, color in ((0, 219, TEAL), (1, 402, PURPLE)):
            label(left+93, top-29, f"{RUNS[r][j]:,}", 15, WHITE, True, "center")
            mosaic(left, top, (r+1)*flags[r, j], 11)
            ax.add_patch(Rectangle((left+8*11-2, top+5*11-2), 14, 14, fill=False, edgecolor=WHITE, lw=1))
        label(left+93, 568, f"+{GAP*c:,}", 13, MUTED, False, "center")
        mosaic(left, 596, flags[0, j]+2*flags[1, j], 11)
        ax.add_patch(Rectangle((left+8*11-2, 596+5*11-2), 14, 14, fill=False, edgecolor=GREEN, lw=1.3))
    for y, word, color in ((278,"First",TEAL), (462,"Second",PURPLE), (568,"Gap",MUTED), (657,"Overlay",GREEN)):
        label(35, y, word, 12, color, True)
    box(50, 748, 1540, 1, "#30445a")
    for i, (origin, data, total, peak) in enumerate(charts):
        left = 50+800*i
        title = "Visible grid" if i == 0 else "Beyond the grid"
        label(left, 795, title, 17, WHITE, True)
        label(left+740, 795, f"Best match   {peak} / 7", 15, GREEN, True, "right")
        label(left, 837, f"{total:,} comparisons. The center column starts at k = {origin:,}.", 13, MUTED)
        mosaic(left, 873, data, 14)
        ax.add_patch(Rectangle((left+26*14-2, 871), 17, 101, fill=False, edgecolor=WHITE, lw=1))
    label(50, 1006, "Each column compares k and k + 310 at all seven steps. Move right to increase k by 2. The first label is 1 + 729k.", 13, MUTED)
    fig.savefig(OUTPUT, dpi=240, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with_grid_fonts(draw)
