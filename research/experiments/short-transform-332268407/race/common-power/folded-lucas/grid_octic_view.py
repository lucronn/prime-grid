"""A diagonal run of possible divisors and the eight offsets each can remove."""
from flint import ctx, fmpz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
import numpy as np

from grid_octic import (COUNT, FIRST, GRID, LAST, LIMIT, R, STEP, WIDTH, offsets, value,
                        viewer_primes, viewer_rows)
from grid_proth_patterns import AMBER, BG, DARK, GREEN, MUTED, TEAL, WHITE
from grid_record_ternary_view import with_grid_fonts

OUTPUT = GRID.with_name("Five then three in Prime Grid.png")
MARGIN = 4
SIDE = 30


def longest(primes):
    eligible = set(primes)
    best = []
    for p in primes:
        if p <= 65535:
            continue
        row, col = divmod(LAST-p, WIDTH)
        current = []
        for j in range(min(WIDTH-col, row+1)):
            q = p+j*(WIDTH-1)
            if q > LIMIT:
                break
            if q % 48 not in (1, 7):
                continue
            if q not in eligible:
                break
            current.append((j, q))
        if len(current) > len(best):
            best = current
    return best


def rejected(primes, best):
    flags = np.ones(COUNT, np.uint8)
    for p in primes:
        if p > 65535:
            break
        for j in offsets(p):
            flags[j::p] = 0
    assert flags.sum() == 10984118
    results = []
    for j, q in best:
        found = []
        for start in offsets(q):
            for i in range(start, COUNT, q):
                if flags[i]:
                    v = FIRST+STEP*i
                    assert value(v*pow(2, R, q) % q) % q == 0
                    found.append(v)
                    flags[i] = 0
        results.append((j, q, len(found), min(found)))
    return results


def window(points):
    origin = points[0][1]+MARGIN+WIDTH*(SIDE-1-MARGIN)
    raw = viewer_rows(f"""
        for(let i=0;i<{SIDE};i++)
            process.stdout.write(primeProgression({origin}-i*{WIDTH},{SIDE},1));
    """)
    grid = np.frombuffer(raw, np.uint8).reshape(SIDE, SIDE)
    for (y, x), flag in np.ndenumerate(grid):
        assert bool(flag) == bool(fmpz(origin-y*WIDTH-x).is_prime())
    for j, q in points:
        assert grid[SIDE-1-MARGIN-j, MARGIN+j] == 1
        assert q == origin-(SIDE-1-MARGIN-j)*WIDTH-(MARGIN+j)
    return grid


def draw(fonts):
    primes = viewer_primes()
    best = longest(primes)
    assert [j for j, q in best] == [0, 5, 8, 13, 16, 21]
    assert best[0][1] == 323473 and divmod(LAST-323473, WIDTH) == (16373, 20581)
    grid = window(best)
    checks = rejected(primes, best)
    assert sum(n for j, q, n, v in checks) == 892
    fig = plt.figure(figsize=(15, 10), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1500), ylim=(1000, 0))
    ax.set_axis_off()

    def text(x, y, label, size=13, color=WHITE, bold=False, align="left"):
        ax.text(x, y, label, ha=align, va="center", color=color, fontsize=size,
                fontproperties=fonts[int(bold)])

    def box(x, y, w, h, color):
        ax.add_patch(Rectangle((x, y), w, h, facecolor=color, linewidth=0))

    text(52, 58, "Five steps, then three", 27, bold=True)
    text(53, 112, "Start at 323,473 in the upper half of Prime Grid. Move diagonally up and right by 5, 3, 5, 3 and 5 pixels.", 14, MUTED)
    pitch = 18
    for (row, col), bit in np.ndenumerate(grid):
        box(54+pitch*col, 164+pitch*row, 16, 16, TEAL if bit else DARK)
    for j in range(22):
        x = 62+pitch*(MARGIN+j)
        y = 172+pitch*(SIDE-1-MARGIN-j)
        if any(j == offset for offset, p in best):
            box(x-12, y-12, 24, 24, BG)
            box(x-9, y-9, 18, 18, GREEN)
        else:
            ax.add_patch(Circle((x, y), 2.6, color=MUTED, linewidth=0))
    for x, shade, label in ((54, DARK, "Composite"), (229, TEAL, "Prime"), (355, GREEN, "Selected prime")):
        box(x, 730, 17, 17, shade)
        text(x+26, 738, label, 12.2)

    text(657, 176, "Six primes rule out 892 large candidates", 18, GREEN, True)
    text(657, 228, "Each diagonal step adds 32,766. The six primes alternate", 13.4)
    text(657, 261, "between remainders 1 and 7 on division by 48.", 13.4)
    columns = (658, 783, 984, 1215)
    for x, label in zip(columns, ("Steps", "Prime divisor", "New exclusions", "Example input"), strict=True):
        text(x, 333, label, 12.2, MUTED, True)
    for i, (j, p, count, example) in enumerate(checks):
        y = 386+47*i
        for x, v in zip(columns, (j, p, count, example), strict=True):
            text(x, y, f"{v:,}", 13.5, GREEN if x == columns[1] else WHITE, x == columns[1])
    box(656, 658, 783, 1, "#344d68")
    text(657, 697, "Every excluded number has over 100 million digits and had", 12.8, MUTED)
    text(657, 731, "passed trial division through 65,535.", 12.8, MUTED)

    box(53, 792, 1389, 1, "#344d68")
    blocked = offsets(97)
    count = sum(1+(COUNT-1-j)//97 for j in blocked)
    assert count == 2371842
    text(53, 841, "The first divisor, 97, removes 8 positions in every 97 consecutive inputs", 16.7, bold=True)
    for i in range(97):
        box(54+14.3*i, 883, 11.5, 31, AMBER if i in blocked else DARK)
    text(54, 951, "Starting from input 134,217,731 and adding 14 each time, these eight repeated positions eliminate 2,371,842 candidates.", 13.2, MUTED)
    fig.savefig(OUTPUT, dpi=240, facecolor=BG)
    plt.close(fig)
    print("Verified diagonal and 97-period", checks, blocked, count)
    print(OUTPUT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with_grid_fonts(draw)
