"""Magnify a five-prime diagonal and compare all sixteen spacings on identical starts."""
from base64 import b64decode
from hashlib import sha256
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
import matplotlib
matplotlib.use("Agg")
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt
import numpy as np

from grid_proth_patterns import BG, DARK, GREEN, MUTED, TEAL, WHITE
from grid_record_pixels import viewer_rows
from grid_record_ternary_diagonal import (COUNT, DIGEST, E, EDGE, FIRST, GRID, LIMIT, PACKED,
                                         R, STEP, WIDTH, compare, diagonals, repeated, sieve_data)
from grid_strip_holdout import small_primes

OUTPUT = GRID.with_name("Five primes on a diagonal.png")
GAP = 15
RADIUS = 5
SIDE = 4*GAP+2*RADIUS+1


def measurements():
    primes = diagonals()
    bars = compare(primes, GAP)
    start = int(repeated(primes, GAP)[0])
    high = start+4*GAP*STEP
    origin = high+RADIUS*STEP
    raw = viewer_rows(f"""
        for(let y=0; y<{SIDE}; y++)
            process.stdout.write(primeProgression({origin}-y*{WIDTH}, {SIDE}, 1));
    """)
    grid = np.frombuffer(raw, np.uint8).reshape(SIDE, SIDE)
    for (row, col), flag in np.ndenumerate(grid):
        assert bool(flag) == bool(fmpz(origin-row*WIDTH-col).is_prime())
    packed = PACKED.read_bytes()
    assert sha256(packed).hexdigest() == DIGEST
    center = int.from_bytes(packed, "little")
    old = sieve_data()[0]
    tests = [(p, old % p, pow(2, E, p), 2*pow(3, R, p)) for p in small_primes(LIMIT)]
    witnesses, seen = [], set()
    windows = []
    for i in range(5):
        p = high-GAP*STEP*i
        y, x = divmod(EDGE-p, WIDTH)
        v = i*GAP
        assert (x, y) == (1083+v, 16259+v)
        windows.append(grid[v:v+11, v:v+11])
        d = 2*pow(3, R, p)
        root = int(fmpz(pow(2, E, p)).sqrtmod(p))
        hits = []
        for choice in (-root, root):
            first = ((choice-center)*pow(d, -1, p)-FIRST) % p
            for index in range(first, COUNT, p):
                j = FIRST+index
                if all((val-(r+j*s)**2) % prime for prime, r, val, s in tests):
                    assert (pow(2, E, p)-(center % p+d*j)**2) % p == 0
                    hits.append(j)
        assert not seen.intersection(hits)
        seen.update(hits)
        witnesses.append((x, y, p, min(hits), len(hits)))
    assert len(seen) == 132
    overlap = np.bitwise_and.reduce(windows)
    assert np.argwhere(overlap).tolist() == [[RADIUS, RADIUS]]
    print("Verified hits", witnesses)
    return bars, grid, windows, overlap, witnesses


def draw(fonts):
    bars, grid, windows, overlap, records = measurements()
    fig = plt.figure(figsize=(16, 11), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1600), ylim=(1100, 0))
    ax.set_axis_off()

    def text(x, y, label, size=13, color=WHITE, bold=False, align="left"):
        ax.text(x, y, label, ha=align, va="center", color=color, fontsize=size,
                fontproperties=fonts[int(bold)])

    def box(x, y, width, height, color):
        ax.add_patch(Rectangle((x, y), width, height, facecolor=color, linewidth=0))

    def mosaic(data, left, top, pitch, color):
        for (y, x), flag in np.ndenumerate(data):
            box(left+x*pitch, top+y*pitch, pitch-1, pitch-1, color if flag else DARK)

    text(56, 57, "Five primes on one diagonal", 27, bold=True)
    text(57, 111, "Move 15 pixels right and 15 down in the upper half of Prime Grid. Each step between highlighted primes subtracts 491,520.", 14, MUTED)
    left, top, pitch = 58, 165, 8
    mosaic(grid, left, top, pitch, TEAL)
    for i in range(5):
        off = (RADIUS+GAP*i+.5)*pitch-.5
        x, y = left+off, top+off
        box(x-14, y-14, 28, 28, BG)
        box(x-11, y-11, 22, 22, GREEN)
        text(x, y, "ABCDE"[i], 10, BG, True, "center")
    for x, color, title in ((58, DARK, "Composite"), (229, TEAL, "Prime"), (360, GREEN, "Prime in all five")):
        box(x, 760, 17, 17, color)
        text(x+27, 768, title, 12.5)

    text(688, 173, "Align the five 11 × 11 windows", 17, bold=True)
    for i, pane in enumerate(windows+[overlap]):
        x = 689+146*i
        mosaic(pane, x, 218, 11, TEAL if i < 5 else GREEN)
        text(x+60, 367, "ABCDE"[i] if i < 5 else "Overlap", 12.5, GREEN if i == 5 else MUTED, True, "center")
    text(688, 421, "Only the center is prime in every window.", 13.6, GREEN, True)
    text(688, 487, "Each prime divides several 100-million-digit candidates", 15.3, bold=True)
    for x, label in ((735, "Pixel (x, y)"), (966, "Prime divisor"), (1178, "Example index j"), (1421, "Ruled out")):
        text(x, 542, label, 12, MUTED, True)
    for i, (x, y, p, j, count) in enumerate(records):
        row = 588+42*i
        text(690, row, "ABCDE"[i], 13.6, GREEN, True)
        text(735, row, f"({x:,}, {y:,})", 13.1)
        text(966, row, f"{p:,}", 13.1)
        text(1178, row, f"{j:,}".replace("-", "−"), 13.1)
        text(1504, row, str(count), 13.6, WHITE, True, "right")

    box(56, 809, 1488, 1.5, "#334d66")
    text(57, 856, "Prime overlaps from the same 52,889 starting pixels", 16, bold=True)
    for count in (0, 6000, 12000):
        y = 1013-114*count/max(bars)
        text(121, y, f"{count:,}", 10.2, MUTED, align="right")
        box(132, y, 709, 1, "#334d66")
    for i, value in enumerate(bars):
        x, h = 140+44*i, 114*value/max(bars)
        color = GREEN if i == 14 else TEAL
        box(x, 1013-h, 30, h, color)
        text(x+15, 1039, str(i+1), 11.5, color if i == 14 else MUTED, i == 14, "center")
    text(888, 857, "15 diagonal steps gave the most matches", 16, GREEN, True)
    text(888, 910, "12,369 pairs at 15 steps versus 4,697 at one step.", 13.2)
    text(888, 954, "The 15-step gap preserves remainders modulo 3 and 5.", 13.2)
    text(888, 998, "After excluding multiples of 3 or 5 at each spacing,", 13.2, MUTED)
    text(888, 1030, "the two match rates were 23.39% and 23.69%.", 13.2, MUTED)
    text(485, 1074, "Diagonal steps", 11.5, MUTED, align="center")
    fig.savefig(OUTPUT, dpi=240, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


def with_grid_fonts(render):
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    with TemporaryDirectory() as folder:
        fonts = []
        for weight in (400, 600):
            pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
            path = Path(folder)/f"Inter-{weight}.ttf"
            path.write_bytes(b64decode(re.search(pattern, source).group(1)))
            fonts.append(FontProperties(fname=path))
        render(fonts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with_grid_fonts(draw)
