"""Draw the Prime Grid diagonal whose two primes supplied new verified factors."""
from base64 import b64decode
from hashlib import sha256
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from flint import fmpz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle
import numpy as np

from grid_proth_patterns import AMBER, BG, DARK, GREEN, MUTED, PURPLE, TEAL, WHITE
from grid_record_normpair import viewer_pairs
from grid_record_normscan import RECORDS, RECORD_SHA, remaining_labels
from grid_record_pixels import GRID, LAST, WIDTH, viewer_rows

OUTPUT = GRID.with_name("Sixteen steps in Prime Grid.png")
X, Y = 22504, 422
FIRST, SECOND = 522987967, 522463679


def image():
    # Both 17 by 17 windows and the whole connecting diagonal, at native resolution.
    high = LAST - (Y-8)*WIDTH - (X-8)
    data = viewer_rows(f"""
        for(let j=0; j<33; j++)
            process.stdout.write(primeProgression({high}-j*{WIDTH},33,1));
    """)
    grid = np.frombuffer(data, np.uint8).reshape(33, 33)
    for (y, x), flag in np.ndenumerate(grid):
        assert flag == fmpz(high-y*WIDTH-x).is_prime()
    first = grid[:17, :17]
    second = grid[-17:, -17:]
    overlap = first & second
    assert np.argwhere(overlap).tolist() == [[8, 8]]
    assert FIRST == high-8*(WIDTH+1) and SECOND == FIRST-16*(WIDTH+1)
    assert any(pair == (3761, SECOND, FIRST, X, Y, 16) and a and b
               for pair, a, b, _ in viewer_pairs(4))
    records = np.fromfile(RECORDS, "<i4").reshape(-1, 2)
    assert sha256(records).hexdigest() == RECORD_SHA
    assert records[records[:, 1] == FIRST].tolist() == [[6226743, FIRST]]
    assert records[records[:, 1] == SECOND].tolist() == [[-99300415, SECOND]]
    assert sum(len(row) for _, row in remaining_labels()) == 13_075_787
    return grid, first, second, first + 2*second


def render(fonts):
    grid, first, second, combined = image()
    fig = plt.figure(figsize=(16, 10), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1600), ylim=(1000, 0))
    ax.set_axis_off()

    def text(x, y, label, size=13, color=WHITE, bold=False, align="left"):
        ax.text(x, y, label, va="center", ha=align, color=color, fontsize=size,
                fontproperties=fonts[int(bold)])

    def box(x, y, w, h, color, edge="none", lw=0):
        ax.add_patch(Rectangle((x, y), w, h, facecolor=color, edgecolor=edge, lw=lw))

    def mosaic(data, x, y, pitch, palette):
        for (row, col), value in np.ndenumerate(data):
            box(x+col*pitch+1, y+row*pitch+1, pitch-2, pitch-2, palette[value])

    text(62, 70, "Two prime pixels, 16 diagonal steps apart", 26, bold=True)
    text(63, 124, "Each step down and right subtracts 32,768. Each highlighted prime divides a different 100-million-digit number.", 14, MUTED)
    left, top, pitch = 101, 238, 19
    text(left, 183, "Prime Grid   /   upper half", 15, bold=True)
    mosaic(grid, left, top, pitch, [DARK, TEAL])
    for i, label in ((8, "A"), (24, "B")):
        x, y = left+(i+.5)*pitch, top+(i+.5)*pitch
        text(x, top-21, f"{X+i-8:,}", 11.4, MUTED, align="center")
        text(left-17, y, str(Y+i-8), 11.4, MUTED, align="right")
        box(x-13, y-13, 26, 26, GREEN, BG, 1.7)
        text(x, y+.4, label, 11.1, BG, True, "center")
    start = 8.5*pitch+15
    end = 24.5*pitch-15
    ax.plot([left+start, left+end], [top+start, top+end], color=PURPLE, lw=2.1)
    text(814, 183, "Align the two 17 × 17 windows", 15, bold=True)
    for n, (caption, data, palette) in enumerate((
            ("Around A", first, [DARK, TEAL]),
            ("Around B", second, [DARK, AMBER]),
            ("Overlay", combined, [DARK, TEAL, AMBER, GREEN]))):
        x = 814 + 246*n
        text(x+110, 218, caption, 11.8, MUTED, align="center")
        mosaic(data, x, top, 13, palette)
    text(814, 493, "Only the center pixel is prime in both windows.", 13.1, GREEN, True)
    for x, title in ((814, "Pixel (x, y)"), (1081, "Prime divisor"), (1320, "Candidate index j")):
        text(x, 568, title, 12, MUTED, True)
    for i, (tag, p, j) in enumerate((("A", FIRST, 6226743), ("B", SECOND, -99300415))):
        y = 617 + 47*i
        text(814, y, tag, 14, GREEN, True)
        text(850, y, f"({X+16*i}, {Y+16*i})", 13.3)
        text(1081, y, f"{p:,}", 13.3, WHITE, True)
        text(1320, y, f"{j:,}".replace("-", "−"), 13.3)
    box(814, 712, 713, 1.4, "#32455b")
    text(814, 760, "Across the full grid", 15, bold=True)
    text(814, 807, "2,721,213 additional candidates ruled out", 16.5, GREEN, True)
    text(814, 849, "13,075,787 of 15,797,000 still need testing.", 13.6, MUTED)
    for x, color, label in ((101, DARK, "Composite"), (294, TEAL, "Prime"), (431, GREEN, "Overlapping primes")):
        box(x, 910, 16, 16, color)
        text(x+26, 918, label, 12, MUTED)
    box(814, 906, 713, 19, "#294059")
    box(814, 906, 713*2721213/15797000, 19, GREEN)
    text(814, 953, "17.23% removed", 11.8, MUTED)
    text(1527, 953, "82.77% remaining", 11.8, MUTED, align="right")
    fig.savefig(OUTPUT, dpi=240, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    with TemporaryDirectory() as folder:
        fonts = []
        for weight in (400, 600):
            pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
            path = Path(folder)/f"Inter-{weight}.ttf"
            path.write_bytes(b64decode(re.search(pattern, source).group(1)))
            fonts.append(FontProperties(fname=path))
        render(fonts)
