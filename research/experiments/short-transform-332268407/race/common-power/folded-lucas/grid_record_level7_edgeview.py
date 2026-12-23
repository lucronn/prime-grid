"""Show the 26 inferred edge labels and the four independent parity checks."""
from base64 import b64decode
from math import isqrt
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
import matplotlib
matplotlib.use("Agg")
from matplotlib.font_manager import FontProperties
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as Curve
import matplotlib.pyplot as plt
import numpy as np

from grid_proth_patterns import BG, DARK, GREEN, MUTED, PURPLE, TEAL, WHITE
from grid_record_level7_predict import GRID, LAST, ROWS, labels, predict, recover_edge

OUTPUT = GRID.with_name("Beyond Prime Grid.png")


def measurements():
    # Finish the viewer-based predictions before looking at any out-of-grid primality.
    predictions = predict()
    edge = sorted(recover_edge(predictions[29]).items())
    assert len(edge) == 26 and sum(flag for _, flag in edge) == 6
    assert all(n > LAST and flag == bool(fmpz(n).is_prime()) for n, flag in edge)
    panels = []
    for e in (31, 33, 35, 37):
        predicted = predictions[e].reshape(3, 8)
        counts = np.zeros(24, np.int32)
        sizes = np.zeros_like(counts)
        for group, n in labels(e, LAST+1, 1 << e):
            sizes[group] += 1
            counts[group] += int(fmpz(n).is_prime())
        counts = counts.reshape(3, 8)
        assert sizes.min() > 0 and np.array_equal(counts % 2, predicted)
        print("e, labels, primes, odd groups", e, sizes.sum(), counts.sum(), predicted.sum())
        panels.append((e, int(sizes.sum()), predicted, counts))
    assert sum(p[1] for p in panels) == 97_683
    return edge, panels


def render(fonts):
    edge, panels = measurements()
    fig = plt.figure(figsize=(16, 11.4), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1600), ylim=(1140, 0))
    ax.set_axis_off()

    def text(x, y, label, size=13, color=WHITE, bold=False, align="left"):
        ax.text(x, y, label, ha=align, va="center", color=color, fontsize=size,
                fontproperties=fonts[int(bold)])

    def box(x, y, w, h, color):
        ax.add_patch(Rectangle((x, y), w, h, facecolor=color, linewidth=0))

    def key(x, y, shade, label):
        box(x, y-10, 22, 20, shade)
        text(x+32, y, label, 12.5)

    text(64, 58, "Six primes just beyond Prime Grid", 27, bold=True)
    key(1234, 58, GREEN, "Prime")
    key(1365, 58, DARK, "Composite")
    text(65, 113, f"At e = 29, these 26 values lie above the grid limit of {LAST:,}. "
         "Small divisors separated the five pairs that shared a group.", 13.8, MUTED)
    text(65, 165, "Signed t, ordered by increasing N = 2ᵉ − t²", 14.2, bold=True)
    anchors = []
    pitch = 1472/len(edge)
    for i, (n, prime) in enumerate(edge):
        magnitude = isqrt((1 << 29)-n)
        t = magnitude if magnitude % 4 == 1 else -magnitude
        assert n == (1 << 29)-t*t and t % 3
        x = 64+(i+.5)*pitch
        box(x-pitch/2+1.5, 197, pitch-3, 52, GREEN if prime else DARK)
        text(x, 223, str(t).replace("-", "−"), 12, BG if prime else WHITE, True, "center")
        if prime:
            anchors.append((x, n))
    for i, (start, n) in enumerate(anchors):
        end = 64+(i+.5)*1472/len(anchors)
        link = Curve([(start, 249), (start, 277), (end, 278), (end, 310)],
                     [Curve.MOVETO, Curve.CURVE4, Curve.CURVE4, Curve.CURVE4])
        ax.add_patch(PathPatch(link, lw=1.25, edgecolor=GREEN, alpha=.68, fill=False))
        text(end, 337, f"{n:,}", 17.4, GREEN, True, "center")

    box(64, 391, 1472, 1.5, "#32455b")
    groups = sum(panel[2].size for panel in panels)
    total = sum(panel[1] for panel in panels)
    text(64, 445, f"Corrected predictions matched all {groups} group parities", 20.5, bold=True)
    key(1134, 445, TEAL, "Predicted odd")
    key(1333, 445, DARK, "Predicted even")
    text(65, 494, f"Color shows the prediction after correcting for square divisors. "
         f"The numbers are verified prime counts across {total:,} values.", 13.4, MUTED)
    for panel, (e, size, predicted, counts) in enumerate(panels):
        left = 64 + 771*(panel % 2)
        top = 553 + 247*(panel//2)
        text(left, top, f"e = {e}", 16.4, bold=True)
        text(left+700, top, f"{counts.sum():,} primes in {size:,} values", 13, MUTED, align="right")
        text(left+15, top+42, "c", 12.6, PURPLE, True, "center")
        for col in range(8):
            text(left+79+83*col, top+42, str(1+4*col), 12.1, MUTED, True, "center")
        for i, row in enumerate(ROWS):
            y = top+84+49*i
            text(left+15, y, str(row), 13.4, PURPLE, True, "center")
            for col in range(8):
                x = left+79+83*col
                odd = predicted[i, col]
                box(x-39.5, y-22.5, 79, 45, TEAL if odd else DARK)
                text(x, y, str(counts[i, col]), 14, BG if odd else WHITE, True, "center")

    box(64, 1045, 1472, 1.5, "#32455b")
    text(64, 1090, "Rows use c = t × 2⁻ᵐ mod 7. Columns use t mod 32. "
         "Here e = 2m + 3, and t leaves remainder 1 modulo 4 and is coprime to 3.", 13, MUTED)
    fig.savefig(OUTPUT, dpi=240, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for independent verification")
    ctx.threads = 1
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    with TemporaryDirectory() as folder:
        fonts = []
        for weight in (400, 600):
            pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
            path = Path(folder)/f"Inter-{weight}.ttf"
            path.write_bytes(b64decode(re.search(pattern, source).group(1)))
            fonts.append(FontProperties(fname=path))
        render(fonts)
