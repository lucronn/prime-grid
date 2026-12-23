"""Render the eight-column viewer check and the compressed large-exponent comparison."""
from base64 import b64decode
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle
import numpy as np

from grid_proth_patterns import AMBER, BG, DARK, GREEN, GRID, MUTED, PURPLE, TEAL, WHITE
from grid_seven_rotation import bins, scan
from grid_seven_search import PAIRS, check_prime, read_pair

OUTPUT = GRID.with_name("When every column flips.png")


def counts():
    matches, primes = [], []
    for m in (7, 11, 8, 12):
        labels, hits, prime = scan(m)
        matches.append(bins(labels[hits], 8))
        primes.append(bins(labels[prime], 8))
    for start, expected, agree in ((0, 1, 2), (2, 0, 4)):
        assert np.all((matches[start] ^ matches[start+1]) % 2 == expected)
        assert np.sum((primes[start] ^ primes[start+1]) % 2 == expected) == agree
    assert check_prime(28_292_609, 9) and not check_prime(33_485_825, 9)
    return matches


def draw(fonts):
    rows = counts()
    pattern, different, bit = read_pair(*PAIRS[0])
    assert bit == 1 and different == 117_440_512
    fig = plt.figure(figsize=(16, 10), facecolor=BG)

    def label(x, y, text, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, text, ha=align, va="center", color=color,
                 fontproperties=fonts[int(bold)], fontsize=size)

    def box(x, y, w, h, color, edge="none", lw=0):
        fig.add_artist(Rectangle((x, y), w, h, facecolor=color, edgecolor=edge,
                                 linewidth=lw, transform=fig.transFigure))

    label(.05, .937, "When every column flips", 28, WHITE, True)
    label(.05, .879, "Each row counts matches among values of 2ᵉ − 7x² from Prime Grid. Columns group signed odd multiples of 3 by their remainder modulo 32.", 13.25, MUTED)
    label(.05, .801, "Counts by remainder", 16, WHITE, True)
    for pos, shade, word in ((.345, TEAL, "Odd"), (.420, DARK, "Even")):
        box(pos, .791, .013, .0208, shade)
        label(pos+.020, .801, word, 12)
    for col in range(8):
        label(.142+col*.045, .744, str(1+4*col), 12, PURPLE if col == 7 else MUTED, True, "center")
    for row, (e, values) in enumerate(zip((17, 25, 19, 27), rows, strict=True)):
        y = (.681, .610, .466, .395)[row]
        label(.05, y, f"e = {e}", 13, MUTED, True)
        for column, n in enumerate(values):
            x = .142+column*.045
            box(x-.0207, y-.032, .0414, .064, TEAL if n % 2 else DARK)
            label(x, y, str(n), 14.5, BG if n % 2 else WHITE, True, "center")
    box(.433, .572, .048, .078, "none", PURPLE, 2)
    label(.122, .541, "All eight columns switch between odd and even.", 12.4)
    label(.122, .326, "All eight columns keep their parity.", 12.4)

    label(.54, .801, "Column 29 at exponent 25", 17.5, PURPLE, True)
    label(.54, .744, "The column has nine matches. Eight are prime.", 13.4)
    label(.54, .698, "Two matches leave remainder 1 modulo 512.", 13.4)
    for y, x, val, result, color in ((.624, "−867", "28,292,609", "Prime", GREEN),
                                     (.565, "−99", "33,485,825", "25 × 1,339,433", AMBER)):
        label(.54, y, "x = "+x, 13, MUTED)
        label(.757, y, val, 15, color, True, "right")
        label(.793, y, result, 13.5, color)
    box(.54, .505, .408, .0016, DARK)
    label(.54, .454, "What the pattern predicts", 15, WHITE, True)
    label(.54, .402, "A match has an odd number of positive divisor pairs.", 12.9, MUTED)
    label(.54, .360, "Counting only primes, 2 of 8 columns flip in the first", 12.9, MUTED)
    label(.54, .318, "pair and 4 of 8 agree in the second.", 12.9, MUTED)

    box(.05, .267, .898, .0022, DARK)
    label(.05, .214, "Exponents 536,870,793 and 805,306,249", 16, WHITE, True)
    for pos, shade, word in ((.641, GREEN, "Opposite parity"), (.816, DARK, "Same parity")):
        box(pos, .204, .013, .0208, shade)
        label(pos+.020, .214, word, 12)
    for i, opposite in enumerate(pattern):
        box(.05+i*.01405, .140, .01235, .031, GREEN if opposite else DARK)
    label(.05, .082, "These 64 comparisons repeat 4,194,304 times. The match counts differ in parity in 117,440,512 of 268,435,456 columns.", 13, MUTED)
    fig.savefig(OUTPUT, facecolor=BG, dpi=230)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    with TemporaryDirectory() as folder:
        fonts = []
        for weight in (400, 600):
            path = Path(folder) / f"Inter-{weight}.ttf"
            pattern = rf"font-family:Inter;font-weight:{weight};src:url\(data:font/ttf;base64,([A-Za-z0-9+/=]+)"
            path.write_bytes(b64decode(re.search(pattern, source).group(1)))
            fonts.append(FontProperties(fname=path))
        draw(fonts)
