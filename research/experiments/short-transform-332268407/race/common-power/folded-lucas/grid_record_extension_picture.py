"""Render the two observed patterns using pixels from the existing Prime Grid viewer."""
from base64 import b64decode
from gzip import GzipFile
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

from grid_proth_patterns import AMBER, BG, WHITE, MUTED, DARK, TEAL, GREEN
from grid_record_extension import D, OUTPUT, S, P, WIDTH
from grid_record_fold import GRID, diagonal, strips, viewer_rows

IMAGE = GRID.with_name("Prime Grid diagonal checks.png")
CORAL = "#ff897b"
A = 9_575_781
Q = 896_789_783


def neighbors():
    with GzipFile(OUTPUT) as stream:
        assert any(line.startswith(f"{A},{Q},".encode()) for line in stream)
    assert fmpz(Q).is_prime() and (pow(2, S, Q)*A**2*(pow(2, P, Q)-1)**2-1) % Q == 0
    rows = []
    for stride in (6, WIDTH-1, 3*(WIDTH+1)):
        row = np.zeros(25, dtype=np.uint8)
        for sign, weight in ((-1, 1), (1, 2)):
            first = A+sign*D
            js = f"process.stdout.write(primeProgression({first+12*stride},25,{stride}).reverse());"
            line = np.frombuffer(viewer_rows(js), np.uint8)
            assert list(line) == [fmpz(first+i*stride).is_prime() for i in range(-12, 13)]
            row += weight*line
        rows.append(row)
    assert [np.count_nonzero(r == 3)-1 for r in rows] == [1, 4, 3]
    return rows


def render(fonts):
    rows = neighbors()
    labels = diagonal()
    checksum, _ = strips()
    assert np.array_equal(checksum % 512 == 0, labels)
    fig = plt.figure(figsize=(16, 12), facecolor=BG)

    def text(x, y, s, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, s, ha=align, va="center", fontsize=size, color=color,
                 fontproperties=fonts[int(bold)])

    def box(x, y, w, h, color):
        fig.add_artist(Rectangle((x, y), w, h, facecolor=color, edgecolor="none",
                                 transform=fig.transFigure))

    def key(x, y, color, name):
        box(x, y-.007, .0105, .014, color)
        text(x+.017, y, name, 11.8, MUTED)

    def highlight(x, y, w, h):
        fig.add_artist(Rectangle((x, y), w, h, fill=False, edgecolor=CORAL, linewidth=1.8,
                                 transform=fig.transFigure))

    text(.046, .946, "Eight nearby prime pairs still leave a factor", 25, bold=True)
    text(.046, .897, "The center compares 1,379,993 and 17,771,569. Move both pixels together in each direction.", 14, MUTED)
    for x, color, keyname in zip((.046, .257, .49, .68), (TEAL, AMBER, GREEN, DARK),
                                  ("First prime only", "Second prime only", "Both prime", "Both composite")):
        key(x, .845, color, keyname)
    left, width = .23, .725
    step = width/25
    for i, (name, row) in enumerate(zip(("Row", "Down and left", "Down and right"), rows)):
        y = .783-i*.050
        text(.046, y, name, 13.5, bold=True)
        for j, v in enumerate(row):
            box(left+j*step+.002, y-.016, step-.004, .032, (DARK, TEAL, AMBER, GREEN)[v])
    highlight(left+12*step, .66, step, .146)
    text(.046, .631, "Each step adds 6 along the row, 32,766 on the first diagonal and 98,304 on the second.", 11.7, MUTED)
    text(.046, .579, "Midpoint 9,575,781", 15.8, WHITE, True)
    text(.278, .579, "The 100-million-digit candidate has the prime factor 896,789,783.", 15.2, CORAL, True)
    text(.046, .534, "The new scan ruled out 2,704 of 80,973 dense matches (3.34%) and 2,697 of 80,973 sparse matches (3.33%).", 13, MUTED)
    box(.046, .49, .908, .0017, "#33455e")

    text(.046, .435, "Nine bits reproduce all 1,700 primes on one diagonal", 21.5, bold=True)
    text(.046, .388, "Each column is one step along 32,768k − 1, from k = 7,914 to 7,962. The outline marks k = 7,938.", 13, MUTED)
    key(.046, .34, GREEN, "Verified prime")
    key(.239, .34, CORAL, "Composite that passes this check")
    key(.593, .34, DARK, "Composite ruled out")
    edge = 7938-24-1
    window = slice(edge, edge+49)
    step = width/49
    for i, bits in enumerate((2, 8, 9)):
        y = .286-i*.045
        text(.046, y, f"{bits}-bit check", 13.5, bold=True)
        passes = checksum[window] % (1 << bits) == 0
        for j, (prime, hit) in enumerate(zip(labels[window], passes)):
            color = GREEN if prime else CORAL if hit else DARK
            box(left+j*step+.0011, y-.014, step-.0022, .028, color)
    highlight(left+24*step-.0005, .174, step+.001, .134)
    text(.046, .126, "260,112,383  =  16,127 × 127²", 16.6, CORAL, True)
    text(.396, .126, "The only composite left after eight bits drops out at nine.", 14, WHITE)
    text(.046, .074, "The check combines divisor pairs by bitwise XOR. At prize size, enumerating those pairs is still impractical.", 12.7, MUTED)
    fig.savefig(IMAGE, dpi=220, facecolor=BG)
    plt.close(fig)
    print(IMAGE)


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
