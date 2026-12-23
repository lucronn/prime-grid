"""Draw an actual strip, a rejected overlap and the factor-adjusted comparison."""
from base64 import b64decode
import gzip
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from flint import fmpz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle

from grid_proth_patterns import AMBER, BG, WHITE, MUTED, DARK, TEAL, GREEN
from grid_record_midpoints import D, GRID, coefficient, viewer_rows

OUTPUT = GRID.with_name("Prime Grid midpoint filter.png")
EXAMPLE = 26_320_299
RED = "#ff8877"


def example():
    rows = []
    for shift in (-D, D):
        start = EXAMPLE + shift
        line = viewer_rows(f"process.stdout.write(primeProgression({start+84},27,6).reverse());")
        assert list(line) == [fmpz(start+6*i).is_prime() for i in range(-12, 15)]
        rows.append(line)
    overlap = [a & b for a, b in zip(*rows)]
    hits = [EXAMPLE+6*(i-12) for i, bit in enumerate(overlap) if bit]
    assert hits == [EXAMPLE, EXAMPLE+6, EXAMPLE+12, EXAMPLE+30]
    with gzip.open(Path(__file__).with_name("grid_record_midpoints.csv.gz"), "rt") as data:
        next(data)
        kept = [a for line in data if (a := int(line.split(",")[1])) in hits]
    assert kept == hits[:3]
    q = 10_111_649
    assert fmpz(q).is_prime() and (coefficient(q)*hits[-1]**2-1) % q == 0
    return rows+[overlap], hits


def draw(fonts):
    rows, hits = example()
    fig = plt.figure(figsize=(16, 10.5), facecolor=BG)

    def text(x, y, label, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, label, ha=align, va="center", fontsize=size, color=color,
                 fontproperties=fonts[int(bold)])

    def box(x, y, w, h, color):
        fig.add_artist(Rectangle((x, y), w, h, facecolor=color, edgecolor="none",
                                 transform=fig.transFigure))

    text(.045, .94, "A pair of prime pixels screens a much larger number", 26, bold=True)
    text(.045, .886, "Shift 8,076 columns right and 500 rows down in the lower half. Each step along these strips adds 6 to both labels.", 13.5, MUTED)
    left, step = .192, .0284
    for i, (name, line, color) in enumerate(zip(("Row 16,936", "Row 17,436", "Both prime"), rows, (TEAL, AMBER, GREEN))):
        y = .801-i*.061
        text(.045, y, name, 13.5, color, True)
        for j, bit in enumerate(line):
            box(left+j*step, y-.018, .024, .036, color if bit else DARK)
    for i, label in zip((12, 13, 14, 17), "ABCD"):
        text(left+i*step+.012, .636, label, 12, GREEN if label != "D" else RED, True, "center")
    text(.045, .575, "Each midpoint selects a candidate with more than 100 million digits", 17, bold=True)
    for x, label in zip((.095, .298, .495, .685), ("First prime", "Second prime", "Midpoint", "Trial division through 536,838,145")):
        text(x, .527, label, 11.5, MUTED)
    for i, a in enumerate(hits):
        y = .482-.042*i
        color = GREEN if i < 3 else RED
        text(.045, y, "ABCD"[i], 13.4, color, True)
        text(.095, y, f"{a-D:,}", 13.4, TEAL)
        text(.298, y, f"{a+D:,}", 13.4, AMBER)
        text(.495, y, f"{a:,}", 13.4, WHITE, True)
        text(.685, y, "Passed" if i < 3 else "Factor 10,111,649", 13.4, color, True)
    box(.045, .314, .91, .0017, "#33455e")
    text(.045, .265, "Share passing trial division", 16.5, bold=True)
    for i, (label, ratio, color) in enumerate((
            ("All eligible midpoints", 6_752_618/65_361_193, MUTED),
            ("Overlapping primes", 312_990/1_429_455, GREEN),
            ("Eight-factor filter", 6_752_618/30_722_180, TEAL))):
        y = .204-i*.054
        text(.045, y, label, 12.4)
        box(.233, y-.011, ratio*1.23, .022, color)
        text(.241+ratio*1.23, y, f"{ratio:.2%}", 12.2, color, True)
    text(.603, .264, "What explains the overlap?", 16.5, bold=True)
    for i, line in enumerate(("The spacing rules out factors 7, 17, 23, 31,",
                              "41, 47, 71 and 151. Checking them directly",
                              "gives a similar pass rate. The remaining",
                              "candidates still need a primality proof.")):
        text(.603, .207-i*.039, line, 13, MUTED)
    fig.savefig(OUTPUT, facecolor=BG, dpi=240)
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
