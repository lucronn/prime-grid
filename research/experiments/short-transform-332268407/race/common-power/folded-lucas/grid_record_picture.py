"""Plot two arithmetic progressions in Prime Grid and the factor they share in pairs."""
from base64 import b64decode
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
from grid_record_pixels import coefficients, multiplier
from grid_record_reflection import Q, GRID, LAST, labels, reflection

OUTPUT = GRID.with_name("Prime pairs with one shared factor.png")
STRIKE = "#ff856d"
CLEAR = "#3b5776"
A, B = 2_476_060, 10_739_119


def draw(fonts):
    h = multiplier()
    c, target = reflection(h)
    assert A*B % Q == target
    left, right = labels(A), labels(B)
    numbers = left+right
    assert len(left) == len(right) == 4
    more = coefficients(h)[1:]
    fig = plt.figure(figsize=(16, 10.5), facecolor=BG)
    ratio = 16/10.5

    def text(x, y, message, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, message, ha=align, va="center", fontsize=size, color=color,
                 fontproperties=fonts[int(bold)])

    def box(x, y, w, h, color):
        fig.add_artist(Rectangle((x, y), w, h, facecolor=color, edgecolor="none",
                                 transform=fig.transFigure))

    text(.046, .937, "One factor connects two strips of primes", 28, WHITE, True)
    text(.046, .882, "Each step adds 41,000,017. The colored cells mark primes in the original grid. Each prime appears once.", 14, MUTED)
    start, step = .269, .049
    for j in range(14):
        text(start+step*j, .821, str(j), 11.5, MUTED, align="center")
    for i, (base, name, color) in enumerate(((A, "A", TEAL), (B, "B", GREEN))):
        y = .770-.067*i
        text(.046, y, name, 15, color, True)
        text(.078, y, f"Start at {base:,}", 13.5)
        index = 0
        for j in range(14):
            n = base+j*Q
            if n > LAST:
                continue
            mid = start+step*j
            prime = fmpz(n).is_prime()
            box(mid-.022, y-.027, .044, .054, color if prime else DARK)
            if prime:
                index += 1
                text(mid, y, f"{name}{index}", 12.5, BG, True, "center")
        assert index == 4
    box(.046, .633, .908, .002, DARK)
    text(.046, .578, "36 distinct pairings", 18, WHITE, True)
    text(.454, .578, "The eight grid primes", 18, WHITE, True)
    tags = [f"A{i}" for i in range(1, 5)]+[f"B{i}" for i in range(1, 5)]
    x0, y0, cell = .105, .465, .036
    strikes = 0
    for i, a in enumerate(numbers):
        color = TEAL if i < 4 else GREEN
        text(x0+cell*i, y0+.055, tags[i], 11, color, True, "center")
        text(x0-.043, y0-cell*ratio*i, tags[i], 11, color, True, "center")
        for j in range(i, 8):
            hit = (1+c*(a*numbers[j]-1)) % Q == 0
            assert hit == (i < 4 <= j)
            strikes += hit
            other = [q for q, residue in more if (a*numbers[j]-residue) % q == 0]
            assert other == ([41_050_433] if i == j == 1 else [])
            fill = STRIKE if hit else CLEAR
            if other:
                fill = AMBER
            box(x0+cell*(j-.45), y0-cell*ratio*(i+.45), cell*.90, cell*.90*ratio,
                fill)
    assert strikes == 16
    for i in range(4):
        for column in range(2):
            x, y = .454+.253*column, .517-.044*i
            k = i+4*column
            text(x, y, tags[k], 12, TEAL if column == 0 else GREEN, True)
            text(x+.044, y, f"{numbers[k]:,}", 13)
    box(.454, .336, .50, .002, DARK)
    text(.454, .289, "All 16 cross-strip pairs share a factor", 16.6, WHITE, True)
    text(.454, .238, "Each pair maps to a number with over 100 million digits.", 12.8)
    for i, (color, message) in enumerate(((STRIKE, "Every A × B candidate has factor 41,000,017."),
                                           (AMBER, "Pairing A2 with itself gives factor 41,050,433."),
                                           (CLEAR, "19 passed trial division through 42 million."))):
        y = .170-.047*i
        box(.454, y-.011, .0145, .022, color)
        text(.480, y, message, 12.5, MUTED)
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
