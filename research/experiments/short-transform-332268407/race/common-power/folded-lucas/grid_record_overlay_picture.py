"""Magnify four Prime Grid rows and compare mirror sums for the observed strip."""
from base64 import b64decode
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from flint import fmpz
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle
import numpy as np

from grid_proth_patterns import AMBER, BG, DARK, GREEN, MUTED, TEAL, WHITE
from grid_record_overlay import C, EXAMPLE, GRID, LEFT, MIRROR, RIGHT, coordinates, reflected, viewer_matches
from grid_record_strip import load_mask, viewer_rows

IMAGE = GRID.with_name("Eight primes in a mirror.png")
OFFSETS = range(-21, 28)


def rows():
    for step, center in ((-1, MIRROR-EXAMPLE), (1, EXAMPLE)):
        for base in ((RIGHT, LEFT) if step == -1 else (LEFT, RIGHT)):
            n = base+2*center
            x, y = coordinates(n)
            if step == -1:
                x, y = 2*C-x, 2*C-y
            high = max(n+step*dx for dx in OFFSETS)
            js = f"process.stdout.write(primeProgression({high},{len(OFFSETS)},1));"
            values = np.frombuffer(viewer_rows(js), np.uint8)[::-step]
            assert list(values) == [int(fmpz(n+step*dx).is_prime()) for dx in OFFSETS]
            yield x, y, n, n+6*step, values


def counts():
    data = viewer_matches()
    final = load_mask()
    for k in (0, MIRROR-1, MIRROR, MIRROR+1):
        pairs, kept = reflected(data, final, k)
        if k == MIRROR:
            assert np.intersect1d(kept, kept-3).tolist() == [EXAMPLE]
        yield LEFT+RIGHT+2*k, len(pairs), len(kept)


def render(fonts):
    strips = list(rows())
    results = list(counts())
    fig = plt.figure(figsize=(16, 11), facecolor=BG)

    def text(x, y, label, size=13, color=WHITE, bold=False, align="left"):
        fig.text(x, y, label, ha=align, va="center", fontsize=size, color=color,
                 fontproperties=fonts[int(bold)])

    def box(x, y, width, height, color):
        fig.add_artist(Rectangle((x, y), width, height, facecolor=color,
                                 edgecolor="none", transform=fig.transFigure))

    text(.042, .947, "Four prime pixels line up twice, six columns apart", 25, bold=True)
    text(.042, .892, "Start at each coordinate in the two-way grid. Move all four rows six pixels right to find the second set.", 14, MUTED)
    for x, label in ((.042, "Start  (x, y)"), (.194, "First prime"), (.315, "Six pixels right")):
        text(x, .823, label, 12.5, MUTED, True)
    left, width = .449, .511
    pitch = width/len(OFFSETS)
    for dx in (-18, -12, -6, 0, 6, 12, 18, 24):
        x = left+(dx-OFFSETS.start+.5)*pitch
        text(x, .823, f"{dx:+d}" if dx else "0", 12, GREEN if dx in (0, 6) else MUTED, True, "center")
        if dx in (0, 6):
            box(x-pitch/2, .615, pitch, .183, "#29431f")
    hits = np.all([values for *_, values in strips], axis=0)
    assert [dx for dx, hit in zip(OFFSETS, hits) if hit] == [0, 6]
    for index, (x, y, first, second, values) in enumerate(strips):
        color = AMBER if index < 2 else TEAL
        pos = .777-.047*index
        text(.042, pos, f"({x}, {y})", 13.3, color, True)
        text(.194, pos, f"{first:,}", 13.3)
        text(.315, pos, f"{second:,}", 13.3)
        for i, value in enumerate(values):
            fill = (GREEN if hits[i] else color) if value else DARK
            box(left+(i+.07)*pitch, pos-.008, .86*pitch, .016, fill)
    for x, col, label in ((.042, AMBER, "Upper prime"), (.226, TEAL, "Lower prime"),
                          (.405, DARK, "Composite"), (.569, GREEN, "Prime in all four rows")):
        box(x, .562, .011, .016, col)
        text(x+.018, .57, label, 12.5, MUTED)
    box(.042, .524, .917, .0014, "#33455e")
    text(.042, .471, "The sum 397,687,290 aligns every prime filter through 19", 21, bold=True)
    text(.042, .421, "Pair row 1 with row 3 and row 2 with row 4. Each pair adds to 397,687,290, a multiple of every prime through 19.", 13.1, MUTED)
    text(.042, .362, "Mirror sum", 12.1, MUTED, True)
    text(.237, .362, "Four prime pixels", 12.1, MUTED, True)
    text(.844, .362, "Both pass trial division", 12.1, MUTED, True, "center")
    for i, (total, groups, surviving) in enumerate(results):
        y = .312-.048*i
        chosen = total == LEFT+RIGHT+2*MIRROR
        color = GREEN if chosen else WHITE
        text(.042, y, f"{total:,}", 13.3, color, chosen)
        length = .385*groups/max(n for _, n, _ in results)
        box(.237, y-.01, length, .020, GREEN if chosen else "#5881a4")
        text(.249+length, y, f"{groups:,}", 13.3, color, True)
        text(.844, y, f"{surviving:,}    ({surviving/groups:.2%})", 13.3, color, chosen, "center")
    text(.042, .099, "Each four-pixel match selects two 100-million-digit candidates. Trial division checked every prime through 1,073,676,289.", 12.7, MUTED)
    text(.042, .055, "The highlighted sum produced 8.26× as many matches as the original sum. The large candidates still need primality proofs.", 12.7, WHITE, True)
    fig.savefig(IMAGE, dpi=225, facecolor=BG)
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
