"""Compare divisor-pair and prime parities on three normalized rows of Prime Grid."""
from base64 import b64decode
from math import isqrt
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle
import numpy as np

from grid_proth_patterns import AMBER, BG, DARK, GREEN, GRID, MUTED, PURPLE, TEAL, WHITE
from grid_run_theta import odd_pairs
from grid_sphere_tree import tree, viewer

OUTPUT = GRID.with_name("Three bands in Prime Grid.png")
ROWS = (0, 2, 5)


def counts(m):
    """Sign each trace once, keeping the viewer's increasing order of magnitudes."""
    e = 2*m+3
    labels = [t if t % 4 == 1 else -t for t in range(1, isqrt(1 << e)+1, 2) if t % 3]
    prime = viewer(e, labels)
    numbers = [(1 << e)-t*t for t in labels]
    assert np.array_equal(prime, [bool(fmpz(n).is_prime()) for n in numbers])
    hits = np.array([odd_pairs(n) for n in numbers], dtype=np.uint8)
    # Independent parity from signed 4u²+3v²+t² = 2^e representations.
    parity = np.zeros(isqrt(1 << e)+1, np.uint8)
    for _, _, t in tree(m):
        parity[abs(t)] ^= 1
    signed = np.array(labels)
    assert np.all(signed % 4 == 1) and np.array_equal(parity[abs(signed)], hits)
    assert np.all(prime <= hits)
    rows = signed*pow(2, -m, 7) % 7
    columns = (signed % 32)//4
    table = np.zeros((3, len(ROWS), 8), dtype=np.int32)
    for i, row in enumerate(ROWS):
        mask = rows == row
        for k, weights in enumerate((np.ones_like(prime), hits, prime)):
            np.add.at(table[k, i], columns[mask], weights[mask])
    print("m, e, viewer labels, selected labels, hits, primes", m, e, len(labels),
          *table.sum(axis=(1, 2)).tolist())
    return table


def comparisons():
    totals = np.zeros(3, dtype=int)
    cases = []
    for m, patterns, agreement in ((7, (255, 85, 85), (7, 5, 6)),
                                   (8, (0, 255, 255), (5, 7, 5))):
        before, after = counts(m), counts(m+4)
        totals += (before+after).sum(axis=(1, 2))
        changes = (before[1:] ^ after[1:]) & 1
        assert tuple(np.packbits(changes[0], axis=1).ravel()) == patterns
        same = changes[0] == changes[1]
        assert tuple(same.sum(axis=1)) == agreement
        for kind, bits in zip(("divisor pairs", "primes"), changes, strict=True):
            print(kind, *("".join(map(str, row)) for row in bits))
        print("matching cells by row", same.sum(axis=1).tolist())
        cases.append((m, before[1:], after[1:], changes, same))
    assert totals.tolist() == [2638, 842, 819]
    return cases, totals


def render(fonts):
    cases, (labels, hits, primes) = comparisons()
    agree = sum(int(case[-1].sum()) for case in cases)
    fig = plt.figure(figsize=(16, 10.3), facecolor=BG)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, 1600), ylim=(1030, 0))
    ax.set_axis_off()

    def text(x, y, label, size=13, color=WHITE, bold=False, align="left"):
        ax.text(x, y, label, va="center", ha=align, color=color, fontsize=size,
                fontproperties=fonts[int(bold)])

    def box(x, y, w, h, color, edge="none", lw=0):
        ax.add_patch(Rectangle((x, y), w, h, facecolor=color, edgecolor=edge, lw=lw))

    text(64, 60, "Three bands in Prime Grid", 27, bold=True)
    for x, shade, label in ((821, TEAL, "Parity flips"), (997, DARK, "Parity stays the same"),
                            (1279, "none", "Prime result differs")):
        outline = shade == "none"
        box(x, 50, 23, 20, shade, AMBER if outline else "none", 1.7 if outline else 0)
        text(x+34, 60, label, 12.4)
    text(65, 116, f"Prime counts follow the same parity pattern in {agree} of 48 cells. "
         "Each cell shows the earlier count → later count.", 14.6, MUTED)

    for left, title in ((64, "Values with an odd number of divisor pairs"), (835, "Prime values only")):
        text(left, 189, title, 17.3, bold=True)
    for index, (m, before, after, changes, same) in enumerate(cases):
        top = 227+317*index
        box(64, top, 1472, 1.5, "#32455b")
        text(65, top+39, f"m = {m} → {m+4}", 15, bold=True)
        text(250, top+39, f"e = {2*m+3} → {2*m+11}", 14, MUTED)
        text(1535, top+39, f"{same.sum()} of 24 cells agree", 14, GREEN, True, "right")
        for kind, left in enumerate((64, 835)):
            text(left+15, top+83, "c", 12.8, PURPLE, True, "center")
            for col in range(8):
                x = left+79+83*col
                text(x, top+83, str(1+4*col), 12.6, MUTED, True, "center")
            for i, row in enumerate(ROWS):
                y = top+132+57*i
                text(left+15, y, str(row), 14, PURPLE, True, "center")
                for col in range(8):
                    x = left+79+83*col
                    flip = changes[kind, i, col]
                    if kind == 1 and not same[i, col]:
                        box(x-39.5, y-26, 79, 52, AMBER)
                        box(x-37, y-23.5, 74, 47, BG)
                        box(x-35, y-21.5, 70, 43, TEAL if flip else DARK)
                    else:
                        box(x-39.5, y-26, 79, 52, TEAL if flip else DARK)
                    label = f"{before[kind,i,col]} → {after[kind,i,col]}"
                    text(x, y, label, 11.9, BG if flip else WHITE, True, "center")

    box(64, 861, 1472, 1.5, "#32455b")
    text(65, 905, f"Across {labels:,} values in these bands, {hits} have an odd number of divisor pairs. "
         f"Of those, {primes} are prime and {hits-primes} are composite.", 13.4, bold=True)
    text(65, 951, "N = 2ᵉ − t²   ·   e = 2m + 3   ·   Signed t leaves remainder 1 modulo 4 and is coprime to 3.", 12.7, MUTED)
    text(65, 988, "Rows use c = t × 2⁻ᵐ mod 7. Columns use t mod 32. Each mirrored pair of pixels counts once.", 12.7, MUTED)
    fig.savefig(OUTPUT, dpi=240, facecolor=BG)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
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
