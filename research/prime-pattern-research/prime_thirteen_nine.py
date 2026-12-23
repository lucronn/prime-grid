"""Compare the seven- and nine-row runs of consecutive primes eight apart."""

from math import gcd
from pathlib import Path

from flint import fmpz
from gmpy2 import is_prime
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle

from prime_line_13 import GAP
from prime_thirteen_figure import BASE, BLUE, DARK, GOLD, INK, MUTED, TEAL

RUNS = ((13_064_633, 7), (713_747_849_123, 9))
DIVISORS = (2, 5, 2, 3, 2, 7, 2)
WIDTH = 756
HEIGHT = 1128


def verify():
    assert GAP == 30_030 and GAP % 2730 == 0
    for start, length in RUNS:
        for i in range(-1, length + 1):
            left = start + i * GAP
            assert left % 2730 == 1583
            hits = []
            for offset in range(9):
                n = left + offset
                prime = bool(fmpz(n).is_prime())
                assert prime == bool(is_prime(n))
                if prime:
                    hits.append(offset)
            assert (hits == [0, 8]) == (0 <= i < length)
            assert all((left + j) % p == 0 for j, p in enumerate(DIVISORS, 1))
            assert [gcd(left + j, GAP) for j in (2, 4, 6)] == [5, 3, 7]


def label(ax, x, y, text, size, color=INK, align="left", bold=False, mono=False):
    ax.text(x, y, text, ha=align, va="center", color=color, size=size,
            family="DejaVu Sans Mono" if mono else "DejaVu Sans",
            weight="bold" if bold else "normal")


def draw_run(ax, start, length, y):
    title = "Seven rows" if length == 7 else "Nine rows"
    label(ax, 32, y, title, 27, bold=True)
    ax.plot([220, WIDTH-32], [y, y], color=BASE, lw=1.5)
    label(ax, 228, y+36, "Left prime", 18, MUTED, "right")
    label(ax, 528, y+36, "Right prime", 18, MUTED)
    for j in range(0, 9, 2):
        label(ax, WIDTH/2 + (j-4)*30, y+36, f"+{j}" if j else "0", 16,
              TEAL if j in (0, 8) else GOLD, "center", mono=True)

    for row in range(length):
        left = start + row * GAP
        cy = y + 72 + row*39
        label(ax, 228, cy, f"{left:,}", 21.5, align="right", mono=True)
        label(ax, 528, cy, f"{left+8:,}", 21.5, mono=True)
        for j in range(9):
            cx = WIDTH/2 + (j-4)*30
            prime = j in (0, 8)
            ax.add_patch(Rectangle((cx-13.5, cy-13.5), 27, 27,
                                   facecolor=TEAL if prime else BASE, lw=0))
            if not prime:
                label(ax, cx, cy, str(DIVISORS[j-1]), 16,
                      GOLD if j%2 == 0 else MUTED, "center", bold=True)


def main():
    verify()
    fig = plt.figure(figsize=(WIDTH/72, HEIGHT/72), facecolor=DARK)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, WIDTH), ylim=(HEIGHT, 0))
    ax.axis("off")
    label(ax, 32, 49, "Consecutive primes, eight apart", 37, bold=True)
    label(ax, 32, 99, "Each row adds 30,030 to both primes. Every left prime", 23, MUTED)
    label(ax, 32, 131, "leaves a remainder of 1,583 when divided by 2,730.", 23, MUTED)
    draw_run(ax, *RUNS[0], 196)
    draw_run(ax, *RUNS[1], 567)
    ax.plot([32, WIDTH-32], [997, 997], color=BASE, lw=1.5)
    label(ax, 32, 1029, "Each inner cell shows a divisor of the number there.", 22, BLUE)
    label(ax, 32, 1063, "The numbers at +2, +4 and +6 have factors 5, 3 and 7.", 22, GOLD)
    label(ax, 32, 1097, "All these factors divide 30,030, so they repeat every row.", 22, MUTED)
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=240, facecolor=DARK)
    plt.close(fig)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()

