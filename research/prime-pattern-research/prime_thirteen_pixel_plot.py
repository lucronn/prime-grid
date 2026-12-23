"""Recheck the three highest overlaps and draw their prime pixels."""
from argparse import ArgumentParser
from decimal import Decimal
from hashlib import sha256
from pathlib import Path

from flint import fmpz
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Circle, Rectangle
import numpy as np

from mersenne import screened_probability
from prime_thirteen_pixel_forecast import CENTER, GRID, MARKS, PIXEL_DIGEST, RANGES, records


# PrimeNet status pages, 2026-12-23. None means the report was still open.
FACTORS = {
    356_185_933: None,
    391_596_763: 31_295_816_462_417_544_071,
    403_573_063: 30_070_662_886_997_711_235_559,
}
BG, CELL, TEXT, MUTED = "#091423", "#1a2b40", "#f3f7fc", "#b8cada"
HIT, MISS, OTHER, GOLD, RED = "#54e5cd", "#9c8ac9", "#8baeff", "#ffd37b", "#ff9687"


def podium(stream, path):
    rows = records(stream)
    scores = np.memmap(path, mode="r", dtype=np.uint8).reshape(len(rows), 2)
    assert sha256(scores).hexdigest() == PIXEL_DIGEST
    prize = rows["p"] >= RANGES[1][0]
    pool = prize & ((rows["k"] == 0) | (rows["k"] > 16))
    best = int(scores[pool, 0].max())
    top = rows["p"][pool & (scores[:, 0] == best)].tolist()
    assert best == 20 and top == list(FACTORS)
    return top


def verify(p):
    assert fmpz(p).is_prime()
    primes = {z for z in GRID if z and fmpz(p + z).is_prime()}
    matches = primes.intersection(MARKS)
    assert len(matches) == (34 if p == CENTER else 20)
    line = sum(GRID[z][1] == 0 for z in matches)
    print("Center, matches, line, sides, total other primes", p, len(matches), line,
          len(matches) - line, len(primes))
    if p == CENTER:
        return primes, "Original square", MUTED, "34 reference pixels"
    digits = 1 + int(Decimal(2).log10() * p)
    q = FACTORS[p]
    if q is None:
        print("Generic TF76 model, one in", 1 / screened_probability(p, 76))
        return primes, "Primality untested", GOLD, f"{digits:,} digits"
    assert 1 < q and q.bit_length() < p and fmpz(q).is_prime()
    for divisor in (q, q + 2):
        residue = pow(2, p, divisor)
        assert residue == pow(fmpz(2), p, fmpz(divisor))
        assert (residue == 1) == (divisor == q)
        print("Divisor check", p, divisor, residue)
    return primes, "Proven composite", RED, f"{digits:,} digits"


def pixel(ax, x, y, kind):
    ax.add_patch(Rectangle((x - .45, y - .45), .90, .90, color=CELL, lw=0))
    if kind == "center":
        ax.add_patch(Circle((x, y), .33, color=GOLD, fill=False, lw=2))
        ax.add_patch(Circle((x, y), .10, color=GOLD, lw=0))
    elif kind == "hit":
        ax.add_patch(Rectangle((x - .42, y - .42), .84, .84, color=HIT, lw=0))
    elif kind == "miss":
        ax.add_patch(Rectangle((x - .38, y - .38), .76, .76, edgecolor=MISS, fill=False, lw=1.3))
    elif kind == "other":
        ax.add_patch(Circle((x, y), .24, color=OTHER, lw=0))


def draw(top):
    fig = plt.figure(figsize=(16, 8.4), facecolor=BG)

    def label(x, y, text, size, color=TEXT, bold=False, align="left"):
        fig.text(x, y, text, color=color, fontsize=size, weight="bold" if bold else "normal",
                 ha=align, va="center")

    label(.037, .926, "Three exponents match 20 of the 34 prime pixels", 26, bold=True)
    label(.037, .858, "Each grid centers on a prime exponent p. The status below each match refers to 2ᵖ − 1.", 15, MUTED)
    for i, p in enumerate([CENTER, *top]):
        primes, status, color, caption = verify(p)
        mid = .143 + .238 * i
        label(mid, .757, f"p = {p:,}", 17, bold=True, align="center")
        ax = fig.add_axes([mid - .106, .316, .212, .404])
        ax.set(xlim=(-6.5, 6.5), ylim=(6.5, -6.5), aspect="equal")
        ax.axis("off")
        for z, (row, col) in GRID.items():
            if z == 0:
                kind = "center"
            elif z in MARKS:
                kind = "hit" if z in primes else "miss"
            else:
                kind = "other" if z in primes else "blank"
            pixel(ax, col, row - 7, kind)
        label(mid, .268, status, 16, color, True, "center")
        label(mid, .222, caption, 13, MUTED, align="center")

    for x, kind, text in ((.037, "center", "Center p"), (.198, "hit", "Reference prime or match"),
                          (.485, "miss", "Missed reference prime"), (.754, "other", "Other nearby prime")):
        ax = fig.add_axes([x, .122, .017, .0324])
        ax.set(xlim=(-.5, .5), ylim=(-.5, .5), aspect="equal")
        ax.axis("off")
        pixel(ax, 0, 0, kind)
        label(x + .024, .138, text, 13)
    label(.037, .054, "Each row adds 30,030 and each column adds 1.   •   5,242,042 screened exponents   •   PrimeNet, 23 December 2026", 12, MUTED)
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=200, facecolor=BG)
    plt.close(fig)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("stream", type=Path)
    parser.add_argument("pixels", type=Path)
    args = parser.parse_args()
    draw(podium(args.stream, args.pixels))

