"""Bounds for a joint observer of all fourth-power rows' shifted flags."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt
from pathlib import Path

from gfn_family_four_dyadic_cap import CUTOFF, PROGRESSION, QUOTA, check_constants, finite_bound


ROWS = 4_093_353
LOW, HIGH = 589_415_146_570, 640_079_089_663
MAX_MINOR = 256
FULL_GRID = 1 << 30


def root_floor(value, exponent):
    lo, hi = 0, 1 << 40
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**exponent <= value:
            lo = mid
        else:
            hi = mid
    assert lo**exponent <= value < (lo + 1)**exponent
    return lo


def small_minor_excess():
    """Count possible partners in each of the first 15 nontrivial classes."""
    assert HIGH < 2 * LOW and HIGH < 5**17
    excess = 0
    for e in range(2, 17):
        phi = sum(gcd(j, e) == 1 for j in range(1, e))
        partners = 0
        for a in range(7):
            scale = 5 << a
            span = 1 + root_floor(HIGH // scale, e) - root_floor(LOW // scale, e)
            partners += 2 * (span // 6) + min(2, 1 + span % 6 // 2)
        excess += phi * (phi * partners - 1)
    return excess


def progression_mass(first):
    """Brun–Titchmarsh followed by summation by parts."""
    block = first // 40
    log_lower = (block.bit_length() - 1) * F(56, 81)
    assert log_lower > 0
    return 4 * (1 + F(block, first)) / (log_lower * (first - 1))


def incidence_sum(path):
    """Only the already published 40-bit census enters the refinement."""
    import numpy as np
    from gfn_family_four_even_census import REFERENCE
    from gfn_family_four_even_order import load

    live = load(path, "<u8", REFERENCE[40][2])
    assert len(live) == ROWS and (int(live[0]), int(live[-1])) == (LOW, HIGH)
    assert (live[1:] > live[:-1]).all()
    best = np.full(ROWS, ROWS, dtype=np.uint32)
    for p in range(5, 432, 2):
        if any(p % divisor == 0 for divisor in range(2, isqrt(p) + 1)):
            continue
        rows = np.flatnonzero(live % p == 0)
        singles = rows[live[rows] % (p * p) != 0]
        best[singles] = np.minimum(best[singles], 2 * len(rows))
    print("Rows improved, incidence sum", int((best < ROWS).sum()), int(best.sum()))
    return int(best.sum())


def ceilings(cutoff, d, incidence, excess):
    assert cutoff % PROGRESSION == 0
    first = cutoff // PROGRESSION
    mass = progression_mass(first)
    large = F(15 * (MAX_MINOR - 16) * d, first - MAX_MINOR)
    worst = ((ROWS + excess) * mass + large) / d**2
    total = ((incidence + ROWS * excess) * mass + ROWS * large) / d**2
    return worst, total


def exhibit(incidence):
    check_constants()
    excess = small_minor_excess()
    print("Small minor excess", excess)
    for cutoff, quota in ((CUTOFF, QUOTA), (1 << 85, QUOTA - 11_413)):
        for d in (1, 2):
            worst, total = ceilings(cutoff, d, incidence, excess)
            for sites in (24, 224, FULL_GRID):
                slots = sites * total
                relative = sites * max(worst, total / quota)
                joint = relative + finite_bound() * ROWS / (d * quota)
                assert joint < F(1, 1000)
                if sites == 224:
                    assert slots < F(1, 1000)
                print("Cut, d, sites, grid ppm, equal-rate slots, joint ppm (rounded)",
                      cutoff, d, sites, f"{float(relative * 10**6):.10f}",
                      f"{float(slots):.9f}", f"{float(joint * 10**6):.10f}")


def small_check():
    """Dependent rows with a nonunit minor, keeping the entire flag array."""
    vectors = ((1, 0), (0, 1), (1, 1), (1, 2))
    for t in (4, 5, 6):
        observed = Counter()
        survivors = [Counter() for _ in vectors]
        for x, y in product(range(t), repeat=2):
            residues = [(a * x + b * y) % t for a, b in vectors]
            flags = tuple(r == 1 for r in residues)
            observed[flags] += 1
            for counts, r in zip(survivors, residues, strict=True):
                if r:
                    counts[flags] += 1
        for (a, b), counts in zip(vectors, survivors, strict=True):
            assert counts.total() == t * (t - 1)
            distance = sum(abs(F(n, t**2) - F(counts[key], counts.total()))
                           for key, n in observed.items()) / 2
            excess = sum(gcd(t, abs(a * v - b * u)) - 1 for u, v in vectors
                         if (u, v) != (a, b))
            assert 0 < distance <= F(len(vectors) + excess, t * (t - 1))
    print("12 exact conditional flag distributions passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", nargs="?", type=Path)
    args = parser.parse_args()
    small_check()
    exhibit(ROWS**2)
    if args.live:
        exhibit(incidence_sum(args.live))
