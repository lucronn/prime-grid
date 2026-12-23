"""Check whether one corner of the paired pattern can fit in the GFN base strip."""

from fractions import Fraction
from itertools import combinations
from math import comb, gcd, prod
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import numpy as np

from prime_line_bases import FIELDS, R, grid

STEP = 30_030
GAPS = range(2, 13, 2)


def reductions():
    assert R == 2**19 and len(set(FIELDS)) == 58
    assert all(p % R == 1 and 1545 <= p//R <= 2070 for p in FIELDS)
    assert (1 + 2070*R)**5 < 2**151
    assert 5*grid.HIGH < 7*grid.LOW
    rows = grid.select(grid.axis())
    ds = [row.d for row in rows]
    print("Multiplier range", min(ds), max(ds))
    assert min(ds) >= 458 and max(ds) <= 638
    # Integrate |1 - 1800/x| from 1800 to the field label plus 1/R.
    loss = max(Fraction(255**2, 2*1545), Fraction(271**2, 2*1800))
    assert loss < 22
    assert 5*loss + 1800*Fraction(2, 5) < 830
    assert 5*loss + 1800*Fraction(2, 5)*12/STEP < 111
    for v, h in ((180, 180), (830, 110)):
        for gap in GAPS:
            vertical = {gap*e % R for e in range(-v, v+1)}
            across = {STEP*f % R for f in range(-h, h+1)}
            assert len(vertical) == 2*v+1 and len(across) == 2*h+1
            assert vertical & across == {0}
        print("Only zero in congruence box", v, h)


def vertical_counts():
    """Count possible legs a second way using field products modulo 15,015.

    Store the label sum and product residue together. Reuse all prefixes
    of length four and append a fifth field in increasing index order.
    """
    modulus = STEP // 2
    stride = 1 << 14
    codes = np.empty(comb(len(FIELDS), 5), dtype=np.uint32)
    offset = 0
    prefix = np.empty((2, comb(len(FIELDS)-1, 4)), dtype=np.int64)
    used = 0
    for last in range(4, len(FIELDS)):
        for i, j, k in combinations(range(last-1), 3):
            row = FIELDS[i], FIELDS[j], FIELDS[k], FIELDS[last-1]
            prefix[:, used] = sum(row)//R, prod(row) % modulus
            used += 1
        sums, residues = prefix[:, :used]
        p = FIELDS[last]
        end = offset + len(sums)
        codes[offset:end] = sums + p//R + stride * (residues * (p % modulus) % modulus)
        offset = end
    assert offset == len(codes)

    def count(divisor):
        # Only repeated keys contribute. Count equal-key runs in small
        # sections, moving the cut to a run boundary before advancing.
        keys = codes % (divisor * stride)
        keys.sort()
        begin = total = 0
        while begin < len(keys):
            end = min(begin + 250_000, len(keys))
            while end < len(keys) and keys[end] == keys[end-1]:
                end += 1
            _, counts = np.unique(keys[begin:end], return_counts=True)
            total += int(counts @ (counts - 1)) // 2
            begin = end
        return total

    return {m: count(m) for m in (1001, 3003, 5005, 15015)}


def main():
    reductions()
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / "corners"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             Path(__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=30)
        result = run([binary], input=" ".join(str(p//R) for p in FIELDS),
                     text=True, check=True, timeout=60, stdout=PIPE)
        print(result.stdout, end="")
    counts = vertical_counts()
    lines = result.stdout.splitlines()
    assert int(lines[0].split()[-1]) == counts[1001]
    for g, line in zip(GAPS, lines[1:], strict=True):
        expected = counts[STEP // gcd(g, STEP)]
        assert list(map(int, line.split()[-3:])) == [g, expected, 0]
    print("Independent counts match", counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
