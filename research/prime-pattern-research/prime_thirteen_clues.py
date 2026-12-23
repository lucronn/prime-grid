"""Find the minimum positive square clues for the saved 13-prime progression."""
import argparse
import json
from collections import defaultdict
from hashlib import sha256
from itertools import product
from math import gcd, isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
from gmpy2 import jacobi
import numpy as np

from prime_thirteen_copies import GRID, SPAN, START, STEP, PERIOD, YES

HERE = Path(__file__).resolve().parent
SMALL = (2, 3, 5, 7, 11, 13)
COLUMNS = (7, 9, 11, 12)
CROSS = (2, 5, 12)
# Column numbers, one-based, for each of the thirteen rows.
SHORTEST = ((4,12), (9,), (10,), (5,6), (8,), (13,), (2,8), (9,), (12,),
            (4,5), (12,), (13,), (5,6))
# The range replay identified this list among those lasting as long as all
# 40 positives on the three crosshairs. Its minimality uses the original grid.
SHOWN_CROSS = ((12,), (4,9), (12,), (5,12), (3,11), (12,), (2,5), (2,12), (5,12),
               (5,12), (12,), (6,13), (5,12))


def kernel(d):
    for square in (9, 4):
        if d % square == 0:
            return d // square
    return d


CELLS = list(dict.fromkeys((i, kernel(j-i)) for i, j in YES))
ROWS = [sum(1 << k for k, (r, d) in enumerate(CELLS) if r == i) for i in range(13)]


def rivals(good, flips, grid=GRID, *, first_block=0):
    """Record exact failures on the starts with the given Jacobi pattern."""
    good = np.array(good) + first_block*PERIOD
    blocks = (grid-SPAN)//PERIOD + 1 - first_block
    starts = np.arange(blocks)[:, None] * PERIOD + good
    # Pack into two words. No row crosses a word boundary at cell 63.
    low, high = (np.zeros(starts.shape, dtype=np.uint64) for _ in range(2))
    for p in range(17, isqrt(grid)+1, 2):
        if not fmpz(p).is_prime():
            continue
        losses = sum(1 << k for k, (_, d) in enumerate(CELLS) if pow(d*STEP, p//2, p) == p-1)
        inverse = pow(-PERIOD, -1, p)
        offsets = np.arange(0, len(starts), p)[:, None]
        for i, row in enumerate(ROWS):
            mask = row & losses
            if not mask:
                continue
            first = (good + i*STEP)*inverse % p
            if p >= len(starts):
                c, = np.nonzero(first < len(starts))
                r = first[c]
            else:
                indices = first + offsets
                b, c = np.nonzero(indices < len(starts))
                r = indices[b, c]
            if i == 12:
                high[r, c] |= mask >> 63
            else:
                low[r, c] |= mask
    low |= flips % (1 << 63)
    high |= flips >> 63
    assert not np.any(low[starts == START] | high[starts == START])
    selected = (starts <= grid-SPAN) & (starts != START)
    return starts[selected], low[selected], high[selected]


def cell(i, j):
    return CELLS.index((i, kernel(j-i)))


def pattern_classes():
    classes = defaultdict(list)
    for a in range(1, PERIOD, 2):
        if gcd(a, STEP) != 1:
            continue
        negative = sum(1 << k for k, (r, d) in enumerate(CELLS)
                       if jacobi(STEP*d, a+r*STEP) < 0)
        classes[negative].append(a)
    assert sum(map(len, classes.values())) == 23040
    return classes


def check_domain(clues, classes):
    """Every nonunit start loses a clue. Every possible unit start is in class zero."""
    assert set(clues) <= set(YES)
    for p in SMALL:
        assert {i % p for i, j in clues if (j-i) % p} == set(range(p))
    mask = sum(1 << k for k in {cell(i, j) for i, j in clues})
    assert [b for b in classes if not b & mask] == [0]


def fails(data, k):
    _, low, high = data
    return (low >> k) & 1 if k < 63 else (high >> (k-63)) & 1


def line_winners(data, cross):
    """Count rivals missed by every one of the 8,192 subsets."""
    support = np.zeros(len(data[0]), dtype=np.uint16)
    for i, j in YES:
        locations = (1 << j) | ((1 << i) if cross else 0)
        support |= fails(data, cell(i, j)).astype(np.uint16) * locations
    counts = np.bincount(support, minlength=8192)
    for i in range(13):
        table = counts.reshape(-1, 2, 1 << i)
        table[:, 1] += table[:, 0]
    size = 3 if cross else 4
    winners = []
    for mask, value in enumerate(counts[::-1]):
        if not value and mask.bit_count() <= size:
            winners.append(tuple(i+1 for i in range(13) if mask >> i & 1))
    return sorted(winners)


def members(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask -= bit


def project(data, keys):
    codes = np.zeros(len(data[0]), dtype=np.uint64)
    for index, k in enumerate(keys):
        codes |= fails(data, k) << index
    return codes


def minimum_sets(codes, width):
    """Branch on the shortest unmet constraint, assigning its first chosen bit."""
    winners = set()
    best = width

    def visit(chosen, free, remaining):
        nonlocal best
        size = chosen.bit_count()
        if not len(remaining):
            if size < best:
                best = size
                winners.clear()
            if size == best:
                winners.add(chosen)
            return
        if size >= best:
            return
        projected = remaining & free
        shortest = int(projected[np.argmin(np.bitwise_count(projected))])
        for index in members(shortest):
            bit = 1 << index
            free ^= bit
            visit(chosen | bit, free, remaining[remaining & bit == 0])

    visit(0, (1 << width)-1, codes)
    return sorted(winners)


def restricted(data, other, classes, positions, cross):
    groups = defaultdict(list)
    for i, j in YES:
        if j+1 in positions or (cross and i+1 in positions):
            groups[cell(i, j)].append((i, j))
    codes = np.concatenate([project(d, groups) for d in (data, other)])
    assert codes.min() > 0
    masks = minimum_sets(codes, len(groups))
    solutions = []
    choices = list(groups.values())
    for mask in masks:
        for clues in product(*(choices[k] for k in members(mask))):
            check_domain(clues, classes)
            solutions.append(tuple(sorted(clues)))
    result = len(solutions[0]), len(masks), len(solutions)
    assert result == ((22, 78, 166) if cross else (24, 2, 16))
    print("Positions, minimum, kernels, lists", positions, result)
    return sorted(solutions)


def witnesses(clues, data, other):
    """Verify each rival against all the chosen cells at its prime divisors."""
    keys = [cell(*pair) for pair in clues]
    lost = {}
    for panel in (data, other):
        codes = project(panel, keys)
        single = (codes & (codes-1)) == 0
        assert codes.min() > 0
        for a, bit in zip(panel[0][single], codes[single], strict=True):
            k = int(bit).bit_length()-1
            lost[k] = min(lost.get(k, GRID), int(a))

    records = []
    for k, (i, j) in enumerate(clues):
        p = START+i*STEP
        root = int(fmpz(START+j*STEP).sqrtmod(p))
        assert (root*root - START - j*STEP) % p == 0
        # Show the shared 86-of-87 rival whenever its unique missing cell is hidden.
        a = 139_300_327 if (i, j) == (1, 8) else lost[k]
        bad = []
        for r, c in clues:
            factors = fmpz(a+r*STEP).factor()
            obstruction = [int(q) for q, _ in factors if jacobi(a+c*STEP, int(q)) == -1]
            if obstruction:
                bad.append((r, c))
                prime = min(obstruction)
        assert bad == [(i, j)]
        records.append([i+1, j+1, root, a, prime])
    return records


def unrestricted(data, classes):
    clues = [(r, c-1) for r, columns in enumerate(SHORTEST) for c in columns]
    assert len(clues) == 18
    check_domain(clues, classes)
    assert project(data, [cell(*p) for p in clues]).min() > 0
    a, low, high = data
    few = np.bitwise_count(low) + np.bitwise_count(high) <= 2
    small = [(int(start), int(x), int(y)) for start, x, y
             in zip(a[few], low[few], high[few], strict=True)]
    assert small == [(1216543, 0, 5), (23148823, 0, 6), (139300327, 256, 0)]
    assert [m.bit_count() for m in ROWS] == [5,4,5,7,5,6,5,7,4,5,4,6,3]
    print("18 clues work. Rival constraints of size one and two", small)
    return clues


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="skip the unrestricted lower bound")
    parser.add_argument("--viewer", action="store_true", help="print the selected examples as JSON")
    args = parser.parse_args()
    ctx.threads = 1
    assert len(CELLS) == 66 and len(YES) == 87
    assert all(fmpz(START+i*STEP).is_prime() for i in range(13))
    classes = pattern_classes()
    flips = (1 << cell(0, 11)) | (1 << cell(11, 0))
    assert len(classes[0]) == len(classes[flips]) == 180
    data = rivals(classes[0], 0)
    other = rivals(classes[flips], flips)
    assert len(data[0]) == 803911 and len(other[0]) == 803908
    assert line_winners(data, False) == [COLUMNS]
    assert line_winners(data, True) == [CROSS, (4, 6, 9), (4, 9, 11)]
    for triple in ((4, 6, 9), (4, 9, 11)):
        keys = [cell(i, j) for i, j in YES if i+1 in triple or j+1 in triple]
        misses = other[0][project(other, keys) == 0]
        print("Other triples and rivals", triple, misses)
        assert 15_724_183 in misses
    cross = tuple((r, c-1) for r, columns in enumerate(SHOWN_CROSS) for c in columns)
    assert cross in restricted(data, other, classes, CROSS, True)
    sets = [unrestricted(data, classes),
            restricted(data, other, classes, COLUMNS, False)[0], cross]
    examples = [witnesses(clues, data, other) for clues in sets]
    if args.viewer:
        print(json.dumps(examples, separators=(",", ":")))
    viewer = HERE / "prime_thirteen_clues.html"
    if viewer.exists():
        encoded = viewer.read_text().split("const examples = ", 1)[1].split(";", 1)[0]
        assert json.loads(encoded) == examples
    if args.quick:
        return
    with TemporaryDirectory() as directory:
        path = Path(directory) / "rivals"
        records = np.stack((data[0].astype(np.uint64), data[1], data[2]), axis=1)
        print("Rival records SHA-256", sha256(records).hexdigest(), flush=True)
        records.tofile(path)
        binary = Path(directory) / "bound"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             HERE / "prime_thirteen_clues.cpp", "-o", binary], check=True)
        run([binary, path], check=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
