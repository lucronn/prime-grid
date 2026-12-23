"""Independent row scan and cell-by-cell check of the 13-prime diagonal counts."""

from argparse import ArgumentParser
from collections import Counter
from csv import DictReader
from hashlib import sha256
from itertools import combinations, product
from math import isqrt
from pathlib import Path


SAVED = (14_933_623, 30_030)
LIMIT = 536_838_145
INDEX = range(13)
CELLS = [(r, j) for r in INDEX for j in INDEX]
BITS = {(r, j): 1 << (13*r + j) for r, j in CELLS}
ROWS = [sum(BITS[r, j] for j in INDEX) for r in INDEX]
COLUMNS = [sum(BITS[r, j] for r in INDEX) for j in INDEX]
FULL = sum(ROWS)
DIAGONALS = [
    sum(bit for (r, j), bit in BITS.items() if r + sign*(j-6) == d)
    for sign in (1, -1) for d in range(-6, 19)
]
# All windows have step a multiple of six. The shift by six from x
# to j preserves both parity and the class mod three.
COLUMN_MASKS = [
    sum(COLUMNS[j] for j in INDEX if j % 2 == parity and j % 3 != excluded)
    for parity, excluded in product(range(2), range(3))
]


def divisors(limit):
    prime = bytearray([1]) * (limit + 1)
    for n in range(2, limit + 1):
        if prime[n]:
            yield n
            for k in range(n*n, limit + 1, n):
                prime[k] = 0


PRIMES = tuple(divisors(isqrt(LIMIT + 6)))


def by_trial_division(n):
    assert 169 < n <= LIMIT + 6
    for p in PRIMES:
        if p*p > n:
            return True
        if n % p == 0:
            return False
    return True


def source_image(first, step):
    return sum(bit for (r, j), bit in BITS.items() if by_trial_division(first + r*step + j - 6))


def windows():
    with Path(__file__).with_name("prime_thirteen.csv").open(newline="") as stream:
        for row in DictReader(stream):
            a, d = int(row["first"]), int(row["step"])
            length = int(row["length"])
            assert d % 30_030 == 0 and d > 0 and length >= 13
            assert a + (length - 1)*d == int(row["last"]) <= LIMIT
            for t in range(length - 12):
                yield a + t*d, d


# The two 25-vectors of diagonal requirements fit in 50 base-32 digits.
# An individual count or capacity is at most 13. In a subtraction,
# the first underflow sets the high bit of its digit. Thus testing those
# bits implements all 50 lower or upper bounds at once.
HIGH = sum(16 << (5*i) for i in range(50))
DEBIT = {(r, j): (1 << (5*(r+j))) + (1 << (5*(25+r+12-j))) for r, j in CELLS}

# Track partial pictures by the number of occupied center cells. Encode
# this histogram as a polynomial evaluated at 2^170: even after combining
# both checkerboards the total is bounded by 2^169, so no carry is possible.
WIDTH = 170


def checkerboard(source, allowed, color):
    """Scan rows, merging prefixes with identical remaining diagonal sums."""
    cells = [(r, j) for r, j in CELLS if (r+j) % 2 == color]
    demand = sum(DEBIT[c] for c in cells if BITS[c] & source)
    # Build row options and capacities from below. Ignore cells on any
    # initially empty diagonal, even when the column mask permits them.
    rows = []
    capacity = 0
    for r in reversed(INDEX):
        future = capacity
        options = [(0, 0, 0)]
        for j in INDEX:
            bit = BITS[r, j]
            debit = DEBIT[r, j]
            if (r+j) % 2 != color or not bit & allowed or (demand-debit) & HIGH:
                continue
            capacity += debit
            shift = WIDTH if j == 6 else 0
            options += [(v+debit, mask | bit, k+shift) for v, mask, k in options]
        rows.append((future, options))

    if (capacity-demand) & HIGH:
        return 0, 0, 0
    frontier = {demand: (1, 0, 0)}
    for future, options in reversed(rows):
        updated = {}
        for need, (hist, forced, possible) in frontier.items():
            for cost, sites, shift in options:
                after = need - cost
                if after & HIGH or (future-after) & HIGH:
                    continue
                old_hist, old_all, old_any = updated.get(after, (0, FULL, 0))
                updated[after] = (
                    old_hist + (hist << shift),
                    old_all & (forced | sites),
                    old_any | possible | sites,
                )
        frontier = updated
    return frontier.get(0, (0, 0, 0))


def row_counts(source, masks):
    total, forced, possible = 0, FULL, 0
    for allowed in masks:
        a, af, ap = checkerboard(source, allowed, 0)
        if not a:
            continue
        b, bf, bp = checkerboard(source, allowed, 1)
        if b:
            total += a*b
            forced &= af | bf
            possible |= ap | bp
    hist = [(total >> (WIDTH*k)) % (1 << WIDTH) for k in range(14)]
    assert sum(hist) and total >> (14*WIDTH) == 0
    return hist, forced, possible


def fill(chosen, free, constraints):
    """Assign a single cell, then repeatedly saturate constrained lines."""
    while True:
        before = free
        active = []
        for line, total in constraints:
            remaining = free & line
            need = total - (chosen & line).bit_count()
            available = remaining.bit_count()
            if need < 0 or need > available:
                return
            if need == 0 or need == available:
                free ^= remaining
                if need:
                    chosen |= remaining
            else:
                active.append((line, total))
        constraints = active
        if free == before:
            break
    if not free:
        yield chosen
        return
    bit = free & -free
    yield from fill(chosen, free ^ bit, constraints)
    yield from fill(chosen | bit, free ^ bit, constraints)


def small_moduli(source):
    equations = [(line, (source & line).bit_count()) for line in DIAGONALS]
    # A picture can omit more than one class; deduplicate by the full bitmap.
    pictures = set()
    for allowed in COLUMN_MASKS:
        pictures.update(fill(0, allowed, equations))
    return pictures


def admissible(picture, step):
    offsets = [r*step + j - 6 for (r, j), bit in BITS.items() if picture & bit]
    for p in PRIMES:
        if p > len(offsets):
            return True
        if len({d % p for d in offsets}) == p:
            return False
    raise AssertionError("Insufficient prime table")


def summary(pictures):
    hist = [0]*14
    forced, possible = FULL, 0
    for image in pictures:
        hist[(image & COLUMNS[6]).bit_count()] += 1
        forced &= image
        possible |= image
    return hist, forced, possible


def print_stats(name, stats, source):
    hist, forced, possible = stats
    assert forced & source == forced and possible & source == source
    print(name, "total", sum(hist), "counts by center occupancy 0..13", hist)
    print("  Forced primes", forced.bit_count(), "forced blanks", 169-possible.bit_count())
    print("  Forced prime mask", forced, "possible prime mask", possible)


def clues(source, alternatives):
    changed = [
        {r+1 for r, row in enumerate(ROWS) if (row & source).bit_count() != (row & image).bit_count()}
        for image in alternatives
    ]
    for k in range(14):
        choices = [c for c in combinations(range(1, 14), k) if all(rows.intersection(c) for rows in changed)]
        if choices:
            return choices
    return []


def original(source, small, local):
    assert source.bit_count() == 35
    print_stats("Unrestricted", row_counts(source, [FULL]), source)
    parity = [sum(COLUMNS[i::2]) for i in range(2)]
    print_stats("Mod 2", row_counts(source, parity), source)
    print_stats("Mod 2 and 3", summary(small), source)
    print_stats("Local", summary(local), source)
    payload = "".join(f"{image}\n" for image in sorted(local))
    print("Local bitmaps SHA-256", sha256(payload.encode()).hexdigest())
    print("Minimum rows for the center", clues(source, {v for v in local if v & COLUMNS[6] != COLUMNS[6]}))
    print("Minimum rows for the image", clues(source, local - {source}))

    # A second image with every horizontal count equal suffices to rule
    # out uniqueness without the arithmetic conditions.
    equations = [(line, (source & line).bit_count()) for line in DIAGONALS + ROWS]
    alternate = next(v for v in fill(0, FULL, equations) if v & COLUMNS[6] != COLUMNS[6])
    assert all((alternate & line).bit_count() == expected for line, expected in equations)
    print("Unrestricted alternative matching every row", alternate)


def main():
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--original", action="store_true", help="check only the original square")
    mode.add_argument("--rows", action="store_true", help="write only space-separated per-window data")
    args = parser.parse_args()

    records = []
    counts = Counter()
    for first, step in ([SAVED] if args.original else windows()):
        source = source_image(first, step)
        small = small_moduli(source)
        local = {image for image in small if admissible(image, step)}
        assert source in local and source & COLUMNS[6] == COLUMNS[6]
        if (first, step) == SAVED and not args.rows:
            original(source, small, local)
        centers = [(image & COLUMNS[6]).bit_count() for image in local]
        counts[len(local), min(centers), centers.count(13)] += 1
        records.append(f"{first} {step} {len(local)} {min(centers)} {centers.count(13)}\n")
    if args.original:
        return
    assert len(records) == len(set(records)) == 596
    data = "".join(records)
    if args.rows:
        print(data, end="")
        return
    print("CSV-order windows SHA-256", sha256(data.encode()).hexdigest())
    print("Image unique", sum(v for (n, _, _), v in counts.items() if n == 1))
    print("Center forced", sum(v for (_, k, _), v in counts.items() if k == 13))
    print("Minimum center occupancy", min(k for _, k, _ in counts))
    print("Largest local count", max(n for n, _, _ in counts))


if __name__ == "__main__":
    main()
