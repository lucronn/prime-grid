"""Verify the 13-prime magic square and its radius without the constructing solver."""

from collections import Counter
from csv import DictReader, reader
from itertools import combinations, permutations, product
from math import isqrt
from pathlib import Path

POINTS = range(13)
LINE = tuple(14_933_623 + i*30_030 for i in POINTS)
BLOCKS = tuple(combinations(POINTS, 4))
THREE = range(3)


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def center(i, j):
    return LINE[(7*(i+j)) % 13]


def check_values(filename):
    with Path(__file__).with_name(filename).open(newline="") as file:
        square = [tuple(map(int, row)) for row in reader(file)]
    assert len(square) == 13 and all(len(row) == 13 for row in square)
    values = {n for row in square for n in row}
    assert len(values) == 169 and all(map(prime, values))
    diagonal = tuple(square[i][i] for i in POINTS)
    assert diagonal == LINE
    lines = square + list(zip(*square, strict=True))
    lines.extend([diagonal, tuple(square[i][12-i] for i in POINTS)])
    assert len(lines) == 28 and all(sum(row) == sum(LINE) for row in lines)
    delta = [[square[i][j]-center(i, j) for j in POINTS] for i in POINTS]
    for i, j in combinations(POINTS, 2):
        assert delta[i][j] == -delta[j][i] != 0 and delta[i][j] % 6 == 0
    radius = max(map(abs, (x for row in delta for x in row)))
    assert radius < 15_015
    print("Trial division, distinct values, sums, radius", len(values), len(lines), sum(LINE), radius)
    return delta, radius


def transversal_patterns():
    """For fixed ordered triples, list all arrays of nine possible remaining blocks."""
    latin = [tuple(x for row in rows for x in row)
             for rows in product(permutations(THREE), repeat=3)
             if all(len(set(col)) == 3 for col in zip(*rows, strict=True))]
    assert len(latin) == 12
    patterns = []
    for first, second in permutations(latin, 2):
        pairs = list(zip(first, second, strict=True))
        if len(set(pairs)) == 9:
            # The ordinal refers to the lexicographic product of the four triples.
            patterns.append(tuple(9*i + 3*x + y for i, (x, y) in enumerate(pairs)))
    assert len(set(patterns)) == len(patterns) == 72
    return patterns


PATTERNS = transversal_patterns()
USES = tuple(sum(1 << i for i, pattern in enumerate(PATTERNS) if cell in pattern)
             for cell in range(81))


def mask(points):
    return sum(1 << i for i in points)


def partitions(rest, pivot, permitted):
    """Anchor each next triple at the smallest unused point to avoid duplicates."""
    if not rest:
        yield ()
        return
    a = min(rest)
    for b, c in combinations(sorted(rest-{a}), 2):
        triple = (a, b, c)
        if (mask(triple) | pivot) in permitted:
            for following in partitions(rest-set(triple), pivot, permitted):
                yield (triple,) + following


def designs(permitted):
    # Any two blocks meet at most once. A block touches 4*(4-1) = 12 others,
    # hence every other block meets it. The nine blocks missing the pivot
    # are transversals of the four triples through it, one per pair of
    # points in the first two triples, so the other two form a Latin pair.
    point = min(POINTS, key=lambda i: sum(bool(block & (1 << i)) for block in permitted))
    pivot = 1 << point
    for groups in partitions(set(POINTS)-{point}, pivot, permitted):
        candidates = (1 << len(PATTERNS))-1
        cross = []
        for slot, (a, b, c, d) in enumerate(product(*groups)):
            block = (1 << a) | (1 << b) | (1 << c) | (1 << d)
            if block not in permitted:
                candidates &= ~USES[slot]
                if not candidates:
                    break
            cross.append(block)
        if candidates:
            base = tuple(mask(group) | pivot for group in groups)
            while candidates:
                bit = candidates & -candidates
                pattern = PATTERNS[bit.bit_length()-1]
                yield base + tuple(cross[i] for i in pattern)
                candidates ^= bit


def available_pairs(radius):
    # All numbers exceed 3. For both p±d to be prime, d is even and
    # divisible by 3. Different centers have disjoint intervals here.
    signed = {}
    labels = {}
    for p in LINE:
        signed[p] = set()
        for h in range(6, radius+1, 6):
            if prime(p+h) and prime(p-h):
                signed[p].update((h, -h))
                labels[p, h] = 1 << len(labels)
    return signed, labels


def options(block, signed, labels):
    """Start with opposite edges ab and cd and intersect possible ac values."""
    centers = [center(i, j) for i, j in combinations(block, 2)]
    ab, ac, ad, bc, bd, cd = (signed[p] for p in centers)
    for x in ab:
        if x < 0:  # Reversing all signs uses the same twelve primes.
            continue
        from_a = ac.intersection(-x-z for z in ad)
        if not from_a:
            continue
        for t in cd:
            for y in from_a:
                if t-y in bc and x-t+y in bd:
                    offsets = x, y, -x-y, t-y, x-t+y, t
                    used = 0
                    for p, h in zip(centers, offsets, strict=True):
                        used |= labels[p, abs(h)]
                    if used.bit_count() == 6:
                        yield used


def disjoint(groups, index=0, used=0):
    if index == len(groups):
        yield used
        return
    for choice in groups[index]:
        if not used & choice:
            yield from disjoint(groups, index+1, used | choice)


def census(radius):
    signed, labels = available_pairs(radius)
    permitted = {}
    for block in BLOCKS:
        choices = list(options(block, signed, labels))
        if choices:
            permitted[mask(block)] = choices
    total = feasible = assignments = 0
    prime_sets = set()
    for plane in designs(permitted):
        total += 1
        groups = sorted((permitted[b] for b in plane), key=len)
        used_sets = list(disjoint(groups))
        feasible += bool(used_sets)
        assignments += len(used_sets)
        prime_sets.update(used_sets)
    print("Radius, blocks, choices, planes, feasible, assignments, prime sets",
          radius, len(permitted), sum(map(len, permitted.values())), total,
          feasible, assignments, len(prime_sets))
    return assignments


def sixth(p, bound, divisors):
    """Sieve offsets on both sides at once, including odd offsets."""
    flags = bytearray([1])*(bound+1)
    for q in divisors:
        if q*q > p+bound:
            break
        # The caller checked p-bound exceeds every divisor in use.
        for sign in (-1, 1):
            first = (sign*p) % q
            if first <= bound:
                flags[first::q] = bytes((bound-first)//q+1)
    if flags.count(1) < 7:
        return None
    assert flags[0]
    distances = [i for i, bit in enumerate(flags) if bit and i]
    return distances[5]


def check_tight():
    delta, radius = check_values("prime_thirteen_tight.csv")
    assert radius == 1590
    distances = [h for h in range(1, radius+1) if prime(LINE[3]-h) and prime(LINE[3]+h)]
    assert distances == [216, 414, 420, 1254, 1326, 1590]
    for k, p in enumerate(LINE):
        selected = {delta[i][(2*k-i) % 13] for i in POINTS}
        assert len(selected) == 13 and sum(selected) == 0
        assert {h for h in range(-6, 7) if prime(p-h) and prime(p+h)} <= selected

    divisors = [d for d in range(2, isqrt(536_838_145+radius)+1) if prime(d)]
    counts, winners = Counter(), []
    with Path(__file__).with_name("prime_thirteen.csv").open(newline="") as source:
        for row in DictReader(source):
            n, start, step, last = map(int, row.values())
            assert start-radius > isqrt(last+radius) and last == start+(n-1)*step
            bounds = [sixth(start+i*step, radius, divisors) for i in range(n)]
            for i in range(n-12):
                window = bounds[i:i+13]
                counts[13-window.count(None)] += 1
                if None not in window:
                    winners.append((start+i*step, step, max(window)))
    assert sum(counts.values()) == 596
    assert winners == [(4943, 60060, 1026), (14933623, 30030, 1590),
                       (12501589, 3273270, 1422), (15774859, 3273270, 1422)]
    print("Independent sieve, eligible rows", sorted(counts.items()))
    print("All 13, start, step, lower bound", winners)


def check():
    delta, radius = check_values("prime_thirteen_plane.csv")
    balanced = {mask(block) for block in BLOCKS
                if all(sum(delta[i][j] for j in block) == 0 for i in block)}
    witness = next(designs(balanced), None)
    assert witness is not None
    for pair in combinations(POINTS, 2):
        edge = mask(pair)
        assert sum((edge & b) == edge for b in witness) == 1
    print("Locally balanced blocks in the supplied square", len(balanced))
    assert census(radius-6) == 0
    assert census(radius) == 1
    check_tight()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact checks")
    check()
