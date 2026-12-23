"""Check a low/high separation of complete centered wheel words."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisternary import content_counts
from quadratic_line_radius_strip_singular_grid_cmspintail import factors
from structure import primes_through
from theta_decode import Field, powers


RESIDUES = (1, 17, 23)
DIMENSION = 180


def prime_counts(low, high):
    """Count primes in the three usable classes in [low,high)."""
    small = primes_through(isqrt(high-1))
    counts = []
    for residue in RESIDUES:
        start = low + (residue-low) % 24
        length = (high-start+23)//24
        flags = bytearray([1])*length
        for p in small[2:]:
            index = (-start*pow(24, -1, p)) % p
            if start + 24*index == p:
                index += p
            if index < length:
                flags[index::p] = bytes(1+(length-1-index)//p)
        counts.append(flags.count(1))
    return counts


def slice_sizes(z):
    unit = 1 << 14
    per_row = []
    for row in (0, 1):
        low = 4096+24*(256*row+z)
        high = low+24
        inside = isqrt(max(0, 2*low*low-unit*unit))
        outside = 1+isqrt(min(high*high, 2*high*high-unit*unit//8)-1)
        per_row.append(outside-inside)
    return sum(2*v for v in per_row), sum(2*((2*v+2)//3) for v in per_row)


def constants():
    check = primes_through(65535)
    assert prime_counts(5, 65536) == [sum(p % 24 == r for p in check) for r in RESIDUES]
    available = prime_counts(1 << 23, 1 << 27)
    slices = [slice_sizes(z) for z in range(256)]
    slots = max(active for raw, active in slices)
    need = DIMENSION*(slots//2 + 1)
    assert sum(available) >= need
    bits = 47695 + 27*need
    assert bits + 27*DIMENSION + 256 < 54_999_985
    assert 2*bits + 256 < 111_490_645
    assert min(slices)[0]*680 + max(slices)[0] <= (1 << 24)+1
    print("Primes per residue, needed, bit ceiling", available, need, bits)
    print("Smallest, largest slice, max selected", min(slices), max(slices), slots)
    bad = Fraction()
    for up in range(4, DIMENSION+1):
        nearby = sum(comb(DIMENSION, i) for i in range(min(2*up, DIMENSION)+1))
        bad += Fraction(2*slots*nearby, 1 << (23*up))
    diagonal = Fraction(1, 5 << 20)
    print("Bad pair charge per vertex, diagonal lower", float(bad), float(diagonal))
    assert bad < Fraction(1, 1 << 28)
    assert diagonal-bad > Fraction(1, 1 << 23)
    print("Rank exceeds 2^", DIMENSION-25-23)


def all_vertices():
    # A weight-decreasing neighbor removes one bit. At equal weight
    # only half the swaps are earlier, averaged over the whole cube.
    weighted = sum(comb(DIMENSION, w)*(2*w+w*(DIMENSION-w)) for w in range(DIMENSION+1))
    mean_one = Fraction(weighted, 2 << DIMENSION)
    assert mean_one == Fraction(8235, 2)
    slots = max(slice_sizes(z)[1] for z in range(256))
    first = Fraction(2*slots, 1 << 23)*mean_one
    rest = Fraction()
    for up in range(2, DIMENSION+1):
        nearby = sum(comb(DIMENSION, i) for i in range(min(2*up, DIMENSION)+1))
        rest += Fraction(2*slots*nearby, 1 << (23*up))
    assert first+rest < 22
    assert (1 << DIMENSION) > (1 << 152)*(5 << 20)*(1+2*22)
    print("Mean one-bit neighbors, edge terms", float(mean_one), float(first), float(rest))

    checked = 0
    for n in range(1, 6):
        edges = list(combinations(range(n), 2))
        for mask in range(1 << len(edges)):
            degree = [0]*n
            for i, (x, y) in enumerate(edges):
                if mask >> i & 1:
                    degree[x] += 1
                    degree[y] += 1
            probability_sum = sum(Fraction(1, d+1) for d in degree)
            assert probability_sum >= Fraction(n*n, n+2*mask.bit_count())
            checked += 1
    print("Graph local-minimum bounds", checked)


def roots(depth):
    modulus = 1 << depth
    by_square = {x*x % (2*modulus): x for x in range(1, modulus, 4)}
    return [by_square[(1-modulus+8*t*t) % (2*modulus)] for t in range(modulus//2)]


def dyadic():
    checks = collisions = 0
    for depth in range(6, 12):
        root = roots(depth)
        length = len(root)
        modulus = 2*length
        for start in range(length if depth <= 7 else 1):
            for h in range(1, length):
                first = root[(start+h) % length] - root[start]
                for k in range(1, length):
                    second = root[(start+h+k) % length] - root[(start+k) % length]
                    difference = (second-first) % modulus
                    expected = min(modulus, 8*(h & -h)*(k & -k))
                    assert (difference & -difference or modulus) == expected
                    checks += 1
        for odd in (3, 5, 7, 15, 17, 31):
            sizes = Counter((x % odd, 2*t % odd) for t, x in enumerate(root))
            actual = sum(n*n for n in sizes.values())
            bound = length + 2*sum(modulus//odd + 4*(h & -h)
                                     for h in range(1, (length-1)//odd+1))
            assert actual <= bound
            collisions += 1
    print("Second differences and low collision sums", checks, collisions)


def code():
    field = Field(8)
    columns = [1 + (x << 1) + (field.power(x, 3) << 9) + (field.power(x, 5) << 17)
               for x in range(16)]
    words = [0]
    for column in columns:
        words.extend([w ^ column for w in words])
    minimum = min(i.bit_count() for i, v in enumerate(words) if i and not v)
    shorter = min(i.bit_count() for i, v in enumerate(words) if i and v % (1 << 17) == 0)
    print("16-point restriction, distance full and shortened", minimum, shorter)
    assert minimum >= 8 and shorter >= 6
    cubes = [field.power(x, 3) for x in range(DIMENSION)]
    totals = {}
    for c in range(2, DIMENSION):
        for b in range(1, c):
            for a in range(b):
                key = (a ^ b ^ c, cubes[a] ^ cubes[b] ^ cubes[c])
                if key in totals:
                    six = totals[key] + (a, b, c)
                    fifth = 0
                    for x in six:
                        fifth ^= field.power(x, 5)
                    assert len(set(six)) == 6 and fifth
                    print("Omitted fifth moment witness", six, fifth)
                    return
                totals[key] = (a, b, c)
    raise AssertionError("Missing triple collision")


def paired_lifts():
    checked = 0
    for p in (17, 23, 41, 47, 73, 97):
        root = next(r for r in range(p) if r*r % p == 2)
        for stride in (1, 4, 12):
            x = (-stride*pow(2, -1, p)) % p
            y = (-x*pow(root, -1, p)) % p
            assert y and (x+stride-root*y) % p == 0
            for i in (0, 1):
                for v in range(p):
                    values = [2*(y+p*v)**2 - (x+stride*i+p*u)**2 for u in range(p)]
                    assert all(n % p == 0 for n in values)
                    assert sum(n % (p*p) == 0 for n in values) == 1
                    checked += len(values)
    for scale in (1, 17):
        n = 7*scale**2
        assert n % 24 == 7 and content_counts(scale, 2*scale)[0] % 2 == 1
        assert sum(n % u == 0 for u in range(1, isqrt(n)+1)) % 2 == 1
    print("Paired lift tests, nonzero controls", checked, 7, 7*17**2)


def field_rank(matrix, field):
    pivots = {}
    for row in matrix:
        for j, value in enumerate(row):
            if not value:
                continue
            if j not in pivots:
                scale = field.inverse(value)
                pivots[j] = [field.mul(scale, x) for x in row]
                break
            row[:] = [x ^ field.mul(value, b) for x, b in zip(row, pivots[j])]
    return len(pivots)


def small_matrix(depth):
    unit = 1 << depth
    size = 40*unit
    low_classes = defaultdict(list)
    for t, x in enumerate(roots(depth)):
        low_classes[x % 3, 2*t % 15].append((x, 2*t))
    (rx, ry), rows = max(low_classes.items(), key=lambda item: len(item[1]))
    columns = [(u, v) for u in range(10) for v in range(10, 25)
               if (rx+unit*u) % 3 == 1 and (ry+unit*v) % 3 and (ry+unit*v) % 5]
    field = Field(8)
    tags = powers(field, field.generator(17), 17)
    matrix = []
    stats = Counter()
    for a, b in rows:
        words = []
        for u, v in columns:
            x0, y0 = a+unit*u, b+unit*v
            rank = direct = formula = 0
            for y in (y0, y0+3*size//8):
                for i in range(-4, 4):
                    x = x0 + i*size//4
                    n = 2*y*y-x*x
                    if abs(x) >= y or not size*size//8 <= n < size*size:
                        continue
                    assert (n+1) % (2*unit) == unit and n % 5
                    stats["slots"] += 1
                    stats["negative"] += x < 0
                    stats["holes"] += x % 3 == 0
                    count = content_counts(x, y)
                    divisors = 1
                    for _, e in factors(n):
                        divisors *= e+1
                    expected = bool(x % 3 and divisors//2 % 2)
                    assert count[0] % 2 == expected
                    if count[0] % 2:
                        direct ^= tags[rank]
                    if expected:
                        formula ^= tags[rank]
                    rank += 1
            assert direct == formula
            words.append(direct)
        matrix.append(words)
    answer = field_rank(matrix, field)
    assert answer >= 2 and stats["holes"] and stats["negative"]
    print("Depth, rows, columns, rank, positions", depth, len(rows), len(columns), answer, dict(stats))


if __name__ == "__main__":
    constants()
    all_vertices()
    dyadic()
    code()
    paired_lifts()
    small_matrix(6)
    small_matrix(7)
