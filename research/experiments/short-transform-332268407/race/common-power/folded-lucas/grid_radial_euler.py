"""Ordinary-divisor weights for counting and locating screened Proth hits."""
from itertools import combinations, product
from math import comb, gcd, isqrt, prod
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_radial_trace import weighted
from grid_record_pixels import viewer_rows
from proth_eta import EXPONENT


SURVIVORS = 4_788_964


def encode(positions, size):
    """Positions are ranks in increasing order. Retain both ranks for a pair."""
    r = len(positions)
    if r == 0:
        return 0
    if r == 1:
        return 1 + positions[0]
    if r == 2:
        first, second = positions
        return size + 1 + comb(second, 2) + first
    return size + comb(size, 2) + 1 + (r - 3)*size + positions[0]


def decode(word, size):
    if word == 0:
        return 0, ()
    if word <= size:
        return 1, (word - 1,)
    index = word - size - 1
    if index < comb(size, 2):
        second = (1 + isqrt(1 + 8*index)) // 2
        return 2, (index - comb(second, 2), second)
    extra, first = divmod(index - comb(size, 2), size)
    return 3 + extra, (first,)


def local_weights(n, m, power=1):
    """Enumerate ordinary divisors of a small label, then count their multiples."""
    divisors = []
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            divisors.append(d)
            if d*d != n:
                divisors.append(n // d)
    exponent = 3*m // 4
    return [(a, (a * sum(d % a == 0 for d in divisors)**exponent)**power)
            for a in divisors]


def fold(rows, size):
    """Return the two integer sums via independent label events in rank order."""
    total = empty = 1
    singles = pairs = count = first = second_bonus = 0
    for index, yes, weight in rows:
        no = weight - yes
        first = first*weight + index*empty*yes
        second_bonus = second_bonus*no + comb(index, 2)*singles*yes
        count = count*weight + total*yes
        pairs = pairs*no + singles*yes
        singles = singles*no + empty*yes
        empty *= no
        total *= weight
    many = total - empty - singles - pairs
    numerator = first + singles + (size + 1)*pairs + second_bonus
    numerator += (size + comb(size, 2) + 1)*many
    numerator += size*(count - singles - 2*pairs - 3*many)
    return numerator, total


def literal(indices, labels, tables):
    """All divisors of the small product, scored directly by label divisibility."""
    numerator = total = 0
    for choices in product(*(tables[i] for i in indices)):
        a = prod(d for d, weight in choices)
        mass = prod(weight for d, weight in choices)
        hits = [i for i in indices if a % labels[i] == 0]
        numerator += mass*encode(hits, len(labels))
        total += mass
    return numerator, total


def timed(function, repetitions, batch=1):
    samples = []
    for _ in range(repetitions):
        start = process_time()
        for _ in range(batch):
            result = function()
        samples.append((process_time() - start)/batch)
    return result, median(samples)*1000


def check_grid(m, addresses, power):
    labels = [1 + ((2 + 3*t) << m) for t in addresses]
    size = len(labels)
    assert all(gcd(a, b) == 1 for a, b in combinations(labels, 2))
    expected = [bool(fmpz(n).is_prime()) for n in labels]

    def proth():
        return [pow(3, (n - 1)//2, n) == n - 1 for n in labels]

    def evaluate():
        tables = [local_weights(n, m, power) for n in labels]
        rows = [(i, n**power, sum(w for _, w in tables[i])) for i, n in enumerate(labels)]
        result = fold(rows, size)
        return tables, rows, result

    flags, proth_ms = timed(proth, 7, 500)
    assert flags == expected
    (tables, rows, result), fold_ms = timed(evaluate, 5, 100 if m == 13 else 1)
    if m == 13:
        flags = viewer_rows("process.stdout.write(primeProgression(188417,8,24576).reverse());")
        assert [bool(flags[t]) for t in addresses] == expected
        previous, old_ms = timed(lambda: [weighted(n, 9) > 1 for n in labels], 1)
        assert previous == expected
        print("Viewer flags matched. Prior weighted trace CPU ms", old_ms)
    histogram = [0]*4
    maximum_error = 0
    for mask in range(1 << size):
        indices = [i for i in range(size) if mask >> i & 1]
        sums = fold([rows[i] for i in indices], size)
        assert sums == literal(indices, labels, tables)
        if len(indices) == size:
            assert sums == result
        numerator, total = sums
        hits = [i for i in indices if expected[i]]
        word = (2*numerator + total)//(2*total)
        assert decode(word, size) == (len(hits), tuple(hits if len(hits) <= 2 else hits[:1]))
        maximum_error = max(maximum_error, abs(numerator - word*total)/total)
        histogram[min(len(hits), 3)] += 1
    print("Exponent, amplification, hits by rank, subset histogram, max error",
          m, power, [i for i, hit in enumerate(expected) if hit], histogram, maximum_error)
    print("Divisors in separate labels, full product, across subsets",
          sum(map(len, tables)), prod(map(len, tables)), prod(len(table) + 1 for table in tables))
    print("Weighted fold, direct Proth CPU ms and ratio", fold_ms, proth_ms, fold_ms/proth_ms)


def controls():
    # Direct enumeration at P=41*425 includes a repeated prime in a composite.
    direct = total = 0
    labels = [41, 425]
    modulus = prod(labels)
    for a in range(1, modulus + 1):
        if modulus % a:
            continue
        cofactor = modulus // a
        tau = sum(cofactor % j == 0 for j in range(1, cofactor + 1))
        weight = a*tau**2
        direct += weight*encode([i for i, n in enumerate(labels) if a % n == 0], 2)
        total += weight
    rows = [(i, n, sum(w for _, w in local_weights(n, 3))) for i, n in enumerate(labels)]
    assert fold(rows, 2) == (direct, total)

    m, size = EXPONENT, SURVIVORS
    exponent = 3*m // 4
    assert m == 332_192_807 and exponent == 249_144_605
    assert m + 1 - exponent == 83_048_203
    assert 3*exponent > 2*(m + 28 + 41_524_072)
    assert size < 2**23 and size*(size - 1) + 2 > 2**44
    upper = size + comb(size, 2) + (size - 2)*size
    assert upper < 2**45
    print("Rank count, output upper bound, bits", size, upper, upper.bit_length())
    rng = Random(612991)
    for i in range(10_000):
        r = (0, 1, 2, 3, size, rng.randrange(3, size))[i % 6]
        if r <= 2:
            positions = sorted(rng.sample(range(size), r))
            word = encode(positions, size)
        else:
            positions = [rng.randrange(size - r + 1)]
            word = size + comb(size, 2) + 1 + (r - 3)*size + positions[0]
        assert decode(word, size) == (r, tuple(positions))
    for pair in ((0, 1), (0, size - 1), (size - 2, size - 1)):
        assert decode(encode(pair, size), size) == (2, pair)
    print("Synthetic code checks", 10_003)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    controls()
    check_grid(13, [0, 1, 2, 3, 4, 6, 7], 8)
    check_grid(31, [0, 1, 5, 6, 11, 28, 36], 1)
