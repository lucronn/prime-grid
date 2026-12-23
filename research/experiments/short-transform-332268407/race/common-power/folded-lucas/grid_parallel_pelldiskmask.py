"""Select a disk candidate by a random half and a randomized parity descent."""

from fractions import Fraction
from itertools import combinations
from math import comb, factorial
from random import Random
from time import process_time

from flint import ctx, fmpz

from grid_parallel_pelldisk import T, heights
from grid_parallel_pelldiskfold import direct_count
from grid_parallel_pelldiskodds import (
    CLEAN,
    DEGREE,
    HIGH,
    LOW,
    SQUARE_PART,
    large_square_tail,
    translate,
)
from grid_strip_holdout import small_primes

CAPACITY = 1 << 23


def descend(leaves, answer):
    """Return the unique remaining leaf, including when every answer is even."""
    start, stop = 0, len(leaves)
    while stop - start > 1:
        middle = (start + stop) // 2
        if answer(leaves[start:middle]):
            stop = middle
        else:
            start = middle
    return leaves[start]


def select(clean, ask, rng):
    """Ask about trial survivors only. Dummy leaves represent zeros."""
    if len(clean) <= 1:
        return next(iter(clean), None)
    capacity = 1 << (len(clean) - 1).bit_length()
    leaves = list(clean) + [None] * (capacity - len(clean))

    def answer(group):
        return ask([t for t in group if t is not None])

    first = rng.sample(leaves, capacity // 2)
    if answer(first):
        return descend(first, answer)
    # Fresh order is essential when the total number of marks is even.
    rng.shuffle(leaves)
    return descend(leaves, answer)


def even_probability(size, marked):
    if marked % 2:
        return Fraction(1, 2)
    half = marked // 2
    bias = Fraction((-1) ** half * comb(size // 2, half), comb(size, marked))
    return (1 + bias) / 2


def failure(size, marked):
    """Exact miss probability for a fixed mark set under uniform randomization."""
    if marked % 2:
        return Fraction(0)
    return even_probability(size, marked) * Fraction(size - marked, size * (marked + 1))


def moment_floor(tolerance, degree=DEGREE):
    """Lower-bound success before charging any large square on the screened list."""
    assert degree in (6, 8)
    coefficients = [Fraction(0)]
    for k in range(1, degree + 1):
        weight = Fraction(1, 2) + Fraction(1 << (k - 1), k + 1)
        coefficients.append((-1) ** (k + 1) * weight)

    def minorant(n):
        return sum(c * comb(n, j) for j, c in enumerate(coefficients))

    for n in range(degree + 1):
        assert minorant(n) <= 1 - failure(CAPACITY, n)
    assert all(minorant(n) < 0 for n in range(degree + 1, 33))

    for k in range(2, degree + 1):
        coefficients[k] = (coefficients[k] - tolerance * abs(coefficients[k])) / factorial(k)
    coefficients.extend([Fraction(0)] * (DEGREE - degree))
    scaled = translate(coefficients, LOW * CLEAN, (HIGH - LOW) * CLEAN)
    bernstein = [
        sum(scaled[j] * Fraction(comb(i, j), comb(DEGREE, j)) for j in range(i + 1))
        for i in range(DEGREE + 1)
    ]
    assert min(bernstein) in (bernstein[0], bernstein[-1])
    return min(bernstein)


def balanced_controls():
    """Count all balanced first answers, then exhaust all masks in the fresh descent."""
    trials = 0
    for size in (2, 4, 8, 16):
        halves = [sum(1 << i for i in group) for group in combinations(range(size), size // 2)]
        misses = [0] * (size + 1)
        for mask in range(1 << size):
            leaves = [(mask >> i) & 1 for i in range(size)]
            if not descend(leaves, lambda group: sum(group) % 2):
                misses[mask.bit_count()] += 1
            trials += 1
        for n in range(size + 1):
            marked = (1 << n) - 1
            empty = sum((marked & group).bit_count() % 2 == 0 for group in halves)
            assert Fraction(empty, len(halves)) == even_probability(size, n)
            assert misses[n] * size == (0 if n % 2 else comb(size, n + 1))
            assert Fraction(empty * misses[n], len(halves) * comb(size, n)) == failure(size, n)
    print("Exhaustive descent controls", trials)


def disk_product(m, bits, strips):
    """Compute a cyclic binary product by shifting a packed x polynomial for each y."""
    count = ((1 << bits) + 13) // 15
    step = 1 << (m - 4)
    length = step << (count - 1).bit_length()
    radius = 1 << ((m + bits) // 2)
    width = radius // strips
    low = (1 << length) - 1
    left = product = limit = 0
    for i, height in reversed(list(enumerate(heights(strips)))):
        for x in range(limit, width * height):
            if x * x % 240 == 1:
                left ^= 1 << (((x * x - 1) // 240) % length)
        limit = width * height
        for y in range(i * width, (i + 1) * width):
            if y * y % 240 == 16:
                shift = ((y * y - 16) // 240) % length
                product ^= ((left << shift) & low) ^ (left >> (length - shift))
    return product, length


def reduced():
    m, bits, strips = 12, 10, 128
    q = 1 << m
    step = q // 16
    count = ((1 << bits) + 13) // 15
    top = max((i + 1) ** 2 + h * h for i, h in enumerate(heights(strips)))
    cap = ((1 << bits) * top + strips**2 - 1) // strips**2
    assert count == 69 and (cap + 13) // 15 == count + 1
    primes = list(small_primes(256))
    assert 256**3 > q << bits
    product, length = disk_product(m, bits, strips)
    rng = Random(20261219)
    grids = inputs = queries = hits = trials = successful = 0
    for k in range(1, q, 240):
        extra = k + (1 + 15 * count) * q
        if not any(p % 4 == 3 and extra % p == 0 and extra % (p * p) for p in primes):
            continue
        grids += 1
        labels = [k + (1 + 15 * t) * q for t in range(count)]
        clean = [t for t, n in enumerate(labels) if all(n % p for p in primes)]
        direct = {t for t, n in enumerate(labels) if fmpz(n).is_prime()}
        inputs += len(labels)
        hits += len(direct)
        assert direct.issubset(clean)
        c = (k + q - 17) // 240
        for t, n in enumerate(labels):
            parity = (product >> ((c + t * step) % length)) & 1
            assert parity == direct_count(n) % 2
            if t in clean:
                assert parity == int(t in direct)

        def ask(mask, offset=c, reference=direct):
            nonlocal queries
            queries += 1
            value = 0
            for t in mask:
                value ^= product >> ((offset + step * t) % length)
            answer = value & 1
            assert answer == len(set(mask) & reference) % 2
            return answer

        for _ in range(256):
            before = queries
            address = select(clean, ask, rng)
            assert queries - before - (len(clean) - 1).bit_length() in (0, 1)
            if len(direct) % 2:
                assert address in direct
            successful += address in direct
            trials += 1
    print(
        "Grids, labels, primes, queries, trials, returned primes",
        grids,
        inputs,
        hits,
        queries,
        trials,
        successful,
    )
    assert (grids, inputs, hits, queries, trials, successful) == (6, 414, 113, 8430, 1536, 1529)


def main():
    assert CLEAN <= CAPACITY < 2 * CLEAN and DEGREE == 8 and T < 1 << 27
    start = process_time()
    balanced_controls()
    reduced()
    allowance = large_square_tail() * Fraction(CLEAN, SQUARE_PART)
    for percent in (5, 6, 7, 8):
        tolerance = Fraction(percent, 100)
        floor = moment_floor(tolerance)
        print(
            "Moment tolerance %, six and eight moments after square allowance",
            percent,
            float(moment_floor(tolerance, 6) - allowance),
            float(floor - allowance),
        )
        if percent == 7:
            assert floor - allowance > Fraction(50907, 100000)
    print("CPU seconds", process_time() - start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to replay the mask checks")
    ctx.threads = 1
    main()
