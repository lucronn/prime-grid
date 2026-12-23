"""Independent positive-pair, small CRT, and quadratic lift controls."""

from math import isqrt
from random import Random
from statistics import median
from time import process_time

import gmpy2 as gp
from flint import fmpz

from grid_sphere_window import (
    Work,
    combine,
    encode,
    mask,
    points,
    single,
    verify_encoding,
)
from proth_diffusion_pascalwheel import certificate


def direct(first, stride, slots):
    matches = []
    for i in range(slots):
        n = first + (i << stride)
        for j in range(1, isqrt((n - 1) // 112) + 1):
            square = n - 112 * j * j
            x = isqrt(square)
            if x * x == square:
                matches.append((i, x, j))
    return sorted(matches)


def good(point, bits, radius):
    # Test every possible vertical displacement, independent of the convergent.
    _, x, j = point
    base = 1 << bits
    bound = radius // (4 * base)
    inverse = pow(x, -1, base)
    for q in range(1, bound + 1):
        a = (28 * j * inverse * q) % base
        if min(a, base - a) <= 2 * bound:
            return False
    return True


def compare(first, stride, slots, bits, radius):
    truth = direct(first, stride, slots)
    expected = [point for point in truth if good(point, bits, radius)]
    exact = Work()
    quick = Work()
    assert sorted(points(first, stride, slots, bits, radius, exact, False)) == truth
    computed = list(points(first, stride, slots, bits, radius, quick))
    assert sorted(computed) == expected
    assert single(iter(computed)) == (expected[0][0] if len(expected) == 1 else None)
    return truth, expected, exact, quick


def small():
    rng = Random(71126)
    totals = [0] * 8
    for bits, trials in [(8, 12), (9, 10), (10, 8), (11, 5), (12, 3)]:
        stride = 2 * bits + 3
        slots = 1 << (bits - 5)
        radius = 1 << ((3 * bits - 1) // 2)
        for _ in range(trials):
            first = 1 + (rng.randrange(1, 1 << bits) << (bits + 3))
            truth, expected, exact, quick = compare(first, stride, slots, bits, radius)
            row = [
                1,
                slots,
                len(truth),
                len(expected),
                exact.cells,
                quick.dropped,
                exact.tests,
                quick.tests,
            ]
            totals = [a + b for a, b in zip(totals, row, strict=True)]
    assert 0 < totals[3] < totals[2] and totals[-2] > totals[-1]
    print(
        "Draws, slots, exact, retained, cells, dropped, tests before and after drops",
        totals,
    )


def packed():
    slots, limit, s, stride = 128, 4096, 13, 27
    keep, excluded = mask(slots, limit)
    code, odd, _ = encode(slots, limit, s, stride, excluded)
    verify_encoding(slots, limit, s, stride, code, odd, keep, excluded)
    wheel = gp.primorial(limit)
    for v in range(4):
        first = ((code + v * odd) << s) + 1
        for i in range(slots):
            n = first + (i << stride)
            assert (gp.gcd(n, wheel) == 1) == (i in keep)
            if i in excluded:
                p = excluded[i]
                assert n % (p * p) == p
    print("Direct CRT replay slots, eligible", 4 * slots, len(keep))


def four_slots(first_prime, last_prime):
    # With an odd stride exponent, p=3 codes slot two and gives slot zero 2 mod 3.
    bits, stride, slots = 13, 29, 4
    s = bits + 3
    radius = 1 << 19
    codes = {1: first_prime, 2: 3, 3: last_prime}
    conditions = [(gp.mpz(1), gp.mpz(7))]
    for i, p in codes.items():
        conditions.append((gp.mpz((p - (i << stride)) % (p * p)), gp.mpz(p * p)))
    start, odd = map(int, combine(conditions))
    residue = (start - 1) * pow(1 << s, -1, odd) % odd
    labels = range(1 + (residue << s), radius**2 - ((slots - 1) << stride), odd << s)
    counts = []
    hits = []
    rejected = 0
    for first in labels:
        assert first % 24 == 17 and first % 7 == 1
        truth, fast, _, _ = compare(first, stride, slots, bits, radius)
        assert all(i == 0 for i, x, j in truth)
        prime = fmpz(first).is_prime()
        assert bool(prime) == certificate(first, s)
        assert not prime or len(truth) == 1
        if len(fast) == 1:
            if prime:
                hits.append(first)
            else:
                rejected += 1
        counts.append((len(truth), len(fast), int(prime)))
    assert len(hits) == sum(row[2] for row in counts)
    print(
        "Packed windows, primes, fast prime proposals, rejected, confirmed",
        len(counts),
        sum(row[2] for row in counts),
        len(hits),
        rejected,
        hits,
    )


def phase_check():
    # Shrink the 49-bit box margin to three and replay each low-class inversion.
    rng = Random(49033)
    cases = hits = 0
    for k in (24, 30, 36):
        a, g = k // 2, k // 3
        base = 1 << k
        side = 1 << (a - 3)
        modulus = 1 << (k - g - 2)
        p = 1 << (g - 1)
        assert modulus == p * p
        for _ in range(5):
            e = rng.randrange(base)
            solutions = set()
            for h in range(1, 1 << g, 2):
                z0 = (e - 14 * h * h) % (1 << (g + 2))
                inverse = pow(7 * h, -1, modulus)
                for z in range(z0, side, 1 << (g + 2)):
                    value = (e - z - 14 * h * h) >> (g + 2)
                    v = (inverse * value - 7 * p * inverse**3 * value**2) % modulus
                    height = h + (v << g)
                    if height >= base // 8:
                        continue
                    assert (14 * height * height + z - e) % base == 0
                    assert height not in solutions
                    solutions.add(height)
            assert len(solutions) > 0
            if k == 24:
                assert solutions == {
                    h for h in range(1, base // 8, 2) if (e - 14 * h * h) % base < side
                }
            # With a three-bit margin each legal Z = e - 14 mod 16 has one root.
            predicted = set(range((e - 14) % 16, side, 16))
            assert {(e - 14 * h * h) % base for h in solutions} == predicted
            assert len(predicted) == len(solutions)
            cases += 1
            hits += len(solutions)
    print("Quadratic inversion phases and low matches", cases, hits)


def benchmark():
    # Window size is the real 15-bit size. The number sizes and residues are reduced.
    bits, slots, stride = 19, 1 << 15, 41
    radius = 1 << 28
    first = 1 + (112 << (bits + 3))
    keep, _ = mask(slots, 1 << 21)
    assert len(keep) == 264 and first % 24 == 17 and first % 7 == 1
    timings = []
    for _ in range(3):
        quick = Work()
        start = process_time()
        row = list(points(first, stride, slots, bits, radius, quick))
        live = [p for p in row if p[0] in keep]
        middle = process_time()
        prime = [i for i in keep if certificate(first + (i << stride), bits + 3)]
        last = process_time()
        earliest = next(i for i in keep if certificate(first + (i << stride), bits + 3))
        timings.append((middle - start, last - middle, process_time() - last))
    assert prime == [i for i in keep if fmpz(first + (i << stride)).is_prime()]
    assert earliest == prime[0]
    assert all(x * x + 112 * j * j == first + (i << stride) for i, x, j in row)
    retained = {i for i, x, j in live}
    exact = Work()
    before = {
        i
        for i, x, j in points(first, stride, slots, bits, radius, exact, False)
        if i in keep
    }
    assert set(prime) <= before and retained <= before
    print(
        "Width benchmark",
        quick,
        "matches, eligible, primes, missed",
        len(row),
        len(live),
        len(prime),
        len(set(prime) - retained),
    )
    print(
        "Median ms for lift, eligible proofs, first direct proof",
        [round(1000 * median(col), 5) for col in zip(*timings, strict=True)],
    )


if __name__ == "__main__":
    packed()
    small()
    four_slots(5, 13)
    four_slots(13, 5)
    phase_check()
    benchmark()
