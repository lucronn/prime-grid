"""Try all three norm descriptions before extracting a shared square coefficient."""

from collections import Counter
from math import gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B

FORMS = (16, 8, 48)
LABELS = [1 + (3 ** (5 + 4 * j) << (6 + 4 * i)) for j in range(3) for i in range(3)]


def log2(x):
    return arb(x).log() / arb(2).log()


def limits():
    """Check support and cancellation bounds with outward-rounded logarithms."""
    ctx.prec = 100
    bottom = A + B * log2(3)
    top = bottom + 4 * (SIDE - 1) * log2(6)
    assert (bottom - log2(48)) / 2 > 166096403
    assert top < 332277507
    assert (6 ** (4 * (SIDE - 1))).bit_length() == 84694
    assert (A + 1).bit_length() == 28 and (B + 1).bit_length() == 27
    overlap = 1 + 28 + 27 + 84694 + 28
    assert overlap == 84778 and 3 * SIDE**2 < 2**28

    cutoff = 1 << 20
    sieve = bytearray([1]) * (cutoff + 1)
    for p in range(2, isqrt(cutoff) + 1):
        if sieve[p]:
            sieve[p * p :: p] = bytes((cutoff - p * p) // p + 1)
    small = sum(sieve[2:])
    assert small == 82025
    large = 300000000 // 20
    main = 166096403 - small * log2(5) + large * log2((1 - arb(3) / cutoff) / 2)
    error = 150000000 + 28 + small * log2(3) + large * log2(1 + arb(2) / 1024)
    assert main > 150905884 and error < 150172260
    print("log2 main lower and error upper", main, error)
    print("Intersections below 2^", overlap, "per pair and", overlap + 28, "per stream")


def transform(values):
    """All signed sums over the two choices per label, using integer butterflies."""
    size = 1
    while size < len(values):
        rows = values.reshape((-1, 2 * size))
        first = rows[:, :size].copy()
        second = rows[:, size:]
        rows[:, :size] += second
        second[:] = first - second
        size *= 2


def choose(assignment):
    """Map binary choices to one of four odd subsets of the three forms."""
    selected = 0
    for pos in range(len(LABELS)):
        pair = (assignment >> (2 * pos)) & 3
        selected |= (4, 1, 2, 7)[pair] << (3 * pos)
    return selected


def costs(hist):
    """Distinct remainder counts after cancellation for all odd selections."""
    sums = np.zeros(4 ** len(LABELS), dtype=np.int64)
    for incidence, frequency in hist.items():
        sign = 1
        mask = 0
        for pos in range(len(LABELS)):
            group = (incidence >> (3 * pos)) & 7
            if group & 4:
                sign = -sign
                group ^= 7
            mask |= group << (2 * pos)
        sums[mask] += sign * frequency
    transform(sums)
    return (sum(hist.values()) - sums) // 2


def trial(factors):
    """Generate the square remainders once per stream, without finding outer pairs."""
    screens = []
    for p in factors:
        assert all(gcd(p, n) == 1 for n in LABELS)
        squares = {x * x % p for x in range(p)}
        screens.append((p, squares))
    sites = {}
    separate = []
    for pos, n in enumerate(LABELS):
        for index, b in enumerate(FORMS):
            flag = 1 << (3 * pos + index)
            size = 0
            for y in range(1, isqrt((n - 1) // b) + 1):
                r = n - b * y * y
                if all(r % p in squares for p, squares in screens):
                    sites[r] = sites.get(r, 0) | flag
                    size += 1
            separate.append(size)

    hist = Counter(sites.values())
    counts = costs(hist)
    best = int(counts.argmin())
    direct = choose(best)
    assert counts[best] == sum(
        (incidence & direct).bit_count() % 2 for incidence in sites.values()
    )
    for assignment in range(0, len(counts), 257):
        mask = choose(assignment)
        assert counts[assignment] == sum(
            amount for bits, amount in hist.items() if (mask & bits).bit_count() % 2
        )

    # Check the parity of every assignment by a single shared square membership test.
    square_incidence = 0
    totals = [0] * len(LABELS)
    for r, incidence in sites.items():
        if isqrt(r) ** 2 == r:
            square_incidence ^= incidence
            for pos in range(len(LABELS)):
                totals[pos] += ((incidence >> (3 * pos)) & 7).bit_count()
    expected = 0
    for pos, n in enumerate(LABELS):
        tau = prod(int(e) + 1 for _, e in fmpz(n).factor())
        expected |= (7 * ((tau // 2) % 2)) << (3 * pos)
        assert (totals[pos] == 3) == bool(fmpz(n).is_prime())
    assert square_incidence == expected
    assert np.all(costs({square_incidence: 1}) == ((expected.bit_count()) % 2))

    min_separate = sum(min(separate[k : k + 3]) for k in range(0, len(separate), 3))
    print("Primes", factors)
    print(
        "Separate third form, best separate, third after XOR, global best, largest",
        sum(separate[2::3]),
        min_separate,
        counts[0],
        counts[best],
        counts.max(),
    )
    print("Best selection", [(direct >> (3 * i)) & 7 for i in range(len(LABELS))])
    print(
        "Total appearances, distinct remainders, max multiplicity",
        sum(separate),
        len(sites),
        max(k.bit_count() for k in hist),
    )
    return int(counts[best])


def controls():
    """Check the positive integer reading and finite Fourier bounds separately."""
    prime_count = 0
    labels = [1 + 3 * t * t for t in range(4, 2049, 4) if t % 5 in (2, 3)]
    for n in labels:
        total = 0
        for b in FORMS:
            for y in range(1, isqrt((n - 1) // b) + 1):
                r = n - b * y * y
                total += isqrt(r) ** 2 == r
        assert (total == 3) == bool(fmpz(n).is_prime())
        prime_count += total == 3
    checks = 0
    for p in range(3, 100, 2):
        if not fmpz(p).is_prime():
            continue
        squares = {x * x % p for x in range(1, p)}
        # All labels are one modulo three, needed when three divides b.
        residues = [1] if p == 3 else range(1, p)
        for b in FORMS:
            for n in residues:
                marks = [(n - b * y * y) % p in squares for y in range(p)]
                assert 5 * sum(marks) >= p and 2 * sum(marks) >= p - 3
                peak = max(abs(np.fft.fft(marks)[1:]))
                assert peak < p**0.5 + 1 + 1e-10
                checks += 1
    print(
        "Integer count checks, primes, local Fourier controls",
        len(labels),
        prime_count,
        checks,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    start = process_time()
    limits()
    controls()
    assert trial(()) == 34308
    assert trial((5, 11, 17)) == 7650
    assert trial((5, 11, 17, 19, 23, 29, 37, 41)) == 292
    print("CPU seconds", process_time() - start)
