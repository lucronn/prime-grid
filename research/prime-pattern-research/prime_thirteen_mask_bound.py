"""Bound small-divisor exposure for all exponent-line masks in a CRT model."""

from fractions import Fraction
from math import comb, gcd, isqrt, prod

from prime_thirteen_directions import STEP
from structure import primes_through


OFFSETS = tuple(i * STEP for i in range(-6, 7) if i)
MIN_P, MAX_P = 332_192_807, 536_838_145
START = 2**46


def mask_probabilities(primes):
    """Count one exact mask per size, with a common residue-space denominator."""
    size = len(OFFSETS)
    active = [q for q in primes if q > 13]
    sizes = range(size + 1)
    required = [prod(q - 1 - s for q in active) for s in sizes]
    exact = [
        sum((-1)**j * comb(size - a, j) * required[a + j] for j in range(size - a + 1))
        for a in sizes
    ]

    # At each prime a residue strikes at most one of the remaining sites.
    counts = [0] * size + [1, 0]
    for q in active:
        for a in sizes:
            counts[a] = counts[a] * (q - 1 - a) + counts[a + 1] * (a + 1)
    assert counts[:-1] == [comb(size, a) * exact[a] for a in sizes]
    assert sum(counts) == required[0] and min(exact) > 0
    return [Fraction(n, required[0]) for n in exact]


def bounds():
    limit = isqrt(MAX_P + max(OFFSETS))
    primes = primes_through(limit)[1:]
    assert MIN_P + min(OFFSETS) > limit
    assert 2 * (START - 1) * MAX_P + 1 < 2**76
    for q in primes:
        excluded = {h % q for h in (0, *OFFSETS)}
        assert len(excluded) == (1 if q <= 13 else 1 + len(OFFSETS))

    density = Fraction(prod(q - 1 for q in primes), 2 * prod(primes))
    probabilities = mask_probabilities(primes)
    size = len(OFFSETS)
    errors = [2 * 2**(size - a) / (START * z) for a, z in enumerate(probabilities)]
    worst = max(errors)
    uniform = Fraction(2, START)
    # Sum z_a times the bound per mask and divide by the minimum selection mass.
    quarter = Fraction(8 * 3**size, START)
    # First three terms of 2 atanh(1/3) are a strict lower bound for log 2.
    log_floor = sum(Fraction(2, i * 3**i) for i in (1, 3, 5))
    reference = density * log_floor
    print("Cutoff, odd primes, period density", limit, len(primes), float(density))
    print("Lit sites, probability of one mask, absolute error bound")
    for a, (probability, error) in enumerate(zip(probabilities, errors)):
        print(a, float(probability), float(error))
    for name, error in (("All masks", worst), ("Quarter", quarter)):
        relative = (error + uniform) / (reference - uniform)
        print(name, "absolute vs unsorted", float(error + uniform),
              "relative vs unsorted", float(relative))
    assert errors.index(worst) == 12
    assert worst + uniform < Fraction(69, 10**8)
    assert (worst + uniform) / (reference - uniform) < Fraction(18, 10**6)
    assert (quarter + uniform) / (reference - uniform) < Fraction(16, 10**7)


def local_counts(primes, offsets):
    """For each subset, tabulate local counts by k from the special classes."""
    tables = []
    for mask in range(1 << len(offsets)):
        selected = [h for i, h in enumerate(offsets) if mask & (1 << i)]
        by_prime = []
        for q in primes:
            special = {0}
            special.update(pow(2 * h, -1, q) for h in selected if h % q)
            by_prime.append([q - len(special) - 1 + (k in special) for k in range(q)])
        tables.append(by_prime)
    return tables


def predicted_counts(k, tables, size):
    """Invert subset counts to recover the counts for exact masks."""
    counts = [prod(row[k % len(row)] for row in group) for group in tables]
    for j in range(size):
        bit = 1 << j
        for mask in range(len(counts)):
            if not mask & bit:
                counts[mask] -= counts[mask | bit]
    return counts


def check_small_period():
    primes = (3, 17, 19)
    offsets = (-6 * STEP, 4 * STEP)
    tables = local_counts(primes, offsets)
    modulus = prod(primes)
    checked = damaged = 0
    for residue in (1, 3):
        samples = []
        for p in range(residue, 4 * modulus, 4):
            if gcd(p, modulus) != 1:
                continue
            mask = sum(1 << i for i, h in enumerate(offsets) if gcd(p + h, modulus) == 1)
            samples.append((p, mask))
        assert len(samples) == prod(q - 1 for q in primes)
        totals = [0] * len(tables)
        for k in range(4 * modulus):
            if k * residue % 4 not in (0, 3):
                continue
            direct = [0] * len(tables)
            for p, mask in samples:
                candidate = 2 * k * p + 1
                assert candidate % 8 in (1, 7)
                if gcd(candidate, modulus) == 1:
                    direct[mask] += 1
                    totals[mask] += 1
            assert predicted_counts(k, tables, len(offsets)) == direct
            damaged += predicted_counts(-k, tables, len(offsets)) != direct
            checked += 1
        for mask, total in enumerate(totals):
            frequency = sum(value == mask for _, value in samples)
            assert frequency > 0 and total == 2 * len(samples) * frequency
    assert damaged > 0
    print("Eligible k compared, reflected-rule disagreements", checked, damaged)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the exact checks.")
    check_small_period()
    bounds()
