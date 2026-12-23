"""One-step multiplication diffusion and the cost of sampling the norm."""

from fractions import Fraction
from hashlib import sha256
from math import ceil, gcd, isqrt, log, log1p, prod
from statistics import median
from sys import argv
from time import process_time

import numpy as np
from flint import ctx, fmpz

from proth_cm58momgen import clear, primes, starts
from proth_cm58wrapgate import COUNT, FIELD, MOMENTS, WIDTH, decode, weight
from proth_cm58wraprange import FIRST, HIGH as LOW, M, N as PRIOR_N, mask as prior_mask

SCALE = 1 << 412
HIGH = LOW + (1 << 20)
N = 11_186_716
PAIR_HASH = "aa2e6279ec752abc0f5eca77e7ae914cd9bfd1a6675f56ffde186605912e19c4"
MASK_HASH = "ca950ee0e59c5494797e99f5399a071421068958d5c37056f6a5183ff7448d89"


def row_mass(n, x):
    """n times the squared modulus at one nonzero output coordinate."""
    g = gcd(x, n)
    if g == 1:
        return 0
    return g * gcd(g, n // g)


def scan(n):
    # Rows x and -x have the same squared modulus.
    return 2 * sum(row_mass(n, x) for x in range(1, (n + 1) // 2))


def by_factors(n):
    """Independent divisor calculation, only for controls with known answers."""
    factors = [(int(p), int(a)) for p, a in fmpz(n).factor()]
    local = []
    for p, a in factors:
        local.append(1 + sum((p - 1) * p**(min(j, a - j)) for j in range(1, a + 1))
                     * Fraction(1, p))
    phi = prod((p - 1) * p**(a - 1) for p, a in factors)
    total = n * (prod(local) - 1) - phi
    assert total.denominator == 1
    return int(total), factors


def dense(n):
    x = np.arange(n)
    phase = np.exp((2j * np.pi / n) * x)
    xy = np.outer(x, x) % n
    fourier = phase[xy] / np.sqrt(n)
    kernel = (xy == 0) / np.sqrt(n)
    walk = np.array([np.bincount(row, minlength=n) for row in xy]) / n
    assert np.max(abs(kernel @ fourier - walk)) < 1e-12
    expected, factors = by_factors(n)
    rank = prod(a + 1 for _, a in factors)
    assert np.linalg.matrix_rank(kernel, tol=1e-9) == rank
    power = walk
    for t in (1, 2, 4):
        formula = prod(1 + a * (1 - 1/p)**t for p, a in factors)
        assert abs(np.trace(power) - formula) < 1e-11
        if t < 4:
            power = power @ power
    wave = phase[x**2 % n] - phase
    output = kernel @ wave
    masses = n * abs(output[1:])**2
    target = [row_mass(n, i) for i in range(1, n)]
    assert abs(abs(output[0])**2 - 1) < 1e-12
    assert np.max(abs(masses - target)) < 1e-8
    assert sum(target) == scan(n) == expected
    assert (expected == 0) == bool(fmpz(n).is_prime())
    assert not expected or 3 * expected >= 4 * n
    return expected


def direct_controls():
    cases = [*range(3, 128, 2), 135, 169, 225, 243, 315]
    results = [dense(n) for n in cases]
    print("Dense moduli, primes, composites, row checks",
          len(cases), results.count(0), sum(v > 0 for v in results), sum(n - 1 for n in cases))
    print("Smallest positive norm", min(Fraction(v, n) for n, v in zip(cases, results) if v))


def decode_checks():
    """Use direct scans, with the same mark widths as on the prize pool."""
    values = []
    for m in range(3, 14):
        for k in range(1, 1 << m, 2):
            n = 1 + (k << m)
            if n > 25_000:
                break
            if n % 24 == 17:
                values.append(n)
    assert len(values) == len(set(values))
    masses = [scan(n) for n in values]
    truth = [bool(fmpz(n).is_prime()) for n in values]
    assert truth == [v == 0 for v in masses] == [proth(n) for n in values]
    assert all(by_factors(n)[0] == v for n, v in zip(values, masses, strict=True))
    assert N < 1 << COUNT and MOMENTS * FIELD < 1 << WIDTH
    assert (N << (COUNT + WIDTH * MOMENTS + 4)) < SCALE
    blocks = 0
    for offset in range(0, len(values), MOMENTS):
        block = range(offset, min(len(values), offset + MOMENTS))
        reward = sum(Fraction(weight(i) * values[i], values[i] + SCALE * masses[i]) for i in block)
        expected = [i for i in block if truth[i]]
        assert 0 <= reward - sum(map(weight, expected)) < Fraction(1, 16)
        assert decode(round(reward)) == (len(expected), expected)
        blocks += 1
    print("Proth controls, primes, recovered batches", len(values), sum(truth), blocks)
    return values, truth


def proth(n):
    return pow(3, (n - 1) // 2, n) == n - 1


def early(n):
    # A composite has a nonunit in this prefix.
    return all(gcd(x, n) == 1 for x in range(3, isqrt(n) + 1, 2))


def benchmark(values, truth):
    for name, test, repeats in (("Norm", lambda n: scan(n) == 0, 1),
                                ("First nonunit", early, 50), ("Proth", proth, 50)):
        times = []
        for _ in range(3):
            start = process_time()
            for _ in range(repeats):
                results = list(map(test, values))
            times.append((process_time() - start) / repeats)
            assert results == truth
        print(name, "median CPU ms", round(median(times) * 1000, 5))


def mask(report=False):
    """Find the nonzero rows in the new interval by reversing the index congruence."""
    live = prior_mask()
    start = process_time()
    assert live.count(1) == PRIOR_N and HIGH < 2 * LOW
    flags = bytearray([1]) * (HIGH - LOW)
    for p in primes(isqrt(HIGH)):
        clear(flags, (-LOW - 1) % p, p)
    split = raw = 0
    hits = []
    for p, is_prime in enumerate(flags, LOW + 1):
        if not is_prime:
            continue
        roots = list(starts(p, M, FIRST))
        if roots:
            split += 1
        for i in roots:
            if i < len(live):
                raw += 1
                if live[i]:
                    hits.append((i, p))
    hits.sort()
    assert (sum(flags), split, raw, len(hits)) == (50_713, 25_437, 3_546, PRIOR_N - N)
    digest = sha256()
    mass = 0
    for i, p in hits:
        assert fmpz(p).is_prime()
        s = FIRST + 6 * i
        residue = (1 + 29 * s * s * pow(2, M, p*p)) % (p*p)
        assert residue % p == 0 and residue != 0
        mass += p * gcd(p, residue // p)
        digest.update(i.to_bytes(4, 'little') + p.to_bytes(4, 'little'))
    assert digest.hexdigest() == PAIR_HASH and mass == 562_428_039_967
    for i, _ in hits:
        assert live[i] == 1
        live[i] = 0
    assert live.count(1) == N and sha256(live).hexdigest() == MASK_HASH
    if report:
        print("Primes, split, raw, hits, mass, endpoints", sum(flags), split, raw, len(hits),
              mass, hits[0], hits[-1])
        print("Digest, survivors, mask", PAIR_HASH, N, MASK_HASH)
        print("New interval CPU", process_time() - start)
    return live


def sampling_limit(high, population):
    """Sum of per-draw hit probabilities, using disjoint prime support."""
    assert high > 2**29 and M == 332_192_807
    bands = 20
    upper = sum(Fraction(2, 29 + j) for j in range(bands))
    upper += Fraction(population * (M + 63), (high << bands) * (29 + bands))
    assert upper < Fraction(114, 100)
    target = population - 12
    minimum = target**2 / (2 * upper)
    bandwidth = 320 * 10**9
    year = 365 * 86400
    one_year = Fraction(8 * bandwidth * year, M + 28)
    print("Maximum sum of probabilities, mean", float(upper), float(upper / population))
    print("Minimum expected probes for 50%, dense traffic years",
          int(minimum), float(minimum / one_year))
    print("One-year dense ceiling, shortlist probability upper bound",
          int(one_year), float(one_year * upper / target**2))
    prior = 1.78825 / population
    tests = ceil(log(0.5) / log1p(-prior))
    q = 1 - 0.5**(1/12)
    print("Model tests, T4-years, required odds gain", tests, ((tests+1)*2300000+1000)/year,
          q * (1 - prior) / (prior * (1 - q)))


def reverse_sampling(live):
    """Repeat the matched proposal benchmark with the updated survivors."""
    import proth_cm58wrapcondition as sampler

    setup = process_time()
    rectangle = sampler.Rectangle(sampler.PRIMES, len(live))
    print("Setup ms, raw and guided proposals per hit", (process_time() - setup) * 1000,
          len(live) / N, rectangle.volume / N)
    sampler.benchmark(rectangle, "updated", live.__getitem__, 2048)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    direct_controls()
    inputs, labels = decode_checks()
    benchmark(inputs, labels)
    if "--mask" in argv:
        reverse_sampling(mask(report=True))
    sampling_limit(HIGH, N)
    print("CPU seconds", round(process_time() - start, 4))

