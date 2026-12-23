"""Signed Fourier trace quotients and a pooled test for the quadratic labels."""

from math import lcm, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz, nmod_poly

from proth_cm58wrapchirp import FIRST, M, N, lucas_pair
from proth_cm58wrapgate import MOMENTS, decode, weight
from proth_cm58wrappooled import labels


def power_trace(j, x, n):
    """First-kind trace V_j(x) from the second-kind Lucas pair."""
    a, b = lucas_pair(j, x, n)
    return (2 * b - x * a) % n


def fourier(n, x, half_time):
    """Signed trace at even time 2 * half_time, including repeated factors."""
    delta = (x * x - 4) % n
    assert n % 8 == 1 and delta.gcd(n) == 1
    v, _ = lucas_pair(half_time, x, n)
    g = n.gcd(v)
    return g * delta.jacobi(n // g)


def scalar_check():
    totals = [0, 0, 0, 0]
    for m in (43, 67, 127, 255):
        counts = [0, 0, 0, 0]
        for i in range(128):
            k = 29 * (FIRST + 6 * i)**2
            n = 1 + (fmpz(k) << m)
            assert k < 1 << m and n % 24 == 17
            x = (n - 2) // 3
            j = k << (m - 2)
            top = fourier(n, x, 2 * j)
            bottom = fourier(n, x, j)
            g = n.gcd(power_trace(j, x, n))
            prime = bool(n.is_prime())
            assert top == bottom * g and g == (n if prime else 1)
            counts[0] += prime
            counts[1] += abs(bottom) > 1
            counts[2] += bottom < 0
            counts[3] += int((power_trace(k, x, n)**2 - 4).gcd(n) != 1)
        print("M, primes, singular denominators, negative denominators, bad seed discriminants",
              m, *counts)
        totals = [a + b for a, b in zip(totals, counts, strict=True)]
    print("Scalar totals", *totals)


def prepare(rows, m):
    """Use zero on all overlaps and on local seeds with nonunit discriminant."""
    h = prod(n for _, n in rows)
    seed = weighted = fmpz(0)
    overlaps = bad = 0
    for i, n in rows:
        complement = h // n
        weighted += complement * weight(i)
        if n.gcd(complement) != 1:
            overlaps += 1
            continue
        local = power_trace(int((n - 1) >> m), (n - 2) // 3, n)
        if (local**2 - 4).gcd(n) != 1:
            bad += 1
            continue
        seed += complement * (local * pow(complement, -1, n) % n)
    return h, seed % h, weighted, overlaps, bad


def pooled(rows, m):
    h, z, weighted, _, _ = prepare(rows, m)
    for _ in range(m - 2):
        z = (z * z - 2) % h
    g = h.gcd(z)
    total = 0
    if g != 1:
        encoded = weighted * pow(h // g, -1, g) % g
        total = int(encoded % (1 << m))
    return g, decode(total)


def separate(rows):
    hits = [(i, n) for i, n in rows if pow(fmpz(3), (n - 1) // 2, n) == n - 1]
    indices = [i for i, _ in hits]
    return prod(n for _, n in hits), (len(indices), indices if len(indices) <= MOMENTS else None)


def benchmark(m, indices):
    rows = labels(m, indices)
    hits = [(i, n) for i, n in rows if n.is_prime()]
    ids = [i for i, _ in hits]
    expected = prod(n for _, n in hits)
    result = expected, (len(ids), ids if len(ids) <= MOMENTS else None)
    h, z, _, overlaps, bad = prepare(rows, m)
    assert (z * z - 4).gcd(h) == 1
    exponent = 1 << (m - 2)
    top = fourier(h, z, 2 * exponent)
    bottom = fourier(h, z, exponent)
    assert top == expected * bottom
    odd = lcm(*(int((n - 1) >> m) for _, n in rows))
    base = (-2 * pow(fmpz(3), -1, h)) % h
    assert fourier(h, base, 2 * exponent * odd) == expected * fourier(h, base, exponent * odd)
    assert (expected % 3 == 2) == bool(len(ids) % 2)
    print("M, labels, product bits, overlap rows, bad isolated seeds, hits, indices",
          m, len(rows), h.bit_length(), overlaps, bad, len(ids), result[1][1])
    timings = []
    for _ in range(3):
        start = process_time()
        joint = pooled(rows, m)
        split = process_time()
        direct = separate(rows)
        end = process_time()
        assert joint == direct == result
        timings.append((split - start, end - split))
    print("Median CPU ms, pooled and separate",
          *(round(1000 * median(samples), 4) for samples in zip(*timings, strict=True)))


def degree_check():
    totals = 0
    for p in (17, 41, 73, 89, 97, 113, 137, 193, 233, 241, 257):
        m = ((p - 1) & (1 - p)).bit_length() - 1
        k = (p - 1) >> m
        assert fmpz(p).is_prime() and m >= 3
        split = set()
        raw = set()
        seeds = set()
        for z in range(1, p):
            x = (z + pow(z, -1, p)) % p
            split.add(x)
            y = pow(z, k, p)
            if pow(y, 1 << (m - 1), p) != 1:
                raw.add(x)
                seeds.add((y + pow(y, -1, p)) % p)
        target = 1 << (m - 2)
        assert len(seeds) == target and len(raw) == k * target
        assert len(split - raw) == k * target + 1
        polynomial = nmod_poly([0, 1], p)
        for _ in range(m - 2):
            polynomial = polynomial**2 - 2
        assert polynomial.degree() == target
        assert {x for x in range(p) if polynomial(x) == 0} == seeds
        assert {x for x in split if polynomial(int(power_trace(k, x, p))) == 0} == raw
        totals += len(split)
    print("Split traces checked for the two degree statements", totals)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    scalar_check()
    degree_check()
    gate = [54, 69, 353, 483, 770, 851, 910, 1120, 1164, 1253, 1844, 1971,
            41165473, 10036025, 35589779, 61720044, 29319318, 25196236, 64135965, 62672692]
    mixed = [42, 9, 46, 83, 34345]
    assert prepare(labels(395, mixed), 395)[3:] == (4, 1)
    assert all((1 + (29 * (FIRST + 6 * i)**2 << 395)) % 37 == 0 for i in mixed[1:])
    assert (1 + (29 * (FIRST + 6 * 34345)**2 << 395)) % 37**3 == 0
    benchmark(395, mixed)
    benchmark(395, gate)
    benchmark(395, gate + mixed)
    benchmark(395, gate + mixed + [2027])
    benchmark(511, range(64))
    bits = N * (M + 28)
    print("Dense lower bound, bits and years", bits,
          (M - 2) * bits / (8 * 320 * 10**9 * 31_536_000))
    print("CPU", process_time() - start)
