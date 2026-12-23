"""Exact cutoff arithmetic and small direct tests for coset-product Lucas traces."""

from fractions import Fraction as F
from itertools import product
from math import isqrt, log2, pi, prod, sin, sqrt
from time import process_time


P0 = 332_192_807
LOG_COEFFICIENT = F(73, 5 * 18_226)


def check_bound(d, rms, rotated):
    w = LOG_COEFFICIENT * rms
    c = (F(2831, 50) * rms + F(9, 5)) / P0
    room = 1 - F(1 + 2 * d, P0)
    if rotated:
        return room > 0 and room**2 > F(3, 2) * d*d * (w+c)**2 / w
    return room > d * (w+c)


def sparse_rms(d):
    # Round the irrational upper bound up, with no floating-point comparisons.
    scale = 10**15
    return F(isqrt(scale**2 // d) + 1, scale)


def cutoffs():
    assert P0**100 < 2**2831 and 18_226**2 <= P0
    assert 2 * sum(F(1, j * 3**j) for j in (1, 3, 5, 7)) > F(1000, 1443)
    assert F(17, 12)**2 > 2 and F(29, 12)**10 < 2**13
    for rms, direct, rotated in [
        (1, 1248, 28), (2, 624, 20), (4, 312, 14), (8, 156, 10),
        (16, 78, 7), (32, 39, 5), (100, 12, 2),
    ]:
        assert check_bound(direct, rms, False) and check_bound(rotated, rms, True)
        print("RMS, zero rotation, any rotation", rms, direct, rotated)
    for d, rotated in [(1_497_900, False), (88, True)]:
        assert check_bound(d, sparse_rms(d), rotated)
    for exponent, rotated in [(5_867_057, False), (2_933_528, True)]:
        cost = F(2831, 50) * exponent + F(9, 5)
        if rotated:
            assert 2 * P0 * cost < (P0 - 3)**2
        else:
            assert cost < P0 - 3
    print("Sparse and constant bounds verified")


def orbits(p):
    half = (p - 1) // 2
    divisors = {n for n in range(1, isqrt(half) + 1) if half % n == 0}
    divisors.update(half // n for n in tuple(divisors))
    period = min(n for n in divisors if pow(2, n, p) in (1, p - 1))
    return half // period


def cosets(p, d):
    subgroup = {pow(j, d, p) for j in range(1, p)}
    assert p - 1 in subgroup
    left = set(range(1, p))
    result = []
    while left:
        first = min(left)
        block = {first * j % p for j in subgroup}
        assert block <= left
        left -= block
        result.append(sorted(block))
    assert len(result) == d
    return result


def small_products(p):
    modulus = (1 << p) - 1
    r = 1 << ((p + 1) // 2)
    targets = {(2 + sign * r) * (1 << j) % modulus
               for sign in (-1, 1) for j in range(p)}
    tested = hits = 0
    for d in range(1, 7):
        if (p - 1) % (2 * d):
            continue
        blocks = cosets(p, d)
        full = [prod(1 - (1 << j) for j in block) % modulus for block in blocks]
        folded = [[j for j in block if 2*j < p] for block in blocks]
        halves = [prod(1 - (1 << j) for j in block) % modulus for block in folded]
        assert prod(full) % modulus == p % modulus
        # Also compare full plus products to differences of minus weights.
        for block, value in zip(blocks, full, strict=True):
            twice = sorted(2*j % p for j in block)
            plus = prod(1 + (1 << j) for j in block) % modulus
            assert plus * value % modulus == full[blocks.index(twice)]
        for weights in product((-1, 0, 1), repeat=d):
            x = prod(pow(u, a, modulus) for u, a in zip(halves, weights)) % modulus
            ratio = prod(pow(u, a, modulus) for u, a in zip(full, weights)) % modulus
            offset = sum(sum(block) * a for block, a in zip(folded, weights))
            parity = sum(len(block) * a for block, a in zip(folded, weights))
            sign = -1 if parity % 2 else 1
            assert x*x % modulus == sign * pow(2, offset, modulus) * ratio % modulus
            tested += 1
            hits += x*x % modulus in targets
    return tested, hits


def check_log_spectrum(p):
    # Direct complex Fourier sums are only numerical controls for the proof.
    from cmath import exp

    logs = [log2(2 * sin(pi * j / p)) for j in range(1, p)]
    assert abs(sum(logs) - log2(p)) < 1e-8
    for g in range(2, p):
        order = [pow(g, j, p) for j in range(p - 1)]
        if len(set(order)) == p-1:
            break
    values = [logs[i - 1] for i in order]
    phases = [exp(2j * pi * i / (p-1)) for i in range(p-1)]
    for k in range(1, p-1):
        value = sum(x * phases[i*k % (p-1)] for i, x in enumerate(values))
        assert abs(value) < sqrt(p) * (0.5 * log2(p) + 0.45)
        if k % 2:
            assert abs(value) < 1e-8
    return p - 2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = process_time()
    cutoffs()
    counts = [orbits(p) for p in (332211157, 332268407, 337223773, 415365721)]
    assert counts == [1, 1, 1, 1_258_684]
    print("Selected archived orbit counts", counts)
    cases = [small_products(p) for p in (5, 7, 11, 13, 17, 19, 23, 31, 43, 61, 89,
                                         107, 127, 193, 257)]
    assert [h for _, h in cases] == [8, 14, 0, 6] + [0] * 11
    assert (2**4 * (1 - 2**2))**2 % 31 == 2 + 2**3
    print("Folded products and hits allowing all rotations", sum(n for n, _ in cases),
          sum(h for _, h in cases))
    print("Nontrivial character checks", sum(check_log_spectrum(p) for p in (127, 193, 257)))
    print("CPU seconds", round(process_time() - start, 3))
