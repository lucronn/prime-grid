"""Exact counts, periodic substitutes, and a false pass on the actual cube."""

import resource
from collections import Counter
from hashlib import sha256
from math import gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_mat
from gmpy2 import is_prime, powmod

from grid_inspector_cube_directions import END, fourth_power_join, verified_mask
from grid_inspector_cube_precision import MODULUS, PRIMES
from grid_inspector_prune import prime_list
from grid_inspector_signedsmall import masks, value
from grid_inspector_union import ARCHIVE, VARIABLE, fixed

LAST = 2_279_161
CONTROL = 1_489_713
DIGEST = "d09a6ae0e9561f4a81fd46c490cfb476cb1d0473a51a4d93ab4da147fcfb1a97"


def certified_hits(before, primes):
    after = before.copy()
    counts = []
    for p in primes:
        if p <= END or p % 8 != 1:
            continue
        assert fmpz(p).is_prime()
        raw = sorted(masks(p, 1))
        assert raw == fourth_power_join(p)
        cofactor_tests = Counter()
        for a in raw:
            if not int(before[a >> 3]) >> (a & 7) & 1:
                continue
            assert int(after[a >> 3]) >> (a & 7) & 1
            w = int(value(a, p * p))
            assert 0 < w < p * p and w % p == 0
            # N/p has the same quadratic character as p*N at a different prime.
            witness = next(
                t
                for t in prime_list(31)[1:]
                if pow(int(value(a, t)) * p, (t - 1) // 2, t) == t - 1
            )
            cofactor_tests[witness] += 1
            after[a >> 3] &= 255 ^ (1 << (a & 7))
        counts.append((p, len(raw), sum(cofactor_tests.values())))
        print("Trial prime, nonsquare witnesses", p, sorted(cofactor_tests.items()))
    assert counts == [(2_279_153, 233, 60), (LAST, 254, 72)]
    assert int(before[CONTROL >> 3]) >> (CONTROL & 7) & 1
    assert int(np.bitwise_count(after).sum()) == 35_852_102
    assert sha256(after).hexdigest() == DIGEST
    print("New interval, digest", counts, sha256(after).hexdigest())
    return after


def current_mask():
    primes = prime_list(LAST)
    rate = prod(arb(p) / (p - 1) for p in primes) / (332_436_920 * arb(2).log())
    threshold = -arb(2).log() / (1 - rate).log()
    assert 6_125_346 < threshold < 6_125_347
    print("Modeled crossing", threshold.str(15))
    return certified_hits(verified_mask(), primes)


def short_periods():
    # A small subset of fourth-power residues already distinguishes all masks.
    rows = []
    chosen = []
    for p in PRIMES:
        if p % 8 != 1:
            continue
        row = [int(pow(v, (p - 1) // 2, p) == p - 1) for v in VARIABLE]
        if nmod_mat(rows + [row], 2).rank() > len(chosen):
            rows.append(row)
            chosen.append(p)
        if len(chosen) == 27:
            break
    assert len(chosen) == 27 and chosen[-1] == 769
    assert prod(chosen).bit_length() == 222
    print("Independent multiplier characters", chosen)


def misleading_periods():
    # Each small prime sees a different period at one proven composite.
    v = prod(x for i, x in enumerate(VARIABLE) if CONTROL >> i & 1)
    scale = (sum(ARCHIVE) + 3) * arb(2).log() + arb(v).log()
    # The neglected archive corrections and the final +1 move the
    # decimal logarithm by less than 0.001.
    assert min(ARCHIVE) > 100 and len(ARCHIVE) == 14
    decimal = 4 * scale / arb(10).log()
    assert 100_032_610.9 < decimal < 100_032_610.92
    square = LAST**2
    assert (1 + pow(8 * fixed(square) * v, 4, square)) % square == LAST * 980201
    n_low = 16 * pow(fixed(2 * MODULUS) * v, 2, 2 * MODULUS) % (2 * MODULUS)
    radii = []
    steps = []
    for ell in PRIMES:
        modulus = 2 * ell
        base = prod(powmod(2, s, modulus) - 1 for s in ARCHIVE)
        assert (16 * (base * v) ** 2) % modulus == n_low % modulus
        r = n_low % modulus or modulus
        while r <= 1_234_860 and not fmpz(1 + 16 * r * r).is_prime():
            r += modulus
        # An independent primality check. All labels are below 2^45.
        assert r <= 1_234_860 and r % 2 == 0 and is_prime(1 + 16 * r * r)
        radii.append(r)
        steps.append((r - n_low % modulus) // modulus)
    assert max(radii) == 1_234_860 and len(set(radii)) == 1305
    assert max(steps) == 58
    assert 2 * sum(ARCHIVE) + 3 > 166_096_406
    assert max(radii) + 2 * PRIMES[-1] * max(radii) ** 2 < 2**166_096_406
    print(
        "False prime residues, unique radii, maximum r and steps",
        len(radii),
        len(set(radii)),
        max(radii),
        max(steps),
    )


def hist(n, period):
    # Literal two-dimensional enumeration on the controls.
    return Counter(
        (u + 4 * u * u + v * v - n * n) % period
        for u in range(-n // 2, n // 2)
        for v in range(1, n + 1)
    )


def odd_entries(data):
    return {t for t, count in data.items() if count & 1}


def joint_check(n):
    # The two one-variable lists can be joined by comparing the two residues.
    lo, hi = n - 1, n + 1
    assert gcd(lo, hi) == 1
    xs = Counter()
    for u in range(-n // 2, n // 2):
        x = u + 4 * u * u
        xs[x % lo, x % hi] += 1
    pairs = 0
    for v in range(1, n + 1):
        t = n * n - v * v
        pairs += xs[t % lo, t % hi]
    return pairs - 1


def controls():
    folds = 0
    for ell in (2, 3, 5, 7, 11):
        for period in range(1, 10):
            for r in (2, 4, 6, 8):
                n = r + 2 * ell * period
                small = hist(r, period)
                whole = hist(n, period)
                assert all((whole[j] - small[j]) % ell == 0 for j in range(period))
                folds += 1
    for n in range(4, 132, 2):
        # At n+1 the v side cancels. At n-1 only four terms survive.
        lo = n - 1
        assert not odd_entries(hist(n, n + 1))
        predicted = Counter(
            (x + y - 1) % lo for x in (-pow(16, -1, lo), pow(2, -1, lo)) for y in (0, 1)
        )
        assert odd_entries(hist(n, lo)) == odd_entries(predicted)
        assert hist(n, n * n - 1)[0] == joint_check(n) + 1
    print("Modular fold and paired histogram checks", folds, 64)
    total = 0
    direct_time = joint_time = primality_time = 0
    for n in range(4, 2052, 2):
        start = process_time()
        pairs = joint_check(n)
        joint_time += process_time() - start
        start = process_time()
        direct = 0
        for u in range(-n // 2, n // 2):
            y = n * n - u - 4 * u * u
            direct += isqrt(y) ** 2 == y
        direct_time += process_time() - start
        start = process_time()
        prime = bool(fmpz(1 + 16 * n * n).is_prime())
        primality_time += process_time() - start
        assert pairs == direct and (pairs == 1) == prime
        total += prime
    print("Joint controls, primes", 1024, total)
    print("Joint, direct, FLINT seconds", joint_time, direct_time, primality_time)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (13, 14))
    ctx.threads = 1
    ctx.prec = 128
    short_periods()
    misleading_periods()
    controls()
    current_mask()
