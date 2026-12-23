"""Dirichlet inversion, cube truncations and dyadic extraction for dirichlet_lift.md."""

from collections import Counter
from functools import cache
from math import comb, gcd, prod

import numpy as np

from binary_rank import timed
from character import jacobi
from cyclic_trace import local
from dyadic import N_BITS
from inert_cube import inert_pool
from primitive import divisors
from signed_root import factors, run_controls
from structure import primes_through
from ternary_count import jordan, quotient


def convolution(f, g, modulus=3):
    limit = len(f)-1
    out = [0]*(limit+1)
    for i, value in enumerate(f):
        if value:
            for j in range(1, limit//i+1):
                out[i*j] += value*g[j]
    return [v % modulus for v in out]


def stretch(f, power):
    out = [0]*len(f)
    for i in range(1, len(f)):
        index = i**power
        if index >= len(f):
            break
        out[index] = f[i]
    return out


def truncations():
    limit = 4096
    one = [int(gcd(n, 6) == 1) for n in range(limit+1)]
    indices = [n for n in range(1, limit+1) if one[n]]
    parts = {n: factors(n) for n in indices}
    for a in (1, -3, -4, 5):
        chi = [jacobi(a, n) if one[n] else 0 for n in range(limit+1)]
        weighted = [chi[n]*quotient(n) if one[n] else 0 for n in range(limit+1)]
        d = convolution(one, chi)
        c = convolution(one, weighted)
        active = [n for n in indices if chi[n]]
        exact = {n: local(parts[n], a) for n in active}
        for n in active:
            full = sum(jordan(m)*chi[m] for m in divisors(n)) % 9
            assert full == 1+3*exact[n]
        print("character and exact lift", a, len(active))
        for name, base, initial in (("direct", chi, c), ("Eisenstein", d, convolution(one, c))):
            trial = initial
            for power in (3, 9, 27):
                step = stretch(base, power//3)
                trial = convolution(trial, convolution(step, step))
                wrong = []
                free = 0
                for n in active:
                    if all(e < power for p, e in parts[n]):
                        assert trial[n] == exact[n]
                        free += 1
                    if trial[n] != exact[n]:
                        wrong.append(n)
                print(name, power, "free, misses, first", free, len(wrong), wrong[:3])
                if power >= 9:
                    assert not wrong
    misses = []
    for n in indices:
        if n == 1:
            continue
        count = sum(len(divisors(n//r)) for r in divisors(n))
        assert count == prod((e+1)*(e+2)//2 for p, e in parts[n])
        direct = sum(quotient(r)*len(divisors(n//r)) for r in divisors(n)) % 3
        via_cubes = sum(quotient(p) for m in divisors(n) if m > 1 and len(parts[m]) == 1
                        for p, _ in parts[m] if all(e % 3 == 0 for _, e in parts[n//m])) % 3
        assert direct == via_cubes
        if n % 9 in (2, 5):
            assert count % 3 == 0 and direct == quotient(n)*(count//3) % 3
            if direct != jordan(n)//3 % 3:
                misses.append(n)
                assert any(e >= 3 for p, e in parts[n])
    print("triple deviations at eligible residues", len(misses), misses[:10])


def euler_sections():
    length = 4096
    d = np.zeros(length+1, dtype=np.int64)
    c = np.zeros_like(d)
    for j in range(1, length+1):
        if j % 3:
            sign = 1 if j % 3 == 1 else -1
            d[j::j] += sign
            c[j::j] += sign*quotient(j)
    euler = np.zeros((length-1)//3+1, dtype=np.int64)
    euler[0] = 1
    for j in range(1, len(euler)):
        euler[j:] = (euler[j:]-euler[:-j]) % 3
    power = euler
    for exponent in (2, 4, 8, 16):
        power = np.convolve(power, power)[:len(euler)] % 3
        if exponent == 8:
            assert np.array_equal(d[1::3] % 3, power)
            assert np.array_equal(c[1::3] % 3, power*np.arange(len(euler)) % 3)
        if exponent == 16:
            assert np.array_equal(c[2::3] % 3, 2*power[:len(c[2::3])] % 3)
    print("Euler coefficient checks", 2*len(d[1::3])+len(c[2::3]))


def dyadic():
    maximum = (64 << 11)-1
    weights = {}
    for p in primes_through(maximum)[2:]:
        if quotient(p) == 0:
            continue
        d = p
        while d <= maximum:
            weights[d] = quotient(p)
            d *= p
    counts = Counter()
    for exponent in range(7, 12):
        step = 1 << exponent
        grid = {k: k*step-1 for k in range(1, 65) if k % 9 in (3, 6)}
        parts = {k: factors(n) for k, n in grid.items()}
        for ell in primes_through(43):
            section = Counter()
            for d, value in weights.items():
                if d >= 64*step:
                    continue
                # Hk-1=d(1+ell*t). For ell=2 the cofactor is already odd.
                period = d if ell == 2 else ell*d
                first = (d+1)*pow(step, -1, period) % period or period
                for k in range(first, 65, period):
                    section[k] += value
            for k, n in grid.items():
                result = sum(quotient(p) for p, e in parts[k] for j in range(1, e+1)
                             if (n//p**j-1) % ell == 0) % 3
                assert section[k] % 3 == result
                passed = result == quotient(n)
                if parts[k] == [(n, 1)]:
                    assert passed
                    counts["primes"] += 1
                else:
                    counts["composites"] += 1
                    counts["passes"] += passed
                    if not any((n//p**j-1) % ell == 0 for p, e in parts[k]
                               for j in range(1, e+1)):
                        assert not passed
                        counts["no collision"] += 1
    print("dyadic sections", dict(counts))


def higher_powers():
    maximum = 3**15
    assert maximum//3 < (N_BITS+28)//28 < maximum
    one = [int(gcd(n, 6) == 1) for n in range(4097)]
    eligible = {n: factors(n) for n in range(5, len(one), 2) if n % 9 in (2, 5)}
    counts = one
    weighted = [quotient(n) if one[n] else 0 for n in range(len(one))]
    comparisons = 0
    for t in range(1, 16):
        slots = 3**t
        square = convolution(counts, counts, 3*maximum)
        counts = convolution(counts, square, 3*maximum)
        step = stretch(one, slots//3)
        weighted = convolution(weighted, convolution(step, step))
        for n, parts in eligible.items():
            expected = prod(comb(slots+e-1, e) for p, e in parts)
            assert counts[n] == expected % (3*maximum)
            assert counts[n] % slots == 0
            assert weighted[n] == quotient(n)*(counts[n]//slots) % 3
            if all(e < slots for p, e in parts):
                assert weighted[n] == jordan(n)//3 % 3
                assert (counts[n] % (3*slots) != 0) == (len(parts) == 1)
            comparisons += 1
    # Just at the cutoff, p^K*q can mimic a single q in the normalized count.
    for t in range(1, 8):
        slots = 3**t
        assert comb(2*slots-2, slots-1) % 3 == 0
        assert comb(2*slots-1, slots) % 3 == 1
    print("slots, modulus, comparisons", maximum, 3*maximum, comparisons)

    def keep(n, work):
        @cache
        def parts_of(d):
            work["divisor scans"] += 1
            return divisors(d)

        @cache
        def coefficient(d, slots):
            if d == 1 or slots == 1:
                return 1
            left = slots//3 if slots % 3 == 0 else slots//2
            work["convolutions"] += 1
            return sum(coefficient(r, left)*coefficient(d//r, slots-left)
                       for r in parts_of(d)) % (3*maximum)

        return coefficient(n, maximum) == maximum

    times = Counter()
    with timed(times, "pool"):
        cases = inert_pool()
    run_controls(cases, "ordered power", keep, times["pool"])


if __name__ == "__main__":
    truncations()
    euler_sections()
    dyadic()
    higher_powers()
