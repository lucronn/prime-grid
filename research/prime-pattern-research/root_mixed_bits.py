"""Dyadic exclusions, full field witnesses, rotation and signed packing checks."""

from collections import Counter
from itertools import product
from math import gcd
from random import Random

import numpy as np

from character import jacobi
from cubic_lift import centered
from root_mixed import patterns
from root_radix import carry_vector


def restriction(n, k, m, i, j):
    ri, rj = i*n % m, j*n % m
    if not k % 2 and j*n//m % 2:
        return False, None
    if ri < m//2-1 or (not k % 2 and i < m//2-1):
        return True, None
    p = next(a for a in (j//2, (j+m)//2) if n*a % m >= m//2)
    if 2*ri-rj >= m or (not k % 2 and 2*i-j >= m):
        return False, None
    return True, (i-p) % m


def census():
    for m, modulus in ((4, 8), (6, 4)):
        counts = {0: Counter(), 1: Counter()}
        digits = np.indices((modulus,)*m, dtype=np.int64).reshape(m, -1)
        weights = modulus**np.arange(m, dtype=np.int64)
        for n in range(4*m+1, 5*m, 2):
            shifts = [j*n//m for j in range(2*m)]
            plain = np.zeros_like(digits)
            wrapped = np.zeros_like(digits)
            for i, j in product(range(m), repeat=2):
                value = digits[i]*digits[j] << (1+shifts[i]+shifts[j]-shifts[i+j])
                if i+j < m:
                    plain[i+j] += value
                else:
                    wrapped[i+j-m] += value
            for k in range(1, modulus+1):
                tally = counts[k % 2]
                squared = (k*plain+wrapped) % modulus
                # Record one numerator for every image and whether an even digit is possible.
                codes = weights @ squared
                present = np.zeros(modulus**m, dtype=bool)
                present[codes] = True
                even = np.zeros((m, modulus**m), dtype=bool)
                for a in range(m):
                    even[a, codes[digits[a] % 2 == 0]] = True
                for d, row in product(range(1, modulus, 2), patterns(m)):
                    i = next(t for t, x in enumerate(row) if abs(x) == 2)
                    j = next(t for t, x in enumerate(row) if abs(x) == 1)
                    # All outgoing terms have gap >=4, so the target is -H.
                    desired = weights @ ((d*squared-np.array(row)[:, None]) % modulus)
                    matched = present[desired]
                    possible = bool(np.any(matched))
                    allowed, forced = restriction(n, k, m, i, j)
                    assert allowed or not possible
                    tally["patterns"] += 1
                    tally["ruled out"] += not allowed
                    tally["locally possible"] += possible
                    if possible and forced is not None:
                        assert not np.any(even[forced, desired[matched]])
                        assert np.all(digits[forced, matched] % 2)
                        tally["both odd"] += 1
        print("degree, modulus, odd k, even k", m, modulus, dict(counts[1]), dict(counts[0]))


def field_example():
    def square(a):
        result = [0]*4
        for i, j in product(range(4), repeat=2):
            quotient, r = divmod(i+j, 4)
            result[r] += a[i]*a[j]*2**quotient
        return result

    for rho, x, y in ((2, (2, 3, 2, 1), (2, 3, 2, -2)),
                      (-2, (6, -2, 4, -1), (0, 4, -2, -1))):
        # alpha = 2 theta^3, theta^4=2, alpha^2=8 theta^2.
        norm = [u+5*v for u, v in zip(square(x), square(y))]
        assert norm == [-18*rho, 0, 144, 36*(rho-1)]
        assert not restriction(7, 1, 4, 1, 2)[0]
    assert 22**2+5*9**2 == 127*7
    print("field witnesses with no integral digits", 2)


def packed(n, k, digits, bits):
    m = len(digits)
    guard = max(0, 2*bits+(m.bit_length()-1)+3-n//m)
    positions = [i*n//m+i*guard for i in range(2*m)]
    value = sum(x << pos for x, pos in zip(digits, positions))
    remaining = 2*value**2
    result = []
    for i in range(2*m-1):
        base = 1 << (positions[i+1]-positions[i])
        digit = centered(remaining, base)
        result.append(digit)
        remaining = (remaining-digit)//base
    assert remaining == 0
    result.append(0)
    return tuple(k*result[j]+result[j+m] for j in range(m)), guard


def square(n, k, digits):
    m = len(digits)
    direct = [0]*m
    for i, j in product(range(m), repeat=2):
        wrap, slot = divmod(i+j, m)
        offset = (i+j)*n//m-i*n//m-j*n//m
        direct[slot] += digits[i]*digits[j]*(1 if wrap else k)*(2 >> offset)
    return tuple(direct)


def rotations(n, k, digits, l, f):
    """Multiply by f/u_l, then reverse in the integral basis."""
    m = len(digits)
    rotated = [0]*m
    original = [0]*m
    for t in range(m):
        wrap, slot = divmod(t+l, m)
        offset = (t+l)*n//m-t*n//m-l*n//m
        divisor = f*(k if wrap else 1)*(1 << offset)
        rotated[t] = digits[slot]*divisor
        original[slot], rem = divmod(rotated[t], divisor)
        assert not rem
    assert tuple(original) == digits

    def evaluate(vector):
        return sum(x << (j*n//m) for j, x in enumerate(vector))

    assert (evaluate(rotated)*(1 << (l*n//m))-f*evaluate(digits)) % ((k << n)-1) == 0
    return tuple(rotated)


def packing():
    rng = Random(20261216)
    counts = Counter()
    for m, bits, k in product((2, 4, 8, 16), (3, 8, 16), (5, 10)):
        for n in (m+1, m*(2*bits+10)+1):
            for _ in range(6):
                digits = tuple(rng.randint(-(1 << bits), 1 << bits) for _ in range(m))
                folded, guard = packed(n, k, digits, bits)
                assert folded == square(n, k, digits)
                counts["guarded" if guard else "plain"] += 1
                for l in range(m//2):
                    delta = (2*l+1)*n//m-2*(l*n//m)-n//m
                    f = 1 << ((delta % 2+2-delta)//2)
                    rotated = rotations(n, k, digits, l, f)
                    assert max(map(abs, rotated)) <= 4*k*(1 << bits)
                    counts["rotations"] += 1
    print("packing", dict(counts))


def positive_controls():
    cases = 0
    for k in (1, 4, 7, 13, 16, 19, 25):
        candidate = 32*k-1
        for sign in (-1, 1):
            d = 2*k+4+sign
            if (k, d) not in ((1, 5), (4, 13), (7, 17), (13, 29), (16, 37), (19, 41), (25, 53)):
                continue
            assert jacobi(d, candidate) == 1
            assert 16*d == candidate+(8+sign)**2
            a, b = (0, 1, 0, 2*sign), (0, 0, 0, 1)
            assert gcd(8, candidate) == 1
            assert carry_vector(5, k, d, a, b) == [0, 2*sign, sign, 0]
            for digits in (a, b):
                rotations(5, k, digits, 0, 2)
            cases += 1
    assert carry_vector(5, 1, 5, (0, -2, 0, -1), (0, 1, 0, 0)) == [0, 2, 1, 0]
    assert cases == 7
    print("positive controls", cases+1)


if __name__ == "__main__":
    field_example()
    census()
    packing()
    positive_controls()
