"""Check the digit split, Fourier fourth moment, and primitive point counts."""

from itertools import combinations
from math import gcd, isqrt
from random import Random

import numpy as np


def root(t, mod):
    """Fixed point of f=t^2+4f^2 modulo mod."""
    z = t*t % mod
    while True:
        next_z = (t*t+4*z*z) % mod
        if next_z == z:
            return z
        z = next_z


def window(t, top):
    radius = isqrt(top-16*t*t)
    return range(-((radius-1)//8), (radius+1)//8+1)


def moments():
    # This instance fits the entire frequency axis in memory.
    m, peak, bits = 17, 11, 1
    size = 1 << bits
    a, c = bits+3, 2*bits+3
    mod = 1 << (m-4)
    top = 1+(peak << m)
    width = 8 << (3*bits+3)
    d = np.arange(mod)
    weights = 1+width**2 * (2*np.sin(3*np.pi*d/mod))**2
    assert (1/weights).sum() < mod/width
    recovered = total = prim = 0
    largest_error = 0.
    for q in (1, 2):
        for low in range(1 << a):
            matrix = np.empty((size, size, mod), dtype=np.complex128)
            for i in range(size):
                for j in range(size):
                    t = q+3*(low+(i << a)+(j << c))
                    z = root(t, mod)
                    support = [v for v in window(t, top) if v % 3 != 2]
                    primitive = [v for v in support if gcd(1-8*v, t) == 1]
                    total += len(support)
                    prim += len(primitive)
                    assert width//4 <= len(support) <= width
                    for subset in (primitive, support):
                        pulse = np.zeros(mod)
                        pulse[(np.asarray(subset)-z) % mod] = 1
                        phase = np.fft.fft(pulse)
                        # Reversing the Fourier convention conjugates the summands.
                        expected = sum((1-8*v)**2+16*t*t == 1+(k << m)
                                       for v in subset for k in range(2, peak+1, 3))
                        assert abs(phase.mean()-expected) < 1e-10
                        recovered += expected
                    matrix[i, j] = phase
            # All-distinct index quartic vanishes after frequency summation.
            crossed = matrix[0, 0]*matrix[1, 0].conj()*matrix[0, 1].conj()*matrix[1, 1]
            relative = abs(np.sum(weights*crossed))/np.sum(weights*np.abs(crossed))
            largest_error = max(largest_error, relative)
            gram = np.einsum("ijd,kjd->ikd", matrix, matrix.conj())
            actual = np.sum(weights*np.sum(np.abs(gram)**2, axis=(0, 1)))
            power = np.abs(matrix)**2
            diagonal = np.sum(weights*(np.sum(power.sum(axis=0)**2, axis=0)
                                       + np.sum(power.sum(axis=1)**2, axis=0)
                                       - np.sum(power**2, axis=(0, 1))))
            assert abs(actual-diagonal) < 1e-10*actual
            assert actual <= 34*size**3 * mod*width**3
    assert prim*2 > total and largest_error < 1e-10
    print("FFT blocks, points with repeats, primitive/total, max relative cross residual",
          2 << a, recovered, prim, total, largest_error)


def valuation(x):
    return (x & -x).bit_length()-1


def differences(bits, m):
    size = 1 << bits
    a, c = bits+3, 2*bits+3
    mod = 1 << (m-4)
    rng = Random(27183+bits)
    low = rng.randrange(1 << a)
    table = [[root(1+3*(low+(i << a)+(j << c)), mod) for j in range(size)]
             for i in range(size)]
    pairs = list(combinations(range(size), 2))
    if bits <= 5:
        tests = ((x, y) for x in pairs for y in pairs)
    else:
        tests = ((rng.choice(pairs), rng.choice(pairs)) for _ in range(10000))
    checked = 0
    for (i, k), (j, l) in tests:
        delta = (table[i][j]-table[k][j]-table[i][l]+table[k][l]) % mod
        predicted = 1+a+c+valuation(i-k)+valuation(j-l)
        assert predicted < m-4 and valuation(delta) == predicted
        assert min(delta, mod-delta) >= 16 << (3*bits+3)
        checked += 1
    print("mixed differences at L", bits, checked)


def point_test(m, peak):
    """Independent representation and prime checks on the entire scaled disk."""
    mod = 1 << (m-4)
    top = 1+(peak << m)
    parity = set()
    points = set()
    for t in range(1, isqrt(top)//4+1):
        if t % 3 == 0:
            continue
        z = root(t, mod)
        v = z if z < mod//2 else z-mod
        if v in window(t, top) and v % 3 != 2 and gcd(t, 1-8*v) == 1:
            x = abs(1-8*v)
            k, rem = divmod(x*x+16*t*t-1, 1 << m)
            assert not rem and k % 3 == 2
            points.add((x, 4*t))
            parity.symmetric_difference_update([k])
    direct = set()
    primes = set()
    for k in range(2, peak+1, 3):
        n = 1+(k << m)
        for x in range(1, isqrt(n)+1, 2):
            y = isqrt(n-x*x)
            if y*y == n-x*x and gcd(x, y) == 1:
                direct.add((x, y))
        if pow(3, (n-1)//2, n) == n-1:
            primes.add(k)
    assert points == direct and parity == primes
    print("m, labels, points, primes", m, (peak+1)//3, len(points), len(primes))


def target():
    # The large checks use exponents alone. B=2^p, H=8B.
    m, bits = 332_192_807, 55_365_470
    a, c, p = bits+3, 2*bits+3, 3*bits+3
    assert m == 2*p-19 and p == bits+c
    assert 383*(1 << 19) < 3*(1 << 26)-1 < 384*(1 << 19)
    assert 1+a+c == p+4
    assert 1+a+c+2*(bits-1) < m-4
    assert m-4 > p+6
    # Primitive loss bound at B>=2^16, with log(20B)<4+p.
    assert 6*7*100 < 50*85 and 7*(5+16)+20 < (1 << 16)//10
    assert 49*(1 << 14) > 32**2 * 16 * 34
    print("rank strictly above 2^", bits-14)


if __name__ == "__main__":
    target()
    moments()
    for bits, exponent in [(1, 17), (2, 21), (3, 25), (5, 35), (7, 45)]:
        differences(bits, exponent)
    for exponent, peak in [(17, 11), (21, 47), (25, 95)]:
        point_test(exponent, peak)
