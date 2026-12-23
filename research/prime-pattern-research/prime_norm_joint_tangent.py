"""Test unimodular tangent boxes and exact agreement at a distinct prime."""

from math import gcd, isqrt

import numpy as np
from flint import fmpz

from prime_cache_edges import actual_points
from prime_norm_saturated import positive_six


FORMS = ((4, 3, 1, -1), (1, 6, 1, 0))


def geometry():
    checks = wrong = 0
    for k in (96, 128, 192):
        for w in (12, 24, 40):
            normal, tangent = 2**(k-w-32), 2**(k-w//2-32)
            if normal < 128:
                continue
            for edge in (2**(2*k-27), 511*2**(2*k-9)-96):
                n = edge+(31-edge) % 96
                f = isqrt(n//7)
                for a, b, c, d in FORMS:
                    assert a*c+b*d == 1
                    for sign in (-1, 1):
                        for u in (sign*normal, sign*(2*normal-1)):
                            for v in (0, tangent-1):
                                x, y = f+c*u+b*v, f+d*u-a*v
                                norm = a*x*x+b*y*y
                                assert min(x, y) > 0
                                assert norm == 7*f*f+2*f*u+a*(x-f)**2+b*(y-f)**2
                                assert 0 < sign*(norm-n)*2**w < n
                                wrong += sign*(a*x*x+b*(f+d*u+a*v)**2-n) <= 0
                                checks += 1
    assert wrong
    print("endpoint checks, broken tangent sign errors", checks, wrong)


def change_of_basis():
    total = 0
    for m in (12, 35, 48, 63, 96, 120):
        u, v = np.indices((m, m))
        for a, b, c, d in FORMS:
            x = (c*u+b*v) % m
            y = (d*u-a*v) % m
            assert np.unique(m*x+y).size == m*m
            field = (a*u*u+b*v*v-31) % m == 0
            changed = np.fft.fft2(field[x, y])
            # Original coordinates are transformed by a matrix of determinant -1.
            original = np.fft.fft2(field)
            h, j = (a*u+d*v) % m, (b*u-c*v) % m
            assert np.all(np.gcd(m, np.gcd(u, v)) == np.gcd(m, np.gcd(h, j)))
            assert np.max(abs(changed-original[h, j])) < 1e-7
            total += m*m
    print("permuted frequencies", total)


def nearby():
    examples = set()
    counts = []
    for m in (96, 480, 672):
        largest = cases = composites = 0
        for n in range(100000+(31-100000) % 96, 120001, 96):
            if gcd(n, m) != 1:
                continue
            for step in (-m, m):
                p = n+step
                while not fmpz(p).is_prime():
                    p += step
                assert p > 0 and p != n and p % m == n % m
                examples.add(p)
                largest = max(largest, abs(p-n)//m)
            cases += 1
            composites += not fmpz(n).is_prime()
        counts.append((m, cases, composites, largest))
    assert all(len(actual_points([p])) == positive_six(p) == 1 for p in examples)
    print("modulus, targets, composite centers, maximum steps", counts, "unique primes", len(examples))


def margins():
    k, w = 166096420, 1440000
    normal, tangent = k-w-32, k-w//2-32
    loss = 9004000+20000+36+60+24
    large = 2*(normal+tangent-loss)-3*214000007
    middle = 2*(normal-loss)-tangent
    assert min(large, middle) > 2*8600
    prime_margin = 2*k-27-w-164650007-28-(k+29)
    assert prime_margin > 6300
    assert 78*2**72 > 100*(2**70+2**52)
    assert (k-456)+(k+100)-(2*k-27) == -329
    print("Fourier and prime slack bits", large/2, middle/2, prime_margin)


if __name__ == "__main__":
    margins()
    geometry()
    change_of_basis()
    nearby()
