"""Finite arithmetic for the low-precision uniqueness bound on one-layer seeds."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd

import numpy as np

from quadratic_gaussian import bilinear
from quadratic_lift import gradient, seeds
from quadratic_reverse import norm
from quadratic_single_bounds import M, N, U_BITS, V_BITS


def multiply(first, second):
    """Cyclotomic ring multiplication on four coefficients."""
    out = [0]*4
    for i, a in enumerate(first):
        for j, b in enumerate(second):
            k = i+j
            out[k % 4] += a*b if k < 4 else -a*b
    return tuple(out)


def conjugate(point):
    a, b, c, d = point
    return a, -d, -c, -b


def ring_checks():
    counts = Counter()
    for p in product(range(-3, 4), repeat=4):
        q, d = norm(p), bilinear(p)
        assert multiply(p, conjugate(p)) == (q, d, 0, -d)
        counts["relative norms"] += 1
        if q % 2 == 0:
            continue
        for i in range(4):
            root = tuple(int(i == j) for j in range(4))
            rotated = multiply(root, conjugate(p))
            for sign in (-1, 1):
                if any((a-sign*b) % 4 for a, b in zip(p, rotated)):
                    continue
                assert i % 2 == 0
                twist = (1, 0, 0, 0) if i == 0 else (0, 0, 0, 1)
                if sign < 0:
                    twist = multiply(twist, (0, 0, 1, 0))
                changed = multiply(twist, p)
                a, b, c, d = changed
                assert (b+d) % 4 == (2*c) % 4 == 0
                counts["conjugate twists"] += 1
    print("Cyclotomic checks", dict(counts))


def skew_checks():
    counts = Counter()
    for h in (8, 16, 32, 64, 128):
        table = list(seeds(h))
        assert len(set(table)) == h*h//16
        # Enumerate the small homogeneous kernel by exact congruences.
        for r in table:
            a, b, c, d = r
            u, v, w, x = gradient(r)
            inv = pow(a*v-b*u, -1, h)
            for i, j in product(range(-3, 4), repeat=2):
                q, z = -c*i-d*j, -w*i-x*j
                first = (v*q-b*z)*inv % (h//2)
                second = (a*z-u*q)*inv % h
                if not (first % 2 or second % 2 or i % 2 or j % 2):
                    continue
                residue = (first % 2, second % 2, i % 2, j % 2)
                assert residue in ((0, 0, 1, 0), (0, 1, 1, 1), (0, 1, 0, 1))
                counts["primitive reductions"] += 1
        if h >= 16:
            # For each primitive parity test a fixed small set of kernel directions.
            for vec in product(range(-2, 3), repeat=4):
                if not any(x % 2 for x in vec):
                    continue
                hits = sum(sum(x*y for x, y in zip(r, vec)) % (h//2) == 0
                           and sum(x*y for x, y in zip(gradient(r), vec)) % h == 0
                           for r in table)
                assert hits <= (4 if vec[2] % 2 else 8)
                counts["direction tests"] += 1
    print("Skew", dict(counts))


def conic_checks():
    counts = Counter()
    largest = 0
    for q in (4, 8, 16, 32, 64, 128):
        first, second = np.indices((q, q))
        common = np.gcd(np.gcd(first, second), q)
        for r, s in ((1, 0), (3, 1), (5, 4), (7, 3)):
            form = (r*(first**2+2*second**2)+4*s*first*second) % q
            for rhs in (1, 3, 5, 7):
                mask = form == rhs % q
                assert mask.sum() <= 4*q
                spectrum = np.abs(np.fft.fft2(mask))
                assert spectrum[common == 1].max() < 1e-8
                ratio = spectrum/np.sqrt(q*common)
                largest = max(largest, float(ratio.max()))
                assert largest < 512
                counts["frequency checks"] += q*q
                counts["axis checks"] += 2*(q-1)
        for a, b in product(range(q), repeat=2):
            if gcd(a, b, 2) > 1:
                continue
            roots = [t for t in range(q) if (a*(1+2*t*t)+4*b*t) % q == 0]
            assert len(roots) <= 4
            if roots:
                assert a % 4 == 0 and b % 2
            counts["direction congruences"] += 1
        for z, w in product(range(q), repeat=2):
            if gcd(z, w, 2) == 1:
                value = 3*(z*z+2*w*w)+4*z*w
                assert gcd(value, 4) == (1 if z % 2 else 2)
                counts["primitive valuations"] += 1
    print("Conic controls and largest normalized modulus", dict(counts), largest)


def certificate():
    log_h = M//2
    k = 27_682_739
    assert 2*k == log_h+3 and 3*log_h == N+3
    assert 2*N//4+1 < 2**27
    # Two real quadratic units with equal squares have quotient ±1 mod h/2.
    assert 9**4*8*7**2*14*16 < 2**30
    # Complete sum bound, dyadic shells and interval transforms, with slack.
    assert log_h < 2**26 and (128**2)**3 >= 18**3*128**4
    assert 6**2*2**13*2**52*2*4 < 2**75
    assert 7**2*40**2 < 2**17 and 7**2*14**2 < 2**14
    differences = 9*7*4*14**2*32**2*(Q(4, 3)+12)
    assert differences < 2**30
    assert 3*92+14 == 290
    exposure = Q(101)+N-Q(3, 2)-k-(U_BITS+V_BITS-5)
    assert exposure < -2_682_544
    print("Bits per coordinate, free seed bits, collision log2 upper",
          k, 2*k-4, float(exposure))


if __name__ == "__main__":
    certificate()
    ring_checks()
    skew_checks()
    conic_checks()
