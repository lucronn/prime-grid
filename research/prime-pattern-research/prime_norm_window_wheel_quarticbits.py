"""Empirical controls for bit projections of two halfway Euler values."""

from collections import Counter
from itertools import product
from math import comb, isqrt, log

import numpy as np
from flint import nmod_mat, nmod_poly

from prime_norm_window_wheel_quartictriple import END, ROWS, q


def trial(n, primes):
    assert n > 1
    for p in primes:
        if p*p > n:
            return True
        if n%p == 0:
            return False
    assert primes[-1]**2 > n
    return True


def root(p, order):
    divisors = [d for d in q.primes_to(order) if order%d == 0]
    for a in range(2, p):
        x = pow(a, (p-1)//order, p)
        if all(pow(x, order//d, p) != 1 for d in divisors):
            return x
    raise AssertionError("missing generator")


def orbit(p, order, start=1):
    generator = root(p, order)
    return np.array([start*pow(generator, i, p)%p for i in range(order)], dtype=np.int64)


def energy(p, values):
    h = len(values)
    difference = (values[:, None]-values[None, :])%p
    count = np.bincount(difference.ravel(), minlength=p)
    additive = np.bincount(((values[:, None]+values[None, :])%p).ravel(), minlength=p)
    assert count[0] == h and count@count == additive@additive
    histogram = Counter(count[1:].tolist())
    assert all(v%h == 0 for v in histogram.values())
    assert (count@count)**2 <= 77**2*h**5
    ordered = sorted((x for x, y in histogram.items() for _ in range(y//h)), reverse=True)
    assert sum(ordered) == h-1
    for t in range(1, min(len(ordered), isqrt(h))+1):
        assert sum(ordered[:t])**3 <= 125*(h*t)**2
    return int(count@count)


def check_small(p, l, m, stats):
    h = l//2
    nonresidues = [b for b in range(1, p) if pow(b, (p-1)//2, p) == p-1]
    direct = np.array([(b, pow(b, m, p), -pow(b, h, p)%p) for b in nonresidues])
    s = orbit(p, h, root(p, l))
    d = orbit(p, m)
    bases = (s[:, None]*d[None, :])%p
    z = np.array([pow(int(u), m, p) for u in s])
    x = np.array([pow(int(u), h, p) for u in d])
    assert set(z) == set(s) and set(x) == set(d)
    matrix = np.column_stack((bases.ravel(), z.repeat(m), np.tile(x, h)))
    assert np.array_equal(direct, matrix[matrix[:, 0].argsort()])
    assert len(direct) == h*m and np.count_nonzero(direct[:, 2] == 1) == h
    stats["complete tuples"] += len(direct)
    energy(p, z)
    energy(p, x)
    for bits in (2, 3, 4, 5):
        mask = (1 << bits)-1
        keys = (direct & mask) @ np.array([1, 1 << bits, 1 << (2*bits)])
        missing = 2**(3*bits)-len(np.unique(keys))
        stats["missing", bits] += missing
        stats["full", bits] += missing == 0
    for r, u, v in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 2, 3), (3, -2, 5)):
        theta = 2j*np.pi/p
        direct_sum = np.exp(theta*((direct @ np.array([r, u, v]))%p)).sum()
        kernel = np.exp(theta*((r*bases)%p))
        factored = np.exp(theta*u*z) @ kernel @ np.exp(theta*v*x)
        assert abs(direct_sum-factored) < 1e-7
        if r:
            # Weighted fourth moment, valid even with arbitrary unit phases on d.
            assert abs(direct_sum)**4 <= h**3*p*energy(p, d)+1
        stats["frequencies"] += 1


def labels():
    primes = q.primes_to(1_100_000)
    stats = Counter()
    for a in range(4, 11):
        big = 2**a
        l = big**2
        records = 0
        for v in ROWS:
            if abs(v) >= big:
                continue
            m = l+q.high_sign(v, a%2)*big+v
            p = 1+l*m
            assert p%24 == 17 and m%2 == 1
            is_prime = trial(p, primes)
            for b in (3, 6):
                z = pow(b, m, p)
                x = -pow(b, l//2, p)%p
                assert (pow(z, l//2, p) == p-1) == is_prime
                assert (pow(x, m, p) == 1) == is_prime
                stats["base checks"] += 1
            if not is_prime:
                stats["composite"] += 1
                continue
            assert pow(pow(4, m, p), l//2, p) == 1
            records += 1
            if a == 4:
                check_small(p, l, m, stats)
        print("a and primes", a, records)
        stats["prime"] += records
    assert stats["complete tuples"] > 0
    print("toy checks", dict(stats))


def auxiliary(h, t):
    p = next(n for n in range(h*h+1, 3*h*h, h) if trial(n, q.primes_to(150)))
    group = orbit(p, h)
    differences = Counter(int(v) for v in ((group[:, None]-group[None, :])%p).ravel() if v)
    representatives = {}
    for v, count in differences.most_common():
        representatives.setdefault(pow(v, -h, p), count)
    selected = list(representatives)[:t]
    assert len(selected) == t
    b = next(i for i in range(1, h) if i**3 >= h*t)
    a = h//b
    depth = (a+1)//2
    terms = list(product(range(a), range(b), range(b)))
    height = t*(depth*a+depth*(depth-1)//2)
    assert height < len(terms) and a*b <= h and a+h*(b-1) < p
    # Coefficients of x^j after clearing both poles of the kth derivative.
    equations = nmod_mat(height, len(terms), p)
    for index, (i, j, k) in enumerate(terms):
        for row, d in enumerate(selected):
            pos = row*(height//t)
            for order in range(depth):
                for left in range(order+1):
                    weight = comb(i+j*h, left)*comb(k*h, order-left)*pow(d, j+k, p)
                    for delta in range(left+1):
                        slot = pos+i+order-left+delta
                        equations[slot, index] = (int(equations[slot, index])
                                                  +weight*comb(left, delta))%p
                pos += a+order
    kernel, dim = equations.nullspace()
    assert dim > 0
    x = nmod_poly([0, 1], p)
    poly = nmod_poly([], p)
    for index, (i, j, k) in enumerate(terms):
        poly += int(kernel[index, 0])*x**(i+j*h)*(x+1)**(k*h)
    assert poly.degree() >= 0
    points = [u for u in range(1, p-1) if pow(u, h, p) in selected
              and pow(u, h, p) == pow(u+1, h, p)]
    assert len(points) == sum(representatives[d] for d in selected)
    divisor = nmod_poly([1], p)
    for u in points:
        divisor *= (x-u)**depth
    assert not poly%divisor
    print("auxiliary p, h, t, depth, hits, degree, nullity", p, h, t, depth,
          len(points), poly.degree(), dim)


def physical():
    # Work with exponents, never allocate a target-sized integer.
    assert (4*END+1)*log(2)+4 < 2**28
    assert 77*8 < 5**4
    assert 5**8 < 2**19
    assert 64*17**2 < 5*15*16**2
    limit = q.START//4-6
    print("one, three, arbitrary scattered", limit-56, limit-168, limit//57)
    for h in (4096, 4097, 8192, 65535, 10**6):
        b = 1
        for t in range(1, isqrt(h)+1):
            while b**3 < h*t:
                b += 1
            a, d = h//b, (h//b+1)//2
            assert t*(a*d+d*(d-1)//2) < a*b*b
            assert (2*b*h)**3 <= 125*(h*t)**2*d**3
            assert 8*(a+(b-1)*h) < h*h


if __name__ == "__main__":
    physical()
    for size, classes in product((32, 64), (1, 3)):
        auxiliary(size, classes)
    labels()
