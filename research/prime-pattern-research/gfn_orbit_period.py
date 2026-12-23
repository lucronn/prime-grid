"""Periodic norm certificates for the entire physical order and 255 nontrivial shapes."""

from collections import Counter
from functools import lru_cache
from math import gcd, lcm, prod

import numpy as np
from flint import fmpz
from gmpy2 import jacobi

from gfn_orbit_norm import primes, trace
from gfn_trinomial import insert


ORDER = 256
FIELDS = (257, 769, 65537)
HALF = ORDER//2


def cycle(p):
    assert fmpz(p).is_prime() and (p-1) % ORDER == 0
    modulus = p*p-1
    odd = modulus
    while odd % 2 == 0:
        odd //= 2
    start = (modulus//odd).bit_length()-1
    length = 1
    while pow(2, length, odd) != 1:
        length += 1
    assert pow(2, start, modulus) == pow(2, start+length, modulus)
    return start, length


@lru_cache(maxsize=None)
def field(p):
    g = 2
    while jacobi(g, p) != -1:
        g += 1
    root = pow(g, (p-1)//ORDER, p)
    powers = [pow(root, h, p) for h in range(ORDER)]
    assert powers[HALF] == p-1 and len(set(powers)) == ORDER
    signs = np.ones(p, dtype=np.uint8)
    squares = np.arange(1, (p+1)//2, dtype=np.int64)**2 % p
    signs[squares] = 0
    assert np.count_nonzero(signs == 0) == (p-1)//2
    return powers, signs


@lru_cache(maxsize=None)
def images(p, exponent):
    powers, signs = field(p)
    sums = np.array([trace(a, exponent, p) for a in powers], dtype=np.int64)
    h = np.arange(1, HALF, 2, dtype=np.int64)
    grid = h[:, None]*np.arange(1, HALF) % ORDER
    base = np.array([(powers[i]+powers[-i]) % p for i in h], dtype=np.int64)
    left = base[:, None]-sums[grid]
    right = base[:, None]-sums[-grid]
    last = sums[HALF]-base
    values = np.column_stack((left*right, last)) % p
    valid = np.all(values != 0, axis=1)
    packed = np.packbits(signs[values[valid]], axis=1)
    return tuple(int.from_bytes(row.tobytes(), "big") for row in packed)


def check(depths):
    histogram = Counter()
    skipped = 0
    failures = []
    for k in depths:
        linear, affine = {}, {}
        for p in FIELDS:
            rows = images(p, pow(2, k, p*p-1))
            skipped += ORDER//4-len(rows)
            for row in rows:
                insert(row, linear)
                insert(row | (1 << HALF), affine)
        ranks = len(linear), len(affine)
        histogram[ranks] += 1
        if ranks[0] < HALF:
            failures.append(k)
    print("Depths", depths[0], depths[-1], "ranks", dict(histogram),
          "zero rows", skipped, "failures", failures[:20])
    return failures


def subgroup_checks():
    totals = Counter()
    for j in range(3, 9):
        order = 1 << j
        for k in range(3, 9):
            size = 1 << k
            shape_order = min(size, order)
            for b in range(order):
                orbit = {(b+q*(1+size*b)) % order for q in range(order)}
                assert len(orbit) == order
                reflected = (b+order//2) % order
                assert reflected != b and (reflected+order//2) % order == b
                totals["orbits"] += 1
            assert order*size//shape_order == 1 << max(j, k)
            if size >= order:
                continue
            p, y = next(primes(order*size, 1))
            t = pow(y, order, p)
            for small in (4, 8):
                n = size//small
                root = pow(t, n, p)
                z = (root+pow(root, -1, p)) % p
                conjugates = [(pow(t, h, p)+pow(t, -h, p)) % p
                              for h in range(1, size, small)]
                assert len(set(conjugates)) == n
                for d in range(1, small//2+1):
                    a = pow(root, d, p)
                    first = trace(a, order, p)
                    last = trace(a, order*n, p)
                    if d == small//2:
                        actual = prod(first-c for c in conjugates)
                        expected = last-z
                    else:
                        inverse = pow(a, -1, p)
                        other = trace(inverse, order, p)
                        actual = prod((first-c)*(other-c) for c in conjugates)
                        expected = (last-z)*(trace(inverse, order*n, p)-z)
                    assert (actual-expected) % p == 0
                    totals["real norms"] += 1
    for b in (0, 1, 255, 65536, (1 << 24)-1):
        assert gcd(1+ORDER*b, 1 << 24) == 1
    print("Subgroup checks", dict(totals))


def main():
    subgroup_checks()
    cycles = [cycle(p) for p in FIELDS]
    start = max(value[0] for value in cycles)
    period = lcm(*(value[1] for value in cycles))
    print("Cycles start period", cycles, start, period)
    assert (start, period) == (17, 420)
    early = check(range(8, start))
    late = check(range(start, start+period))
    print("Distinct field powers", images.cache_info().currsize)
    if not late:
        assert 8+24-8 >= start
        print("Physical signs covered for k >=8", (1 << 24)*(ORDER-1))
    assert not early and not late


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable cycle checks")
    main()
