"""Integral T_5, aligned unit pairs and exact symbolic centers."""

from collections import Counter
from functools import cache
from itertools import islice
from math import ceil, prod

import numpy as np
from flint import fmpz

from quadratic_line_radius_strip_singular_grid_carry import initial
from quadratic_line_radius_strip_singular_grid_ray import L, Y, form, solve
from quadratic_line_radius_strip_singular_grid_weight import loss
from quadratic_line_radius_strip_ternary_line import log_interval
from structure import primes_through


def valuation(n):
    return (n & -n).bit_length()-1


def matrices():
    # Exact coefficient arithmetic in Q=q^3 to q-index 5*26.
    limit = 44

    def multiply(f, g):
        return [sum(f[i]*g[k-i] for i in range(k+1)) for k in range(limit+1)]

    one = [1]+[0]*limit
    unit = one.copy()
    for j in range(1, limit+1):
        for _ in range(8):
            for i in range(limit, j-1, -1):
                unit[i] -= unit[i-j]
    e4, e6 = one.copy(), one.copy()
    for d in range(1, limit+1):
        for i in range(d, limit+1, d):
            e4[i] += 240*d**3
            e6[i] -= 504*d**5

    @cache
    def series(e, a, b):
        if b:
            return multiply(series(e, a, 0), e6)
        if a:
            return multiply(series(e, a-1, 0), e4)
        return multiply(series(e-1, 0, 0), unit) if e else one

    def basis(k, e):
        b = k % 4//2
        return series(e, (k-6*b)//4-e, b)

    for start, stop in [(4, 56), (58, 80)]:
        stats = Counter()
        best = {}
        for k in range(start, stop+1, 2):
            h = (k-6*(k % 4//2))//4
            for e in range(1, h+1):
                if e % 3 == 0:
                    continue
                column = basis(k, e)
                image = [0]*27
                for i in range(1, 27):
                    if 5*i >= e and (5*i-e) % 3 == 0:
                        image[i] = column[(5*i-e)//3]
                    if i % 5 == 0 and i//5 >= e and (i//5-e) % 3 == 0:
                        image[i] += 5**(k-1)*column[(i//5-e)//3]
                stats["columns"] += 1
                for f in range(5*e % 3, h+1, 3):
                    coefficient = image[f]
                    stats["edges"] += 1
                    if not coefficient:
                        continue
                    price = 2*valuation(coefficient)+3*(e-f)
                    assert price >= 9, (k, e, f, price)
                    best[f-e] = min(price, best.get(f-e, price))
                    stats["nonzero"] += 1
                    target = basis(k, f)
                    for i in range(f, 27, 3):
                        image[i] -= coefficient*target[(i-f)//3]
                assert not any(image)
        print("Weights, counts, minimum prices at -2, -1, 1, 2",
              start, stop, dict(stats), [best.get(i) for i in (-2, -1, 1, 2)])
    initial()


def logs():
    l2, h2 = log_interval(3)
    a, b = log_interval(9)
    c, d = log_interval(63)
    return 2+a/h2, 2+b/l2, 5-d/l2, 5-c/h2


def height(s):
    exponent = 2**(s-3)
    low5, high5, low31, high31 = logs()
    j = ceil((L-2-exponent*low5)/(2*low31))
    low = 3+exponent*low5+2*j*low31-L
    high = 3+exponent*high5+2*j*high31-L
    assert j > 0 and 1 < low < high < 12
    assert high-2*high31 < 1
    return j, low, high


def units(m):
    r = 1
    while (r*r-r+8) % m:
        r = (r-(r*r-r+8)*pow(2*r-1, -1, m)) % m
    z = pow(r, pow(3, -1, m//4), m)
    assert r % 32 == 25 and pow(z, 3, m) == r
    return r, z


def common_pair(t, m, r, z):
    v = (z-2*pow(z, -1, m))*t*pow(2*r-1, -1, m) % m
    u = (t*pow(z, -1, m)-4*v*pow(r, -1, m)) % m
    assert z*(u+4*v*pow(r, -1, m)) % m == t
    assert (2*u+r*v)*pow(z, -1, m) % m == t
    return u, v


def primes(t, m, r, z):
    u0, v0 = common_pair(t, m, r, z)
    seen = set()
    k = 1
    while True:
        u = u0+k*m
        for i in range(-512, 512):
            v = v0+i*m
            q = form(u, v)
            if q > Y and q not in seen and fmpz(q).is_prime():
                assert q % m == t*t % m
                seen.add(q)
                yield q, u, v
        k += 1


def columns(items, wheel):
    split = 1 << 40
    high, low = zip(*(divmod(q, split) for q, _, _ in items))
    hi = np.array(high, dtype=np.int64)
    lo = np.array(low, dtype=np.int64)
    flags = np.empty((len(items), len(wheel)), dtype=np.uint8)
    target = 0
    for i, p in enumerate(wheel):
        roots = np.arange(1, (p+1)//2, dtype=np.int64)
        nonsquare = np.ones(p, dtype=np.uint8)
        nonsquare[roots*roots % p] = 0
        flags[:, i] = nonsquare[((hi % p)*(split % p)+lo) % p]
        if p != 3 and not nonsquare[8 % p]:
            target |= 1 << i
    packed = np.packbits(flags, axis=1, bitorder="little")
    return [int.from_bytes(row, "little") for row in packed], target


def center(s, bound):
    m = 1 << (s-1)
    exponent = m//4
    r, z = units(m)
    j, low, high = height(s)
    t = pow(pow(31, j, m)*(z-2*pow(z, -1, m)), -1, m)
    wheel = [p for p in primes_through(bound) if p not in (2, 5, 31)]
    dim = len(wheel)
    items = [next(primes(t, m, r, z)), *islice(primes(1, m, r, z), dim+65)]
    assert len({q for q, _, _ in items}) == len(items)
    vectors, target = columns(items, wheel)
    mask, used = solve(vectors, dim, target)
    chosen = [row for i, row in enumerate(items) if mask >> i & 1]
    b = prod(q for q, _, _ in chosen)
    assert b % 3 == 1 and b % m == t*t % m
    for i, (q, u, v) in enumerate(chosen):
        assert fmpz(q).is_prime() and q == form(u, v)
        assert (u % m, v % m) == common_pair(t if i == 0 else 1, m, r, z)
    assert all(pow(8*b, (p-1)//2, p) == p-1 for p in wheel if p != 3)
    assert pow(5, exponent, m) == 1 and exponent % 3 in (1, 2)
    trace = (z*t+2*b*pow(z*t, -1, m)) % m
    residue = pow(31, 2*j, 2*m)*(8*b-trace**2) % (2*m)
    assert residue == 2*m-1
    a = 117_510_945
    assert high+b.bit_length()+L < 3*a-3
    print("Depth, height, t, anchor, wheel, dimension, used, selected",
          s, j, t, items[0][0], bound, dim, used, len(chosen))
    print("Bits in b0, b0 mod 10^12, negative symbols, label, log2(A/X) range",
          b.bit_length(), b % 10**12, dim-1, residue,
          float(low+b.bit_length()-1), float(high+b.bit_length()))


def budget(s):
    d = 2**(s-3)-1
    m = 1+4*d-d.bit_count()+loss(d)
    assert m == 4*d
    assert 90*(d+1) > 20*(m-1)+9*(d+2)
    print("Depth, repetitions, capacity consumed by power of five",
          s, d+1, ceil((d+1)*logs()[1]))


if __name__ == "__main__":
    matrices()
    for depth in (28, 29, 30, 31):
        budget(depth)
    for limit in (1024, 4096, 16384):
        center(29, limit)
    center(30, 16384)
