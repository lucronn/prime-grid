"""Hasse translations and support inside singly represented height coefficients."""

from collections import Counter, defaultdict
from cmath import exp, pi
from functools import lru_cache
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import K, multiplicities
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import up
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections import levels
from structure import primes_through


def valuation(n):
    return (n & -n).bit_length()-1


@lru_cache(None)
def choices(wheel, length, low, b, target):
    high = length//low
    inverse = pow(wheel, -1, high)
    fixed = min(length, high << valuation(b)) if b else length
    erase = balanced = inverse
    load = 0
    bit = fixed
    while bit < length:
        toggle = bit >> valuation(b)
        if (target-erase*b) & bit:
            erase += toggle
        if (target-balanced*b) & bit:
            if load % 2 == 0:
                balanced += toggle
            load += 1
        bit *= 2
    assert (target-erase*b) % length < fixed
    assert (balanced//high).bit_count() == up(load, 2)
    assert ((target-balanced*b) % length//fixed).bit_count() == load//2
    lifts = (inverse, erase, balanced)
    assert all((wheel*a-1) % high == 0 for a in lifts)
    return lifts


def value(terms, a, b, target, order, length):
    shift = (target-a*b) % length
    return sum(((shift+a*e) % length & order) == order for e in terms) % 2


def check(wheel, k, d, s):
    size, q = wheel << k, 1 << s
    stride = size//q
    low = stride//(4*wheel)
    length = 1 << size.bit_length()
    series = factor(size//2-1)
    stats = Counter()
    for y in range(2*up(175*size, 2048), size, 2):
        if y % 3 == 0:
            continue
        terms = [e for e, count in coefficients(series, y)[0].items() if count % 2]
        for x0 in range(1, stride, 4):
            n = 2*y*y-x0*x0
            if (n+1) % (2 << d) != 1 << d or gcd(n, wheel) != 1:
                continue
            b = (x0-1)//4
            indices = []
            for i in range(-2*q, 2*q):
                x = x0+stride*i
                n = 2*y*y-x*x
                if n > 0 and x % 3 and multiplicities(x, y, n)[0]:
                    indices.append(i)
            expected = iter(levels(indices, 4*q))
            stats["starts"] += 1
            for depth in range(s+2, -1, -1):
                step = 1 << depth
                order = length-1-(4*q-step)*low
                for label in range(step):
                    first = -2*q+(label+2*q) % step
                    target = order-first*low
                    bit = next(expected)
                    lifts = choices(wheel, length, low, b, target)
                    for a in set(lifts):
                        assert value(terms, a, b, target, order, length) == bit
                    stats["nodes"] += 1
                    stats["changed dilation"] += lifts[0] != lifts[1]
                    stats["bad inverse"] += value(terms, lifts[1]+2, b, target, order, length) != bit
    assert stats["bad inverse"] and stats["changed dilation"]
    print("Tree", wheel, k, d, s, dict(stats))
    return stats


def phases(wheel, k, d, s):
    size = wheel << k
    stride = size >> s
    period = 1 << d
    low = stride//(4*wheel)
    roots = {x*x % (2*period): x for x in range(1, period, 4)}
    bins = defaultdict(Counter)
    start = 2*up(175*size, 2048)
    cycle = 3*period*wheel
    for y in range(start, min(size, start+cycle), 2):
        copies = up(size-y, cycle)
        h = valuation(y)
        if y % 3 == 0 or 2*h+3 > d:
            continue
        representative = roots[(1+2*y*y-period) % (2*period)]
        for x0 in range(representative, stride, period):
            if gcd(2*y*y-x0*x0, wheel) == 1:
                b = (x0-1)//4
                assert valuation(b) == 2*h-2
                bins[y % wheel, x0 % wheel, y % 3, h][b % low] += copies
    uneven = 0
    for (*_, h), hist in bins.items():
        width = 1 << (2*h+1)
        assert len({b % width for b in hist}) == 1
        uneven += len(hist) != low//width or len(set(hist.values())) != 1
    if (size-start) % cycle == 0:
        assert uneven == 0
    print("Phase bins, uneven, starts", wheel, k, d, s, len(bins), uneven,
          sum(sum(hist.values()) for hist in bins.values()))


def balance():
    for length in (256, 1024):
        high = 16
        low = length//high
        tested = suboptimal = 0
        for wheel in (5, 7):
            for b in range(low):
                for offset in range(high):
                    target = -1+low*offset
                    inverse, _, balanced = choices(wheel, length, low, b, target)

                    def cost(a):
                        return max(a.bit_count(), ((target-a*b) % length).bit_count())

                    best = min(map(cost, range(inverse, length, high)))
                    suboptimal += cost(balanced) > best
                    tested += 1
        print("Balance and suboptimal", length, tested, suboptimal)


def shells():
    series = factor(127**2//4)
    primes = [p for p in primes_through(127) if p % 4 == 3]
    tested = 0
    for p in primes:
        t = (p+1)//4
        e = t-2*t*t
        assert series[(p*p-1)//4] == [(e, True)]
        for a in (-9, -3, 1, 7):
            for shift in (0, 11, 59):
                residue = (a*e+shift) % 256
                poly = 1
                for _ in range(residue):
                    poly ^= poly << 1
                assert poly.bit_count() == 1 << residue.bit_count()
                tested += 1
    print("Singleton shells and expansions", len(primes), tested)


def sums():
    tests = sharp = 0
    for h in range(1, 8):
        size = 1 << h
        roots = [exp(2j*pi*i/size) for i in range(size)]
        for a in range(1, size, 2):
            data = [a*(t-2*t*t) % size for t in range(size)]
            assert len(set(data)) == size
            for b in range(size):
                value = sum(roots[(x+b*t) % size] for t, x in enumerate(data))
                square = round(abs(value)**2)
                assert abs(abs(value)**2-square) < 1e-6 and square <= 4*size
                assert b or square == 0
                tests += 1
                sharp += square == 4*size
    print("Complete sums and equality", tests, sharp)


def bounds():
    nu = K-47711
    assert 100**20000 < (11**2200*89**17800) << 9999
    # Potential scaled by 16 and transition weights by 5^4.
    potential = (16, 8, 9, 8)
    for carry in range(-3, 4):
        row = 0
        restricted = 0
        for word in range(16):
            u, v, w, t = [(word >> j) & 1 for j in range(4)]
            next_carry = carry+3*u+v-3*w-t
            if next_carry % 2:
                continue
            weight = 5**(4-word.bit_count())
            row += weight*potential[abs(next_carry//2)]
            if u != v:
                restricted += weight
        assert 6*row <= 7*625*potential[abs(carry)]
        assert restricted <= 260
    assert 11*nu//100 > 18_000_000
    assert 2*(83_600_000-nu//2-1)**2 > 1000*nu
    assert 41_800_000+2*47711+512 < 42_000_000
    m = K//2-5
    blocks = [m]
    end = m
    while K-end > 10_000:
        width = (K-end)//4
        end += width
        assert end+2*width <= 2*m-240
        blocks.append(width)
    assert 2*(m+2) < 1 << 28 and len(blocks) < 64
    lower = sum(b//2-5*(isqrt(b)+1) for b in blocks)
    print("Blocks, ignored top, guaranteed ones, total support exponent",
          len(blocks), K-end, lower, m-29+lower)
    assert lower > 82_000_000


if __name__ == "__main__":
    bounds()
    shells()
    sums()
    balance()
    phases(5, 12, 8, 2)
    phases(7, 13, 9, 3)
    phases(5, 18, 8, 8)
    phases(7, 19, 9, 8)
    stats = Counter()
    for shape in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        stats.update(check(*shape))
    print("All trees", dict(stats))
