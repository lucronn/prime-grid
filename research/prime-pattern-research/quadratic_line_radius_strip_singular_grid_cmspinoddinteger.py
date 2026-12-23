"""Positive multiplicities on actual integer shells and sparse-support bounds."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddfold import pull
from quadratic_line_radius_strip_singular_grid_cmspinoddneighbor import (
    act, character, physical, shell,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddrows import direct_rows, dot, maps
from quadratic_line_radius_strip_singular_grid_cmspintail import factors


def forward(path):
    z = x = w = 1
    for i, e in enumerate(path):
        t = z if i else -z
        z, x, w = t+e*((5*w-x)//2), -t+e*((3*x+5*w)//2), -t+e*((w-x)//2)
    return z, x, w


def unfolded(row, path):
    dual = tuple(2*i for i in row)
    for i in reversed(range(len(path))):
        dual = pull(dual, path[i], 1 if i else -1)
    a, b, c = dual
    return a+(b+5*c)//2, abs(a+(3*b-5*c)//2), abs(a-(b+c)//2)


def binary_reps(n):
    for v in range(1, isqrt(2*n//5)+1, 2):
        u = isqrt(2*n-5*v*v)
        if u*u+5*v*v == 2*n:
            yield u, v


def ideal_count(n, symbol):
    total = prod(e+1 if character(symbol, p) == 1 else int(e % 2 == 0)
                 for p, e in factors(n))
    assert total % 2 == 0
    return total//2


def content_weight(c):
    return prod(2*e+1 for p, e in factors(c) if character(-5, p) == 1)


def compare(m, h, stats):
    y = m << h
    seeds = shell(1 << h)
    target = [physical(v) for v in shell(y)]
    vector_counts = Counter(physical(act(matrix, v)) for matrix in maps(m, h == 1)
                            for v in seeds)
    assert vector_counts == {v: content_weight(gcd(*v)) for v in target}
    stats["nonunit vectors"] += sum(c > 1 for c in vector_counts.values())
    stats["vector images"] += sum(vector_counts.values())
    stats["target vectors"] += len(target)
    paths = {path: forward(path) for path in product((-1, 1), repeat=h-1)}
    assert set(paths.values()) == set(map(physical, seeds))
    distinct = Counter()
    for row in direct_rows(m, h == 1):
        for path, seed in paths.items():
            triple = unfolded(row, path)
            assert dot(row, seed) == triple[0]
            distinct[triple] += 1
    expected = Counter()
    actual = Counter(x for z, x, w in target)
    pairs = Counter(x for x, u, v in distinct)
    bound = 2*y*y
    for t in range(1, isqrt(bound)+1, 2):
        x = t if t % 4 == 1 else -t
        n = bound-x*x
        expected.update((x, u, v) for u, v in binary_reps(n))
        assert pairs[x] == ideal_count(n, -5)
        assert actual[x] == ideal_count(n, -10)
        ratio = Fraction(1)
        for p, e in factors(gcd(x, m)):
            if character(2, p) == -1:
                ratio *= Fraction(1+(1+character(-5, p))*e, 1+(1+character(-10, p))*e)
        assert pairs[x] == ratio*actual[x]
        stats["signed labels"] += 1
        stats["negative"] += x < 0
        stats["pair excess"] += pairs[x] > actual[x]
        stats["pair deficit"] += pairs[x] < actual[x]
    assert distinct == expected
    stats["pairs"] += len(distinct)
    stats["shells"] += 1
    for strike in (1, 7):
        for bits in range(7):
            bins = Counter()
            for counts, sign in ((actual, 1), (pairs, -1)):
                for x, count in counts.items():
                    n = bound-x*x
                    if gcd(n, strike) == 1 and n % 5 in (2, 3):
                        bins[((x-1)//4) % (1 << bits)] += sign*count
            assert all(value % 2 == 0 for value in bins.values())
            stats["bins"] += 1 << bits


def estimates():
    height, m_bits, u_bits, cutoff = 332981295, 54999925, 108648096, 1 << 20
    slots = 113887511
    wheel = 8*3*5*7*11*13
    count = Counter((-1)**(p//2)*character(p, 5) for p in range(1, wheel, 2)
                    if gcd(p, wheel) == 1 and p % 8 in (3, 5))
    assert count == {1: 5760, -1: 5760}
    epsilon = Fraction(1, 1 << 125)
    sigma = 5760*(Fraction(1, cutoff**2)+Fraction(1, wheel*cutoff))
    huge = Fraction(110745324, 128)*(Fraction(1, 1 << 128)+epsilon*Fraction(1, 1 << 128))
    assert min(m_bits, u_bits) > 512
    single = (1+epsilon)*2*sigma+huge
    repeated = slots*((1+epsilon)*(sigma**2+2*sigma/cutoff**2)+huge)
    assert repeated < Fraction(3, 10**7)
    print("One slot, expected exceptions, ratio tail", float(single), float(slots*single), float(repeated))
    exponent = Fraction(m_bits-128, height)
    mean = (1+epsilon)*(1+Fraction(1, cutoff))**2*(1+Fraction(694*(m_bits-128), 2000))
    assert 2*slots*mean < 1 << 52 and 512*exponent > 84
    print("Truncated count, schedule moment, power", float(mean), float(2*slots*mean), float(512*exponent))
    # For p >= (3/2)^27 only the first factor can exceed p^(1/27).
    assert 3**27 < wheel*2**27
    exceptional = 11520+3
    log_bound = Fraction(height, 27)+11520+Fraction(11520*(1 << 27)*1000, wheel*27*693)
    log_bound += 6*exceptional
    print("Worst log upper", float(log_bound))
    assert log_bound < 13110000


def longer_divisors():
    height, m_bits, u_bits, cutoff = 332981295, 54999925, 108648096, 1 << 20
    exponent = Fraction(u_bits-128, height)
    assert 4096+(u_bits-128)//2 <= m_bits-128
    assert Fraction(-4096, 20)+1+87 < -116
    assert 4*(1+20*Fraction(694, 1000)) < 60 < 87*Fraction(693, 1000)
    assert 1+(u_bits-128)*Fraction(694, 1000) < 1 << 27
    assert sum(Fraction(1, j) for j in range(1, 20) if gcd(j, 10) == 1) < 2
    assert Fraction(5, 3)*(1+Fraction(1, cutoff))**2*(1+Fraction(1, 1 << 128))**2 < 2
    assert 240*exponent > Fraction(783, 10)
    print("Longer divisor power", float(240*exponent))


if __name__ == "__main__":
    for group in ((1, 3, 7, 9, 11, 13, 17, 19), (21, 23, 27, 29, 33, 39, 49, 77)):
        tally = Counter()
        for odd in group:
            for h in range(1, 5):
                if odd << h <= 640:
                    compare(odd, h, tally)
        print(dict(tally))
    estimates()
    longer_divisors()
