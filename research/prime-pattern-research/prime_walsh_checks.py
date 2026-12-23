"""Finite checks for centered carry bounds, Walsh score moments, and the scaled draw."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt

from flint import fmpz

from prime_reflection_weights import fast_transform
from prime_shared_distance import addresses
from prime_walsh_top import krawtchouk_expansion, signed_moments, upper_mass
from probe import HI
from structure import primes_through


def centered():
    eps = F(1629000*91700+1025*2**21, 2**94)
    keep = 1-F(276, 2**94)
    assert 2**44*eps < F(".000135")
    assert (1-HI*F(".422"))**2 > F(1, 2)
    assert 8192+83_000_000+18 < 83_048_426-1
    menus = [
        (64, (4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128), 16, F(1, 8), 6,
         F("1.13"), ".0016", 143_000, 180_000),
        (256, tuple(2**i for i in range(2, 10)), 16, F(1, 4), 7,
         F("1.13"), ".0043", 101_900, 128_000),
        (512, tuple(2**i for i in range(2, 11)), 17, F(1, 2), 7,
         F("1.18"), ".0038", 66_000, 83_000),
    ]
    for maximum, menu, stride, eta, guard, cost, limit, first, second in menus:
        sample = 66_000_000//stride
        assert 96*(max(menu)-1) < 2**stride
        # log(1+x) >= x-x²/2 for positive x.
        x = cost-1
        assert (x-x*x/2)**2 >= F(96*max(menu), sample)
        risk = F(0)
        for radius in menu:
            alpha = 2*cost*radius/(sample*eta**2)
            beta = (radius/eta)**4*eps
            risk += sum(comb(24, h)*2**(h-1)*((alpha*h)**(2*h)+beta**h/keep)
                        for h in range(1, 25))
        assert risk < F(limit)
        worst = F(1)
        for s in range(2, maximum+1, 2):
            radius = next(r for r in menu if r >= 2*s)
            bits = (radius-1).bit_length()+guard
            delta = F(3, 4*radius)
            left = s*delta/2-comb(s, 2)*(delta*(1+eta)/radius+F(1, 2**6500))-F(s, 2**bits)
            right = 1-F(s-1, 2**bits)
            worst = min(worst, F(".422")*left*right/(bits+1))
        assert worst*66_000_000 > first and worst*83_000_000 > second
        print("degree, direct risk upper, full-length bits", maximum, float(risk), int(worst*83_000_000))
    # The bracket in the first sine lower bound is decreasing through 1/2.
    assert F(4, 3)-F(10, 6)+F(25, 72) == F(1, 72)
    assert F(75, 36) < F(10, 3) and F(22, 7)**2 < 10
    # Single-transition bound at x=1/2+y, compare the cubic coefficients exactly.
    assert F(5, 2)*(1-F(2, 3)) == F(5, 6)
    assert 10*(F(1, 3)-F(4, 3)) == -10


def gap_controls():
    # The circular zero threshold is always present after reindexing.
    count = sparse = 0
    for size in (2, 4, 6):
        radius = 2*size
        delta = F(3, 4*radius)
        for remainder in combinations(range(1, 13), size-1):
            points = (0,)+remainder
            gaps = [F(v-u, 13) for u, v in zip(points, points[1:]+(13,))]
            miss = sum(max(F(0), delta-F(min(v-u, 13-v+u), 13))
                       for u, v in combinations(points, 2))
            small = min(sum(gaps[::2]), sum(gaps[1::2]))
            assert small >= size*delta/2-miss
            if any(g < delta for g in gaps):
                sparse += small > 0
            count += 1
    assert sparse
    print("gap configurations, usable despite short gaps", count, sparse)


def fair_controls():
    for size in (4, 8):
        sample = [fast_transform(bits) for bits in product((1, -1), repeat=size)]
        direct = [F(sum(row[0]**(2*i) for row in sample), len(sample)) for i in range(9)]
        assert direct == signed_moments(size, 8)
        for j in range(0, size+1, 2):
            poly, unit = krawtchouk_expansion(size, [0]*(j//2)+[1], 1)
            lookup = {i: int(poly(i*i))//unit for i in range(-size, size+1, 2)}
            values = [[lookup[v] for v in row] for row in sample]
            assert all(lookup[i] == sum((-1)**r*comb((size-i)//2, r)*comb((size+i)//2, j-r)
                                        for r in range(j+1)) for i in lookup)
            assert sum(row[0]*row[1] for row in values) == len(sample)*(-1)**(j//2)*comb(size//2, j//2)
            if j == 2:
                assert all(sum(row) == 0 for row in values)
            if j == size:
                assert all(len(set(row)) == 1 for row in values)
        # Independent closed expression for the interpolation nodes 0,4,16.
        def upper(y):
            return y*y*F((y-16)**2, 4**2*12**2)+y*y*(y-4)*F(1, 16**2*12)*(1-F(5, 24)*(y-16))
        for y in range(size*size+1):
            assert upper(y) >= int(y >= 4)
        exact = sum(upper(row[0]**2) for row in sample)/len(sample)
        assert upper_mass([0, 4, 16], 4, direct) == exact
        counts = [sum(x*x >= 4 for x in row) for row in sample]
        mean = F(sum(counts), len(counts))
        variance = sum((c-mean)**2 for c in counts)/len(counts)
        assert variance != mean*(1-mean/size)
        print("fair signs, count mean, variance, independent variance",
              len(sample), float(mean), float(variance), float(mean*(1-mean/size)))


def grid(k):
    n = k-5
    wheel, scale, limit = 15, 1 << n, 1 << (2*k)
    step = 2*scale*wheel
    c = next(v for v in range(1, 2*wheel, 2) if scale*v % wheel == 2)
    origin = step*((3*limit+4*step-1)//(4*step))+scale*c-1
    primes = (269, 311, 383, 491)
    _, _, shifts = addresses(step, 8*limit, 256, primes, (1,)*4)
    assert len(set(shifts)) == 16
    trial = primes_through(isqrt(limit))
    half = n//2
    tags = range(16)
    rows = [[(-1)**((i & j).bit_count()) for j in tags] for i in tags]
    stats = Counter()
    labels = {}
    for anchor in range(1 << n):
        signs, flags = [], []
        for offset in shifts:
            value = origin+step*(anchor+offset)
            assert 3*limit//4 < value < 7*limit//8 and value % 24 == 7
            if value not in labels:
                labels[value] = all(value % p for p in trial)
                assert labels[value] == bool(fmpz(value).is_prime())
            flags.append(labels[value])
            word = value//(2*scale)
            dot = sum((word >> i) & (word >> (2*half-1-i)) & 1 for i in range(half))
            signs.append((-1)**dot)
        transform = fast_transform(signs)
        assert transform == [sum(x*y for x, y in zip(row, signs)) for row in rows]
        squared = [x*x for x in transform]
        assert sum(squared) == 256
        order = sorted(tags, key=lambda i: (-squared[i], i))
        top = sum(flags[j] for j in order[:6])
        count = sum(flags)
        mass = sum(w for w, prime in zip(squared, flags) if prime)
        stats["crossing ties"] += squared[order[5]] == squared[order[6]]
        stats["prime occurrences"] += count
        stats["selected primes"] += top
        stats["top hits"] += top > 0
        stats["uniform hits"] += 1-F(comb(16-count, 6), comb(16, 6))
        stats["sampler hits"] += 1-F(256-mass, 256)**6
    print("k, starts, distinct, repeated, ties, primes, selected", k, 1 << n,
          len(labels), (16 << n)-len(labels), stats["crossing ties"], stats["prime occurrences"],
          stats["selected primes"])
    print("hit probability, top, uniform, squared weights",
          *(float(stats[key]/(1 << n)) for key in ("top hits", "uniform hits", "sampler hits")))
    print("recall, enrichment over uniform", float(F(stats["selected primes"], stats["prime occurrences"])),
          float(F(stats["selected primes"]*16, 6*stats["prime occurrences"])))


if __name__ == "__main__":
    centered()
    gap_controls()
    fair_controls()
    grid(12)
    grid(14)
