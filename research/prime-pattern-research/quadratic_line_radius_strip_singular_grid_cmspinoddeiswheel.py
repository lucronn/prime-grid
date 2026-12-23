"""Uniform admissible wheel pairs and centered search on a scaled grid."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, prod
from random import Random
from time import process_time

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_cmspinoddeisstop import (
    D_BITS, K, SLICES, TARGET, TINY, WIDTHS, crossing, multiplicities,
    pair_coefficient, phase_sums,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswindow import (
    Field, certified_rows, coefficients, compare_nodes, factor,
)
from structure import primes_through


def split(p):
    return p % 8 in (1, 7)


def local_count(p):
    return (p-1)**2 if split(p) else p*p-1


@lru_cache(None)
def local_root(p):
    root = int(fmpz(2).sqrtmod(p))
    assert root*root % p == 2
    return root


def residue_pair(primes, rank, flip=False):
    """Unrank the two local units (or one nonzero inert pair) and join by CRT."""
    x, y, modulus = 0, 0, 1
    for p in primes:
        rank, digit = divmod(rank, local_count(p))
        if split(p):
            u, v = divmod(digit, p-1)
            root = local_root(p)
            if flip:
                root = -root
            xp = (u+v+2)*pow(2, -1, p) % p
            yp = (u-v)*pow(2*root, -1, p) % p
        else:
            xp, yp = divmod(digit+1, p)
        inv = pow(modulus, -1, p)
        x += modulus*((xp-x)*inv % p)
        y += modulus*((yp-y)*inv % p)
        modulus *= p
    assert not rank and 0 <= x < modulus and 0 <= y < modulus
    return x, y


def unbiased_rank(word, size):
    limit = 1 << (size.bit_length()+128)
    assert 0 <= word < limit
    return word % size if word < limit-limit % size else None


def residue_control():
    for primes in ((5,), (7,), (5, 7), (7, 17)):
        m = prod(primes)
        size = prod(map(local_count, primes))
        expected = {(x, y) for x in range(m) for y in range(m) if gcd(2*y*y-x*x, m) == 1}
        assert len(expected) == size
        for flip in (False, True):
            assert {residue_pair(primes, j, flip) for j in range(size)} == expected
        last = (1 << (size.bit_length()+128))-1
        if (last+1) % size:
            assert unbiased_rank(last, size) is None
        assert unbiased_rank(size+1, size) == 1
        print("Wheel, unit pairs", m, size)


def starts(k, d, s, b, primes):
    m = prod(primes)
    top, modulus = m << k, 1 << d
    for rank in range(prod(map(local_count, primes))):
        x, y = residue_pair(primes, rank)
        for mod_six in (2, 4):
            first = top//4+(mod_six-top//4) % 6
            low = (y-first)*pow(6, -1, m) % m
            for j in range(1 << (k-b-3)):
                base = first+6*(low+m*j)
                root = next(a for a in range(1, modulus, 4)
                            if (2*base*base-a*a+1) % (2*modulus) == modulus)
                offset = (x-root)*pow(modulus, -1, m) % m
                for i in range(1 << (k-d-s)):
                    yield base, root+modulus*(offset+m*i)


def tiny(k, d, s, b, primes):
    m = prod(primes)
    top, modulus, q, bands = m << k, 1 << d, 1 << s, 1 << b
    step, stride = 3*top//(4*bands), top//q
    expected = {(y, x) for y in range(top//4, top//4+step, 2) if y % 3
                for x in range(1, stride, 4) if gcd(2*y*y-x*x, m) == 1
                and (2*y*y-x*x+1) % (2*modulus) == modulus}
    drawn = list(starts(k, d, s, b, primes))
    assert len(drawn) == len(expected) and set(drawn) == expected
    assert len(drawn) == prod(map(local_count, primes)) << (2*k-d-s-b-2)
    series = factor(top//2-1)
    rows = {y: coefficients(series, y)[0] for y in range(top//4, top, 2) if y % 3}
    stats = Counter()
    field = Field(8)
    prime_set = set(primes_through(top*top))
    seen = Counter()
    for base, start in drawn:
        cuts = certified_rows(top, stride, bands, base, start, 256)
        assert cuts is not None
        stats["grids"] += 1
        full, tags = set(), set()
        for j, row in enumerate(cuts):
            y = base+step*j
            for i in range(-2*q, 2*q):
                x = start+stride*i
                n = 2*y*y-x*x
                assert all(n % p for p in primes)
                assert (n+1) % (2*modulus) == modulus
                centered = abs(x) < y and top*top//8 <= n < top*top
                assert centered == any(lo <= i < hi for lo, hi in row)
                odd = rows[y][(x-1)//4] % 2
                if odd:
                    full.add((j, i))
                if not centered or x % 3 == 0:
                    continue
                assert odd == multiplicities(x, y, n)[0]
                stats["slots"] += 1
                if n in prime_set:
                    seen[n] += 1
                    assert odd
                elif odd:
                    stats["false"] += 1
                if odd:
                    tags.add(j+bands*(i % (2*q)))
        for a in (0, 1, 103):
            compare_nodes(cuts, full, tags, field, a, s, b, stats)
        if 7 in primes:
            stats["broken"] += (2*base**2-(start+stride//7)**2) % 7 == 0
    eligible = {n for n in prime_set if n >= top*top//8 and n % 3 == 1
                and (n+1) % (2*modulus) == modulus}
    assert seen == Counter({p: 1 for p in eligible})
    assert 7 not in primes or stats["broken"]
    print("Physical wheel, primes, checks", m, len(seen), dict(stats))


def fractions(primes):
    m = prod(primes)
    count = prod(map(local_count, primes))
    scale = 1 << 80
    lower = (scale*count)//(m*m)
    return F(lower, scale), F(lower+1, scale)


def moments(s, b, density, split_density):
    total, square = phase_sums(True, s, b)
    size = 1 << (s+b)
    first = (1-TINY)*7*size/(8*K*F(693147181, 10**9)*density[1])
    scale = F(65537, 65536)**2/split_density[0]**2
    pair = pair_coefficient()*scale*(square-total)/SLICES+TINY
    upper = F(7*size, 4)/((2*K-325)*F(693147180, 10**9)*density[0])
    false = upper*F(354, 10**8)+F(1, 1 << 96)
    r = 1+int(pair/first)
    hit = (2*r*first-pair)/(r*(r+1))
    return first, pair, false, r, hit


def prices():
    primes = [p for p in primes_through(65536) if p >= 5 and (split(p) or p <= 1024)]
    m = prod(primes)
    size = prod(map(local_count, primes))
    ell = m.bit_length()
    rank_bits = size.bit_length()+128
    assert ell < 60000 and 1 << (ell-1) < m < 1 << ell
    density = fractions(primes)
    split_density = fractions([p for p in primes if split(p)])
    assert density[0] > F(1, 8)
    print("Counts, ell, rank width, ratio, densities", len(primes), sum(map(split, primes)),
          ell, rank_bits, m/(1 << ell), float(density[0]), float(split_density[0]))
    rank = unbiased_rank(Random(35107).getrandbits(rank_bits), size)
    before = process_time()
    x, y = residue_pair(primes, rank)
    print("One CRT in seconds", process_time()-before)
    assert all((2*(y % p)**2-(x % p)**2) % p for p in primes)
    assert gcd(2*y*y-x*x, m) == 1
    counts = {(s, b): moments(s, b, density, split_density) for s, b in WIDTHS}
    for bits in (1, 2, 4, 8, 16, 50):
        rows = []
        for (s, b), (first, pair, false, r, hit) in counts.items():
            depth = s+b+1
            upper = 1-F(1, 1 << bits)
            lower = upper*(1-F((1 << depth)-1, 1 << 50))
            bad = upper*(false+F(1, 1 << 220))
            result = crossing(lower*hit-bad, bad, TARGET)
            if result:
                n, floor = result
                if n > 4096:
                    continue
                floor -= n*(F(1, 1 << 99)+F(1, 1 << 128))
                rows.append((n+depth, -floor, s, b, n, r))
        calls, negative, s, b, n, r = min(rows)
        coins = n*(2*(K-ell)-D_BITS-s-b-2+rank_bits+100)
        seconds = [int(days*86400/calls) for days in (F(18070372, 100000), F(20384772, 100000))]
        print("Bits, calls, floor, s,b, draws, r, returned bits, coins, seconds", bits,
              calls, float(-negative), s, b, n, r, n*bits+s+b+1, coins, seconds)
        if bits == 8:
            print("Leading moments", list(map(float, counts[s, b])))
            print("Other front runners", [(c, i, j, float(-v)) for c, v, i, j, _, _ in sorted(rows)[1:6]])
        assert -negative >= F(503, 1000)


if __name__ == "__main__":
    residue_control()
    for small in ((6, 3, 2, 1, (5,)), (6, 3, 2, 1, (7,)), (5, 3, 2, 1, (5, 7))):
        tiny(*small)
    prices()
