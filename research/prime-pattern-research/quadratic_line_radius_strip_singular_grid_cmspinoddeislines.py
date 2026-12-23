"""Composition and conditional row counts for the forced odd part of a center."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt, prod
from random import Random

from smooth import row_rank
from structure import primes_through
from quadratic_line_radius_strip_singular_grid_cmspinoddeisdouble import direct, triple
from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeishecke import matrices, output
from quadratic_line_radius_strip_singular_grid_cmspinoddeislist import EDGE, TagField, sketch
from quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice import B, K, LIMIT, U


def sizes():
    primes = [p for p in primes_through(LIMIT) if p % 8 in (1, 7)]
    m = prod(primes)
    rows = prod(p-1 if p % 3 == 1 else p+1 for p in primes)
    full = prod(p+1 for p in primes)
    assert len(primes) == 3263
    print("Classes, bits of m, full, rows, fraction", Counter(p % 24 for p in primes),
          m.bit_length(), full.bit_length(), rows.bit_length(), rows/full)
    print("Parent shell log lower", K-1-m.bit_length())
    assert U-K//2-15_000_000-10-4*B-5_000_000 > 1_200_000
    inflation = 1+F(1, 1 << 256)
    filtered = 101_576_554*F(rows, full)**2*inflation
    assert filtered < 19_172_014
    assert 2*19_172_014*(1 << 46929) < rows
    assert 2*19_172_014*(1 << 46930) >= rows
    discount = F(101_576_553, 1 << 36)-F(19_172_014, 1 << 29)
    levels = [F(53494731, 10**8)+discount, F(56222477, 10**8)+discount]
    assert min(levels) > F(1, 2)
    print("Filtered hits, discounted quadratic and cubic floors", float(filtered), list(map(float, levels)))


def dot(row, v):
    return sum(a*b for a, b in zip(row, v))


def multiplied(left, right):
    return tuple(tuple(dot(row, col) for col in zip(*right)) for row in left)


def transfers():
    stats = Counter()
    primes = (7, 17, 23, 73)
    groups = [(p,) for p in primes]+list(combinations(primes, 2))+[(7, 17, 23)]
    for parts in groups:
        m = prod(parts)
        all_maps = [matrix for _, matrix in matrices(m)]
        assert len(set(all_maps)) == len(all_maps) == prod(p+1 for p in parts)
        rows = Counter(map(output, all_maps))
        expected = prod(p-1 if p % 3 == 1 else p+1 for p in parts)
        assert sum(n % 2 for n in rows.values()) == expected
        for row, count in rows.items():
            common = gcd(*row)
            assert count == 2**sum(common % p == 0 for p in parts)
            assert count % 2 == (common == 1)
        for order in (parts, parts[::-1]):
            prior = [((1, 0, 0), (0, 1, 0), (0, 0, 1))]
            for p in order:
                prior = [multiplied(a, b) for _, a in matrices(p) for b in prior]
            assert Counter(prior) == Counter(all_maps)
        stats["groups"] += 1
        stats["maps"] += len(all_maps)
        stats["odd rows"] += expected
        stats["distinct rows"] += len(rows)
    print("Direct and composed", dict(stats))


def addresses():
    seed = direct(16)
    for multipliers, parents in (((7, 17, 23, 73), (4, 8)), ((119, 161, 391), (4, 16))):
        stats = Counter()
        for m in multipliers:
            rows = Counter(output(mat) for _, mat in matrices(m))
            for parent in parents:
                y = m*parent
                raw = coefficients(factor(y//2-1), y)[0]
                target = Counter({4*j+1: count for j, count in raw.items()})
                actual = Counter()
                odd = Counter()
                for pair in seed[parent]:
                    v = triple(*pair)
                    for row, multiplicity in rows.items():
                        x = dot(row, v)
                        actual[x] += multiplicity
                        if gcd(*row) == 1:
                            odd[x] += 1
                assert target == actual
                assert all((actual[x]-odd[x]) % 2 == 0 for x in actual)
                stats["integer hits"] += target.total()
                stats["primitive row common label"] += sum(n for x, n in odd.items() if gcd(x, m) > 1)
                for depth in (4, 7, 9):
                    stride = 1 << depth
                    for beta in range(1, stride, 4):
                        def positions(counts):
                            return {(x-beta)//stride for x, v in counts.items()
                                    if v % 2 and x % stride == beta}
                        support = positions(target)
                        assert support == positions(odd)
                        stats["signed bins"] += 1
                        stats["empty"] += not support
                        stats["negative"] += sum(i < 0 for i in support)
        assert stats["primitive row common label"] and stats["negative"]
        print("Multipliers and actual signed bins", multipliers, dict(stats))


def local(p):
    # Independent ternary image labels for each nonzero x on y=0 modulo p.
    half = (p+1)//2
    grouped = defaultdict(list)
    for a, b in product(range(p), repeat=2):
        grouped[(a*a-a*b+b*b) % p].append((a, b))
    count = Counter()
    lines = set()
    for value, left in grouped.items():
        for (a, b), (c, d) in product(left, grouped[-value % p]):
            first = (a*c+b*d-(a*d+b*c)*half) % p
            second = (a*d-b*c)*half % p
            third = -value % p
            x = (2*third-first-3*second) % p
            if not x:
                continue
            unit = pow(x, -1, p)
            line = (first*unit % p, second*unit % p, third*unit % p)
            assert (first**2+3*second**2+third**2) % p == 0
            count[x, line] += 1
            lines.add(line)
    expected = p-1 if p % 3 == 1 else p+1
    assert len(lines) == expected and len(count) == (p-1)*expected
    assert set(count.values()) == {expected}
    print("Prime, nonspecial lines, per x per line, total", p, len(lines), expected, count.total())


def lifts():
    # At y=0, x=1 select one antecedent at each prime and prescribe both next digits.
    for p in (7, 17):
        def values(a, b, c, d):
            y = a*a-a*b+b*b+c*c-c*d+d*d
            x = c*c-c*d+d*d-a*a+a*b-b*b-a*c-b*d-a*d+2*b*c
            return y, x

        point = next(t for t in product(range(p), repeat=4)
                     if tuple(a % p for a in values(*t)) == (0, 1))
        counts = Counter()
        for delta in product(range(p), repeat=4):
            y, x = values(*(a+p*b for a, b in zip(point, delta)))
            counts[y % (p*p), x % (p*p)] += 1
        assert len(counts) == p*p and set(counts.values()) == {p*p}
        print("Prime, lift fibers, per fiber", p, len(counts), p*p)


def bit_rank():
    rng = Random(3263)
    field = TagField()
    words = []
    while len(words) < 192:
        i = rng.randrange(-EDGE, EDGE+1)
        if i % 3 == 2:
            continue
        parity, powers = sketch(field, [i])
        words.append(parity+sum(z << (1+26*j) for j, z in enumerate(powers)))
    assert row_rank(words) == 105
    print("Selected tags and weight rank", len(words), row_rank(words))


def local_triangle():
    stats = Counter()
    for m in (7, 17, 119):
        maps = [mat for _, mat in matrices(m) if gcd(*output(mat)) == 1]
        rows = [output(mat) for mat in maps]
        scale = 1 << 18
        y = m*64
        for j, mat in enumerate(maps):
            # M^-1 = diag(1,1/3,1) M^t diag(1,3,1) / m².
            for x in (1, 13, 1-3*scale):
                for t in range(1, 513, 4):
                    n = 2*y*y-x*x-6*t*t
                    s = 3
                    for k in range(2, 22):
                        if (s*s-n) % (1 << (k+2)):
                            s += 1 << k
                    assert (s*s-n) % (1 << 23) == 0
                    r = (s+x)//4
                    q = (2*r-x-t)//4
                    v = (q+t, 3*q, r)
                    w = [dot(c, v)*pow(m*m*z, -1, scale) % scale
                         for c, z in zip(zip(*mat), (1, 3, 1))]
                    assert (w[0]**2+3*w[1]**2+w[2]**2-32**2) % scale == 0
                    hits = [h for h, row in enumerate(rows) if (dot(row, w)-x) % scale == 0]
                    assert j in hits
                    if len(hits) == 1:
                        stats["private"] += 1
                        break
                    stats["retries"] += 1
                else:
                    raise AssertionError((m, j, x))
    print("Binary shell witnesses", dict(stats))


if __name__ == "__main__":
    sizes()
    transfers()
    addresses()
    for prime in (7, 17, 23, 73):
        local(prime)
    lifts()
    bit_rank()
    local_triangle()
