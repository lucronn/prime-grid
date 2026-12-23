"""Gaussian interval counts using one octant and a postponed 2-adic test."""

from collections import Counter
from functools import cache
from math import gcd, isqrt
from time import process_time

from quadratic_line_radius_strip_annulus import (
    advance, ceil_div, determinant, disk_on_ray, dot, line_in_sector,
)
from quadratic_line_radius_strip_square_line import low_pairs
from structure import primes_through


def population(a, P):
    D = 3**a
    X = D**3//3
    W = 3**((a+1)//2)*P
    C = 1
    if P % 7 == 0:
        other = W*W//49
        C += other*pow(other, -1, 49)
    C += W*W*((5-C) % 8)
    step = 8*W*W
    first = C+step*ceil_div(X//2+1-C, step)
    assert first % D == 1 and first % 8 == 5 and first-step <= X//2
    return D, W, range(first, X, step)


def lattices(W, residue):
    for x, z in low_pairs(W, residue):
        x, y = x % W, 2*z % W
        g = gcd(x, W)
        h = W//g
        c, rem = divmod(residue-x*x-y*y, W)
        assert rem == 0
        c = c*pow(2, -1, W) % W
        v = c*pow(y, -1, g) % g
        inverse = pow(x//g, -1, h)
        u = (c-y*v)//g*inverse % h
        slope = -y*inverse % h
        base = x+W*u, y+W*v
        a, b = (W*h, 0), (W*slope, W*g)
        assert determinant(a, b) == W**3
        assert (dot(base, base)-residue) % (W*W) == 0
        yield base, a, b


def interval(D, W, labels, stats):
    if not labels:
        return 0
    minimum, maximum = labels[0], labels[-1]
    n = ceil_div(D+24*(len(labels)-1), W)
    stats["extra sectors"] += n > ceil_div(D, W)
    result = first_only = unrestricted = 0
    for lattice in lattices(W, minimum):
        stats["seeds"] += 1
        for i in range(n):
            stats["sectors"] += 1
            line = line_in_sector(lattice, n, i, minimum, maximum, stats)
            if line is None:
                continue
            origin, step = line
            stats["lines"] += 1
            unrestricted += (disk_on_ray(*line, n, i, maximum)
                             -disk_on_ray(*line, n, i, minimum-1))
            vector = 4*step[0], 4*step[1]
            roots = 0
            for r in range(4):
                base = advance(origin, step, r)
                if dot(base, base) % 8 != 5:
                    continue
                points = (disk_on_ray(base, vector, n, i, maximum)
                          -disk_on_ray(base, vector, n, i, minimum-1))
                assert points >= 0
                result += points
                if not roots:
                    first_only += points
                roots += 1
            assert roots <= 2
            stats["root classes"] += roots
    stats["wrong all classes"] += (result-unrestricted) % 2
    stats["wrong first class"] += (result-first_only) % 2
    stats["intervals"] += 1
    stats["points"] += result
    return result


def reference(labels, a, stats):
    primes = primes_through(isqrt(labels[-1]))

    @cache
    def count(value):
        left, ideals = value, 1
        for p in primes:
            if p*p > left:
                break
            if left % p:
                continue
            exponent = 0
            while left % p == 0:
                left //= p
                exponent += 1
            if p % 4 == 1:
                ideals *= exponent+1
            elif exponent % 2:
                ideals = 0
                break
        if left > 1:
            ideals *= 2 if left % 4 == 1 else 0
        assert ideals % 2 == 0
        stats["label checks"] += 1
        if a <= 7:
            direct = 0
            for x in range(1, isqrt(value)+1, 2):
                y = isqrt(value-x*x)
                if y*y+x*x == value:
                    direct += 1
                    stats["odd larger" if x > y else "even larger"] += 1
            assert direct == ideals//2
        return ideals//2
    return count


def check(a, P, totals):
    D, W, labels = population(a, P)
    if not labels:
        totals["empty populations"] += 1
        return
    stats = Counter()
    source = reference(labels, a, stats)
    queries = {(0, 1), (len(labels)-1, len(labels))}
    for width in (2, 5, 16):
        for left in (0, len(labels)//2):
            queries.add((left, min(len(labels), left+width)))
    if (a, P) == (7, 35):
        queries.add((0, len(labels)))
    elapsed = 0

    def query(lo, hi):
        nonlocal elapsed
        start = process_time()
        answer = interval(D, W, labels[lo:hi], stats)
        elapsed += process_time()-start
        assert answer == sum(source(v) for v in labels[lo:hi])
        return answer

    for lo, hi in sorted(queries):
        count = query(lo, hi)
        if (a, P) == (5, 1) and count % 2 and hi-lo > 1:
            while hi-lo > 1:
                mid = (lo+hi)//2
                left = query(lo, mid)
                right = query(mid, hi)
                assert left+right == count
                if left % 2:
                    hi, count = mid, left
                else:
                    lo, count = mid, right
                stats["child pairs"] += 1
            assert count % 2
    totals.update(stats)
    print("a, P, H, intervals, sectors, lines, CPU ms", a, P, len(labels),
          stats["intervals"], stats["sectors"], stats["lines"], round(elapsed*1000, 3))


if __name__ == "__main__":
    grand = Counter()
    for height in (5, 7, 9):
        for wheel in ((1, 7, 35) if height == 5 else (7, 35)):
            check(height, wheel, grand)
    print("Octant replay", dict(grand))
    for control in ("wrong all classes", "wrong first class", "extra sectors",
                    "child pairs", "even larger", "odd larger"):
        assert grand[control]
