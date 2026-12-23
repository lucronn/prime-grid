"""Check how many reduced primitive norm points can share a dyadic unit phase."""
from collections import defaultdict
from itertools import combinations
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_record_normscan import LAST, remaining_labels
from grid_record_pellstrip import generator, mul
from grid_translate_family import B, J, R


def units():
    """Check the signed phase classes and the even-coordinate permutation."""
    for k in range(2, 10):
        modulus = 1 << k
        x, y = 1, 0
        powers = set()
        for t in range(modulus//2):
            assert x % 4 == (1+y) % 4
            if t:
                assert y & -y == 2*(t & -t)
            powers.add((x, y))
            x, y = (3*x+4*y) % modulus, (2*x+3*y) % modulus
        assert (x, y) == (1, 0)
        assert {b for a, b in powers} == set(range(0, modulus, 2))
        both = powers | {(-a % modulus, -b % modulus) for a, b in powers}
        assert both == {(a, b) for a in range(1, modulus, 2) for b in range(0, modulus, 2)
                        if (a*a-2*b*b-1) % (2*modulus) == 0}


def reduce_point(x, y):
    if y < 0:
        x, y = -x, -y
    while abs(x) > y:
        x, y = mul((x, y), (3, -2 if x > 0 else 2))
    return (x if (x-1-y) % 4 == 0 else -x), y


def primitive_points(n, factors):
    """Enumerate the two orientations at each split prime in the small controls."""
    values = [(1, 1)]
    for q, e in factors:
        prime = generator(int(q))
        power = (1, 0)
        for _ in range(e):
            power = mul(power, prime)
        a, b = power
        values = [mul(v, (a, sign*b)) for v in values for sign in (-1, 1)]
    points = set()
    for value in values:
        x, y = reduce_point(*value)
        assert 0 < abs(x) < y and gcd(x, y) == 1 and 2*y*y-x*x == n
        assert x % 4 == (1+y) % 4
        points.add((x, y))
    assert len(points) == 1 << (len(factors)-1)
    return points


def direct(n):
    """Enumerate the reduced wedge without using the orientation construction."""
    for y in range(isqrt(n//2)+1, isqrt(n)+1):
        x = isqrt(2*y*y-n)
        if 2*y*y-x*x == n and gcd(x, y) == 1:
            yield x, y


def check_pair(first, second, r, b, loss):
    i, x, y = first
    j, u, v = second
    height = 1 << (r+b)
    modulus = height >> loss
    scale = 1 << loss
    z, w = 1+(i << r), 1+(j << r)
    assert (y*w-z*v) % modulus == 0
    assert (x*w-z*u) % modulus == 0
    p = 2*y*v-x*u
    det = x*v-y*u
    assert p*p-2*det*det == (2*height**2-z*z)*(2*height**2-w*w)
    m, rem = divmod(det, modulus)
    assert rem == 0
    d, rem = divmod(2*height**2-z*w-p, modulus**2)
    assert rem == 0 and abs(d) < 4*scale**2
    assert m*m == (scale**2*(z-w)**2 + d*z*w
                   + d*(d-4*scale**2)*modulus**2//2)
    return d


def control(r, b, loss):
    height = 1 << (r+b)
    modulus = height >> loss
    radius = isqrt(2 << (2*b))
    cutoff = max(2*radius, 8 << (2*loss))
    groups = defaultdict(list)
    known = set()
    labels = primes = survivors = extras = checked = 0
    for j in range(-radius, radius+1):
        z = 1+(j << r)
        if j % 2 == 0 or z % 3 == 0:
            continue
        n = 2*height**2-z*z
        factors = fmpz(n).factor()
        points = primitive_points(n, factors)
        prime = bool(fmpz(n).is_prime())
        assert (len(points) % 2 == 1) == prime
        if r+b <= 17:
            assert {(abs(x), y) for x, y in points} == set(direct(n))
        labels += 1
        primes += prime
        if min(q for q, _ in factors) <= cutoff:
            continue
        survivors += 1
        extras += len(points)-1
        original = reduce_point(z, height)
        assert original in points
        known.add((j, *original))
        for x, y in points:
            phase = y*pow(z, -1, modulus) % modulus
            groups[phase].append((j, x, y))
    exceptions = set()
    for group in groups.values():
        for first, second in combinations(group, 2):
            d = check_pair(first, second, r, b, loss)
            assert (d == 0) == (first in known and second in known)
            if d:
                assert d not in exceptions and admissible(d)
                exceptions.add(d)
            checked += 1
    print("r, b, lost bits, labels, primes, survivors, extra points, pairs, exceptions",
          r, b, loss, labels, primes, survivors, extras, checked, len(exceptions))


def admissible(d):
    if not d or (d > 0 and isqrt(d)**2 == d):
        return False
    while d % 4 == 0:
        d //= 4
    return d % 8 == 1


def bound(loss):
    diameter = 2 << loss
    return (diameter-1)*(diameter-2)//3


def production():
    assert 2*J < LAST
    assert 12 < B
    assert 12**130 * 2**166 > 29**130
    for loss in range(13):
        assert 8 << (2*loss) < LAST
        assert R >= 2*B+7*loss+11
        assert R+B-2*loss > 166_000_003
        if loss <= 7:
            limit = 4 << (2*loss)
            assert sum(admissible(d) for d in range(1-limit, limit)) == bound(loss)
        print("lost bits, maximum exceptional pairs", loss, bound(loss))
    # The boundaries of the unit translates of the wedge are (1+sqrt(2))^(2t+1).
    cuts = []
    x, y = 1, 1
    while not cuts or cuts[-1] < J:
        assert x*x-2*y*y == -1 and y.bit_length() < R
        cuts.append((x << B)//y)
        x, y = mul((x, y), (3, 2))
    print("absolute label cutoffs", cuts)
    # A smaller T still exceeds every boundary denominator. Test either side
    # of each cut by reducing the actual signed point, including the tails.
    test_height = 1 << (B+32)
    for edge in cuts:
        for size in range(edge-2, min(edge+2, J)+1):
            if size % 2 == 0:
                continue
            steps = sum(size > limit for limit in cuts)
            for sign in (-1, 1):
                z = 1 + (sign*size << 32)
                point = (z, test_height)
                for _ in range(steps):
                    point = mul(point, (3, -2*sign))
                assert point == reduce_point(z, test_height)
    edges = np.array(cuts[:-1], dtype=np.int64)
    totals = np.zeros(2*len(edges)+1, dtype=np.int64)
    for residue, labels in remaining_labels():
        negative = np.searchsorted(labels, -edges[::-1], side="left")
        positive = np.searchsorted(labels, edges, side="right")
        counts = np.diff(np.r_[0, negative, positive, len(labels)])
        print("label mod 12, phases in descending order", residue, counts.tolist())
        totals += counts
    assert totals.sum() == 13_075_787
    print("total by phase", totals.tolist())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    ctx.threads = 1
    start = process_time()
    units()
    for case in ((10, 4, 0), (12, 5, 1), (24, 6, 0), (32, 7, 1),
                 (37, 6, 2), (44, 6, 3), (51, 6, 4)):
        control(*case)
    # A genuine nonzero collision on an unscreened small grid.
    assert check_pair((-83, -15359, 418336), (45, -15359, 909856), 14, 6, 5) == 2273
    production()
    print("CPU seconds", round(process_time()-start, 3))
