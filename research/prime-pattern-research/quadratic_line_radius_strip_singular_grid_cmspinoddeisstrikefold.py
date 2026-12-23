"""Ideal-square filters for the centered reflected product and their tensor rank."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import (
    K, TINY, crossing, factors, miss_upper, multipliers,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeispacket import (
    DAYS, FIELD_BITS, SMALL_PRIMES, TARGET, inputs,
)

TOY = (5, 7, 17, 23)


def places(p):
    if p % 8 in (1, 7):
        r = next(t for t in range(p) if (t*t-2) % p == 0)
        return (r, p-r)
    return (None,)


LABELS = [(p, root) for p in TOY for root in places(p)]


def norm(point):
    a, b, c, d = point
    y = (a*a+b*b+3*(c*c+d*d))//2
    x = (b*b+2*a*b-a*a-3*(d*d+2*c*d-c*c))//2
    return x, y, 2*y*y-x*x


def supports(x, y):
    mask = 0
    for i, (p, root) in enumerate(LABELS):
        if root is None:
            divides = not x % p and not y % p
        else:
            divides = not (x+root*y) % p
        if divides:
            mask |= 1 << i
    return mask


def terms(support):
    mask = support
    yield mask
    while mask:
        mask = (mask-1) & support
        yield mask


def ideal_exponents(x, y, n):
    values = {}
    common = gcd(x, y)
    for p, exponent in factors(n):
        if p % 8 not in (1, 7):
            assert not exponent % 2
            values[p, None] = exponent//2
            continue
        smaller = 0
        while common % p == 0:
            common //= p
            smaller += 1
        if p not in TOY:
            values[p, 0] = smaller
            values[p, 1] = exponent-smaller
            continue
        for root in places(p):
            larger = (x//p**smaller+root*(y//p**smaller)) % p == 0
            values[p, root] = exponent-smaller if larger else smaller
    return values


def toy(k, d):
    t = 1 << k
    limit = isqrt(2*t)
    pairs = [(a, b) for a in range(1, limit+1, 2) for b in range(-limit, limit+1)
             if not b % 2 and a*a+b*b < 2*t]
    observed = {}
    asymmetric = Counter()
    stats = Counter()
    for a, b in pairs:
        left = supports(a+b, b)
        for c, e in pairs:
            if 3*(c*c+e*e) >= 2*t:
                continue
            x, y, n = norm((a, b, c, e))
            if not (t//4 <= y < t and y % 3 and x % 3 and abs(x) < y and t*t//8 <= n < t*t):
                continue
            if (n+1) % (2 << d) != 1 << d:
                continue
            stats["tuples"] += 1
            right = supports(c-e, c)
            masks = observed.setdefault((x, y), set())
            masks.symmetric_difference_update(terms(left & right))
            asymmetric[x, y] ^= int(not left)
    for y in range(t//4, t):
        if y % 2 or not y % 3:
            continue
        for x in range(1-4*(y//4+1), y, 4):
            n = 2*y*y-x*x
            if not (x % 3 and abs(x) < y and t*t//8 <= n < t*t and (n+1) % (2 << d) == 1 << d):
                continue
            exps = ideal_exponents(x, y, n)
            odd = [q for q, value in exps.items() if value % 2]
            assert odd
            odd_place = odd[0]
            raw = int(len(odd) == 1 and exps[odd_place] % 4 == 1)
            allowed = sum(1 << i for i, q in enumerate(LABELS) if exps.get(q, 0) >= 2)
            expected = set()
            for mask in terms(allowed):
                toggled = odd_place in LABELS and mask >> LABELS.index(odd_place) & 1
                if len(odd) == 1 and raw ^ toggled:
                    expected.add(mask)
            actual = observed.pop((x, y), set())
            assert actual == expected
            assert (0 in actual) == raw
            correction = (len(odd) == 1 and odd_place in LABELS
                          and all(q == odd_place or exps.get(q, 0) == 0 for q in LABELS))
            struck = raw*int(all(n % p for p in TOY))
            assert len(actual) % 2 == struck ^ correction, (x, y, n, exps, actual, struck, correction)
            stats["slots"] += 1
            stats["corrections"] += correction
            stats["new bits"] += correction and not raw
            stats["one-sided misses"] += asymmetric[x, y] != len(actual) % 2
    assert not observed
    print("Shell", k, d, dict(stats))
    return stats


def rank(rows):
    basis = {}
    for word in rows:
        while word:
            pivot = word.bit_length()-1
            if pivot not in basis:
                basis[pivot] = word
                break
            word ^= basis[pivot]
    return len(basis)


def directions(c):
    return (1-3*c*c, -1-9*c*c), (-1+3*c*c, -3*(1+c*c))


def local_ranks():
    for p in (7, 17, 23, 31, 41, 47, 73):
        (a, b), (c, d) = directions(3 if p == 7 else 1)
        roots = places(p)
        u = [(a+b+b*r) % p for r in roots]
        v = [(c-d+c*r) % p for r in roots]
        assert len(set(u)) == len(set(v)) == 2 and all(u+v)
        common, ordinary = [], []
        for i in range(p):
            first = [(1+i*t) % p for t in u]
            shared = rational = 0
            for j in range(p):
                second = [(1+j*t) % p for t in v]
                shared |= int(all(x or y for x, y in zip(first, second))) << j
                rational |= int(all((x*x+3*y*y) % p for x, y in zip(first, second))) << j
            common.append(shared)
            ordinary.append(rational)
        assert rank(common) == 3
        if p % 3 == 2:
            assert common == ordinary
        else:
            assert rank(ordinary) >= (p+3)//4-1
        print("Local ranks", p, rank(common), rank(ordinary))


def crt(a, m, b, n):
    return a+m*((b-a)*pow(m, -1, n) % n)


def rectangle(k, g, split):
    d = 2*k//3
    h = d//2+3
    primes = 5*prod(split)
    step = 1 << h
    offset = crt(3, 64*7, 1, primes//7)
    c = (1 << g)+(offset-(1 << g)) % (64*primes)
    base_norm = (1+18*c*c+9*c**4)//4
    assert base_norm % 16 == 15
    z = 1
    for bit in range(4, h+2):
        if (base_norm*z**4+1) >> bit & 1:
            z += 1 << (bit-2)
    initial = (z, 0, z*c, 0)
    center = 1 << (k//2-1)
    rounded = []
    for value, target, rem3, remp in zip(initial, (center, 0, center, 0),
                                         (1, 0, 1, 0), (1, 0, 0, -1)):
        candidate = value+4*step*((target-value)//(4*step))
        residue = crt(rem3, 3, remp, primes)
        delta = (residue-candidate)*pow(4*step, -1, 3*primes) % (3*primes)
        rounded.append(candidate+4*step*delta)
    residual = (1 << d)-1-norm(rounded)[2]
    assert not residual % (4*step)
    modulus = 1 << (d+1-h-2)
    correction = residual//(4*step)*pow(27*primes*z**3, -1, modulus) % modulus
    digits = []
    for _ in range(3):
        correction, digit = divmod(correction, c)
        digits.append(digit)
    u, v, w = digits
    adjust = (9*u+3*w, 27*u-3*w, 3*v+correction, -3*v+3*correction)
    point = [x+3*primes*step*y for x, y in zip(rounded, adjust)]
    left, right = directions(c)

    def variants(pair, direction, first):
        a, b = direction
        choices = [(0, 5, 0)]
        for index, p in enumerate(split):
            new = []
            for value, m, tag in choices:
                new.append((crt(value, m, 0, p), m*p, tag))
                for side, root in enumerate(places(p)):
                    slope = a+b+b*root if first else a-b+a*root
                    residue = -pow(3*step*slope, -1, p) % p
                    new.append((crt(value, m, residue, p), m*p, tag | (1 << (2*index+side))))
            choices = new
        return [(tuple(x+3*step*t*y for x, y in zip(pair, direction)), tag)
                for t, _, tag in choices]

    lhs = variants(point[:2], left, True)
    rhs = variants(point[2:], right, False)
    chosen = sum(1 << i for i, (p, _) in enumerate(LABELS) if primes % p == 0)
    matrix = []
    for (a, b), row in lhs:
        word = 0
        for j, ((v, w), col) in enumerate(rhs):
            x, y, n = norm((a, b, v, w))
            assert a > 0 and v > 0 and x % 4 == 1 and y % 2 == 0 and x*y % 3
            assert abs(x) < y and 1 << (2*k-3) <= n < 1 << (2*k)
            assert (n+1) % (2 << d) == 1 << d
            assert bool(supports(a+b, b) & supports(v-w, v) & chosen) == bool(row & col)
            word |= int(not row & col) << j
        matrix.append(word)
    assert rank(matrix) == len(matrix) == 3**len(split)
    print("Rectangle k, pairs, rank", k, len(lhs)*len(rhs), rank(matrix))


def radicals(limit):
    # Each weight is the sum of 1/norm^2 over all powers with this radical.
    terms_by_norm = {1: (1, 1, F(1))}
    for p in SMALL_PRIMES:
        if p <= 3 or p > limit:
            continue
        if p % 8 in (1, 7):
            options = ((p, 2, 2, F(2, p*p-1)), (p*p, 1, 0, F(1, (p*p-1)**2)))
        else:
            options = ((p*p, 1, 0, F(1, p**4-1)),)
        for size, (count, simple, weight) in list(terms_by_norm.items()):
            for value, copies, primitive, mass in options:
                if value*size <= limit:
                    terms_by_norm[value*size] = (count*copies, simple*primitive, weight*mass)
    return terms_by_norm


def prices():
    split = [p for p in SMALL_PRIMES if p % 8 in (1, 7)]
    ordinary = prod(3 if p % 3 == 2 else (p+3)//4-1 for p in split)
    print("Split, relative inert, universal log2 ranks at least",
          len(split), sum(p % 3 == 2 for p in split),
          (3**len(split)).bit_length()-1, ordinary.bit_length()-1)
    data, hit, _ = inputs(True, 19, 5)
    probability = F(255, 256)*(1-F((1 << 25)-1, 1 << FIELD_BITS))*hit
    base = F(7*(1 << 24), 4)/((2*K-323)*F(693147180, 10**9))
    amount = 10**24
    grid = radicals(4096)
    total = simple = mass = 0
    first = None
    limits = {1, 7, 17, 31, 64, 128, 256, 512, 1024, 2048, 4096}
    for limit in range(1, 4097):
        if limit in grid:
            count, primitive, weight = grid[limit]
            total += count
            simple += primitive
            mass += int(weight*amount)
        tail = 1+multipliers()[1]-F(mass, amount)
        false = base*tail+F(32, 1 << 45)+32*TINY
        wrong = F(255, 256)*(false+data.error)
        floor = (1-wrong/probability)*(1-miss_upper(probability, 72))
        if first is None and floor >= TARGET:
            first = limit
            limits.add(first)
        if limit not in limits:
            continue
        plan = crossing(probability-wrong, wrong, TARGET)
        if plan is None:
            print("No crossing", limit, total, simple, float(false))
            continue
        draws, success = plan
        calls = draws+25
        cost = F(52*len(SMALL_PRIMES), 10**6)
        seconds = [int((days*86400-cost)/(calls*total)) for days in DAYS]
        print("Limit, products, simple, false, grids, calls, floor, seconds/product",
              limit, total, simple, float(false), draws, calls, float(success), seconds)
    assert first is not None
    print("First 72-grids cutoff", first)


def volumes():
    main = F(7, 108)*F(3141592654, 10**9)**2*F(881373588, 10**9)*(1 << 24)*(1+TINY)
    scale = 10**24
    ordinary = common = scale
    for p in SMALL_PRIMES[2:]:
        unit = F(p-1, p)**4 if p % 24 in (1, 7) else F(p*p-1, p*p)**2
        coprime = F(p*p-1, p*p)**2 if p % 8 in (1, 7) else F(p**4-1, p**4)
        ordinary = ceil(ordinary*unit)
        common = ceil(common*coprime)
    for label, weight in (("raw", scale), ("ordinary", ordinary), ("common", common)):
        print("Centered", label, "mass factor, mean", float(F(weight, scale)),
              float(main*weight/scale))
    grid = radicals(887)
    for limit in (7, 887):
        densities = [sum((count*scale+n**j-1)//n**j for n, (count, _, _) in grid.items()
                         if n <= limit) for j in (1, 2)]
        first, second = (F(x, scale) for x in densities)
        assert second < F(1064, 1000)
        print("Cut, one-factor density, pair density, mean",
              limit, float(first), float(second), float(main*second))


if __name__ == "__main__":
    totals = Counter()
    for k, d in ((2, 3), (5, 3), (7, 4), (8, 3), (9, 6)):
        totals.update(toy(k, d))
    assert totals["new bits"] and totals["one-sided misses"]
    local_ranks()
    rectangle(3072, 186, (7, 17))
    rectangle(6144, 380, (7, 17, 23))
    prices()
    volumes()
