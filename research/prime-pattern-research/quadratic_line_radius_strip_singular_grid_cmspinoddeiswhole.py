"""Full signed-shell starts, certified moment prices and independent toy counts."""

from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import (
    D_BITS, K, LEVEL, SLICES, TINY, crossing, list_schedule, miss_upper, moments,
    multiplicities, multipliers, pair_upper, schedule, up,
)


CUTOFF = F(1, 1 << 128)
CAP = 1 << 37
TARGET = F(505, 1000)
PI_UP = F(3141592654, 10**9)


def thresholds():
    # C_j = cosh²(j log(1+sqrt(2))) starts 1, 2, 9, 50, ...
    previous, current = 1, 2
    values = [previous]
    while F(2, current) >= CUTOFF:
        values.append(current)
        previous, current = current, 6*current-previous-2
    return tuple(values)


HEIGHTS = thresholds()


def extrema(t):
    """Numbers of translates at a non-boundary normalized norm t."""
    assert CUTOFF <= t < 2
    a, b = t.numerator, t.denominator
    upper = bisect_right(HEIGHTS, 2*b//a) - 1
    if 8*a >= b:
        return upper, upper+1
    lower = bisect_right(HEIGHTS, b//(8*a)) - 1
    runs = upper - lower
    if runs % 2:
        return runs-1, runs+1
    if 64*a > 7*b:
        return runs, runs+1
    return runs-1, runs


@lru_cache(None)
def envelope():
    edges = {CUTOFF, F(7, 64), F(2)}
    for c in HEIGHTS:
        edges.update(t for t in (F(1, 8*c), F(2, c)) if t >= CUTOFF)
    ordered = sorted(edges)
    least = most = 0
    for left, right in zip(ordered, ordered[1:]):
        low, high = extrema((left+right)/2)
        assert 0 <= low <= high <= 4
        least += low*(right-left)
        most += high*(right-left)
    assert len(edges) < 128
    return least, most, len(edges)-1


def slice_slots(s, j):
    top = (1 << s)*(SLICES + 3*(j+1))
    bins = up(isqrt(2*top*top)+1, 4*SLICES)
    return 2*up(2*bins, 3)


@lru_cache(None)
def full(s):
    q = 1 << s
    least, most, _ = envelope()
    first = (1-TINY)*2*q*least / ((2*K+1)*F(693147181, 10**9))
    base = 2*q*most / ((2*K-448)*F(693147180, 10**9))
    false = base*multipliers()[1] + F(1, 1 << 40)
    late = base*(F(65537, 65536)**2-1) + F(1, 1 << 40)
    exceptions = F(1, 1 << 90)
    bounds = [pair_upper(s, slice_slots(s, j)) for j in range(SLICES)]
    return first, sum(bounds)/SLICES, false, late, exceptions


def mean_upper(s):
    return F(5, 36)*PI_UP**2*(1 << s)*(1+TINY)


def bitmap(s):
    first, second, false, late, exceptions = full(s)
    r = int(second/first) + 1
    hit = (2*r*first-second)/(r*(r+1))
    a_max = 2*(1 << s)*envelope()[1] / ((2*K-128)*F(693147180, 10**9)) + TINY
    marks = a_max + false + exceptions
    loss = late + exceptions + mean_upper(s)/CAP + marks/(1 << 17)

    def credit(m):
        return 1 - miss_upper(hit, m) - m*loss - F(2, 1000)

    left, right = 0, up(hit.denominator, hit.numerator)
    assert loss < hit*(miss_upper(hit, right) - F(2*right, 1 << 64))
    assert credit(right) >= F(1, 2)
    while right > left+1:
        middle = (left+right)//2
        if credit(middle) >= F(1, 2):
            right = middle
        else:
            left = middle
    assert credit(right-1) + F(2*right, 1 << 64) < F(1, 2)
    return right, s, credit(right), r, hit, right*mean_upper(s), right*marks


def priced_emitters():
    rows = [bitmap(s) for s in range(7, 25)]
    assert all(rows)
    for draws, s, floor, r, hit, emissions, marks in sorted(rows)[:5]:
        print("Bitmap draws, s, floor, r, hit, expected emissions and marks",
              draws, s, float(floor), r, float(hit), float(emissions), float(marks))
    draws, s, *_ = min(rows)
    seconds_tf = F(52, 10**6)*6542*(1 << 17)
    print("Late TF seconds, seconds per bitmap", float(seconds_tf),
          *((days*86400-float(seconds_tf))/draws for days in (180.70372, 203.84772)))
    a, b, false, _, exceptions = full(16)
    draws, floor = crossing(a-b-false-exceptions, false+exceptions, F(522, 1000))
    loss = 10*draws*mean_upper(16)/CAP
    assert floor-loss > F(1, 2)
    print("Repeated descent draws, calls, cap loss, floor", draws, draws+18, float(loss), float(floor-loss))


def plan(s, capacity):
    a, b, false, late, exceptions = full(s)
    if capacity == 1:
        # Recover a marked slot on every odd response, even in a multi-mark bin.
        bad = false + exceptions
        result = crossing(a-b-bad, bad, TARGET)
    elif capacity == 2:
        result = schedule(a, b, false, exceptions, TARGET)
    else:
        result = list_schedule(a, b, false, late, exceptions, capacity, TARGET)
    if result is None:
        return None
    draws, floor = result[:2]
    depth = s+2 if capacity == 1 else 0
    # Earlier draws can be skipped. The final descent reuses the last draw.
    emissions = mean_upper(s)*draws*(1+F(depth, 2))
    debit = emissions/CAP
    return draws, floor, depth, debit, result[2:]


def prices():
    print("Translate integrals and intervals", *(float(x) for x in envelope()))
    assert (2*K-128)*301029995 > 99_999_999*10**9
    assert 2*K-128 > LEVEL
    assert K-D_BITS-320-100 > 256 and 2*K-3*D_BITS+24+12 < -256
    assert 4*4*(1 << 24)*F(9, 1 << 80)/3 < F(1, 1 << 42)
    assert 16*(1 << 24)*CUTOFF < F(1, 1 << 96)
    for capacity in (1, 2, 3, 4, 6, 8, 10, 12):
        options = []
        for s in range(7, 25):
            candidate = plan(s, capacity)
            if candidate:
                draws, floor, depth, debit, r = candidate
                options.append((draws+depth, -floor, s, draws, debit, r))
        calls, negative, s, draws, debit, r = min(options)
        bits = 1 if capacity == 1 else s+3 if capacity == 2 else 26*capacity
        print("Mode, s, r, draws, calls, bits, pre-cap floor, cap debit",
              capacity, s, r, draws, calls, calls*bits, float(-negative), float(debit))
        print("Moments", *map(float, full(s)))
        print("Seconds/call", *(days*86400/calls for days in (180.70372, 203.84772)))
        old = moments(s)
        print("Masked same s", *map(float, old[:3]))


def coordinates(z):
    a, b, c, d = z
    first = a*a-a*b+b*b
    second = c*c-c*d+d*d
    y = first + second
    x = 2*a*c-a*d-b*c+2*b*d+second-first
    return x, y, 2*y*y-x*x


def gradient(z):
    a, b, c, d = z
    x, y, _ = coordinates(z)
    dy = (2*a-b, 2*b-a, 2*c-d, 2*d-c)
    dx = (dy[2]-dy[0], dy[3]-dy[1], dy[0]+dy[2], dy[1]+dy[3])
    return tuple(2*y*u-x*v for u, v in zip(dy, dx))


def trace_dual(z):
    """Coordinates of the product of the three other conjugates."""
    a, b, c, d = z
    x, y, _ = coordinates(z)
    # gamma * bar(gamma) = epsilon*(x+y*sqrt(2)).
    # Its sqrt(2) conjugate is (2*x+3*y) - (x+y)*epsilon.
    u, v = 2*x+3*y, -x-y
    return (u*(a-b)+v*(c-d), -u*b-v*d,
            v*(a-b)+(u+2*v)*(c-d), -v*b-(u+2*v)*d)


def local_checks():
    gram = ((2, -1, 2, -1), (-1, -1, -1, -1),
            (2, -1, 6, -3), (-1, -1, -3, -3))
    stats = Counter()
    for z in product(range(3), repeat=4):
        x, y, _ = coordinates(z)
        if y % 3:
            assert x % 3
            stats["odd part"] += 1
    assert stats["odd part"] == 72
    for modulus in (4, 8, 16):
        fibers = Counter()
        for z in product(range(modulus), repeat=4):
            x, y, norm = coordinates(z)
            if x % 4 != 1 or (norm+1) % (2*modulus):
                continue
            assert y % 2 == 0
            grad = gradient(z)
            dual = trace_dual(z)
            assert grad == tuple(sum(i*j for i, j in zip(row, dual)) for row in gram)
            assert coordinates(dual)[2] == norm**3
            assert any(i % 2 for i in grad)
            stats[modulus] += 1
            for t in range(1, modulus, 2):
                fibers[tuple(t*i % modulus for i in grad)] += 1
            for w in ((1, 0, -1, 1), (2, 1, -2, 3)):
                shifted = tuple(i+3*modulus*j for i, j in zip(z, w))
                linear = norm + 6*modulus*sum(i*j for i, j in zip(grad, w))
                assert (coordinates(shifted)[2]-linear) % (modulus*modulus) == 0
                stats["linearizations"] += 1
        assert stats[modulus] == 3*modulus**3//4
        assert max(fibers.values()) <= 32
        stats["peak fiber"] = max(stats["peak fiber"], max(fibers.values()))
    print("Local and dual checks", dict(stats))


def block_check():
    # B=16, P=4, R=2. One fixed class modulo three and incomplete lift periods.
    residuals = Counter()
    differences = tuple(product(range(2), repeat=4))
    for r in product(range(16), repeat=4):
        # The vector z fixes a residue modulo 48 above r with y=1 mod 3.
        z = tuple(i+16*((j-i) % 3) for i, j in zip(r, (1, 0, 0, 0)))
        x, y, n = coordinates(z)
        if x % 4 != 1 or (n+1) % 32:
            continue
        assert y % 3 == 1
        g = gradient(z)
        found = 0
        for t in differences:
            updated = tuple(i+48*j for i, j in zip(z, t))
            exact = (coordinates(updated)[2]-63) % 128 == 0
            address = (n-63)//32 + 3*sum(i*j for i, j in zip(g, t))
            assert exact == (address % 4 == 0)
            found += exact
        residuals[found-4] += 1
    assert sum(residuals.values()) == 3072 and len(residuals) > 1
    print("Incomplete lift residuals", sorted(residuals.items()))
    b_bits = D_BITS//2+1
    r_bits = 20_000_000
    assert b_bits+6+26+4*26-4*r_bits < -24_254_530
    assert b_bits+r_bits+18-K//2 < -7_499_980


def centered(p):
    for y in range(isqrt(p//2)+1, isqrt(p)+1):
        x = isqrt(2*y*y-p)
        if x*x == 2*y*y-p:
            return (x if x % 4 == 1 else -x), y
    raise AssertionError(p)


def translates(p, limit):
    x, y = centered(p)
    for sign in (1, -1):
        u, v = x, y
        while v < limit:
            if v >= limit//4:
                yield (u if u % 4 == 1 else -u), v
            u, v = 3*u+sign*4*v, 3*v+sign*2*u


def tuple_counts(limit):
    bound = isqrt(4*limit//3)
    pairs = [(a, b) for a, b in product(range(-bound, bound+1), repeat=2)
             if (a % 2 or b % 2) and a*a-a*b+b*b < limit]
    counts = Counter()
    for first in pairs:
        for second in pairs:
            x, y, _ = coordinates(first+second)
            if limit//4 <= y < limit and y % 3 and x % 4 == 1:
                counts[x, y] += 1
    return counts


def descend(weights, depth):
    """Read the parity of a single physical dyadic child at each step."""
    assert sum(weights.values()) % 2
    address = 0
    for j in range(depth):
        child = address | ((j % 2) << j)
        mask = (2 << j)-1
        odd = sum(count for i, count in weights.items() if i & mask == child) % 2
        address = child if odd else child ^ (1 << j)
    final = [i for i, count in weights.items() if count % 2 and i & mask == address]
    assert len(final) == 1
    return final[0]


def toy(widths):
    stats = Counter()
    for k, d, s in widths:
        t, modulus, q = 1 << k, 1 << d, 1 << s
        stride = t//q
        series = factor(t//2-1)
        direct = tuple_counts(t)
        images = defaultdict(set)
        bounds = {}
        totals = Counter()
        radius = isqrt(2*q*q)+1
        for y in range(t//4, t, 2):
            if y % 3 == 0:
                continue
            roots = [a for a in range(1, modulus, 4)
                     if (a*a-1-2*y*y+modulus) % (2*modulus) == 0]
            assert len(roots) == 1
            counts = coefficients(series, y)[0]
            for origin in range(roots[0], stride, modulus):
                weights = {}
                kept = 0
                stats["draws"] += 1
                for i in range(-radius, radius):
                    x = origin+stride*i
                    n = 2*y*y-x*x
                    if n <= 0:
                        continue
                    count = counts[(x-1)//4]
                    assert count*12 == direct[x, y]
                    assert 0 < i+2*q < 4*q
                    assert n % (2*modulus) == modulus-1
                    if not x % 3:
                        assert count == 0
                        stats["rejected"] += 1
                        continue
                    assert n % 3 == 1
                    kept += 1
                    stats["slots"] += 1
                    stats["integer hits"] += count
                    weights[i] = count
                    marked, _, bounds[n] = multiplicities(x, y, n)
                    assert marked == count % 2
                    if marked:
                        totals[n] += 1
                        images[n].add((x, y))
                    c = (n+1)//modulus
                    dist = min(c % modulus, -c % modulus)
                    if dist*(modulus-1) <= c-1:
                        assert dist <= 4*t*t//modulus**2
                        stats["distance exceptions"] += 1
                assert kept <= slice_slots(s, (4*y-t)*SLICES//(3*t))
                if sum(weights.values()) % 2:
                    assert weights[descend(weights, s+2)] % 2
                    stats["descents"] += 1
        c0 = next(v for v in range(modulus-1, 6*modulus, 2*modulus) if v % 3 == 1)
        primes = set()
        for p in range(c0, 2*t*t, 6*modulus):
            if any(p % h == 0 for h in range(2, isqrt(p)+1)):
                continue
            primes.add(p)
            actual = set(translates(p, t))
            assert images[p] == actual
            low, high = extrema(F(p, t*t))
            assert low <= len(actual) <= high
            stats["AP primes"] += 1
            stats["prime positions"] += len(actual)
            stats["extra prime positions"] += max(0, len(actual)-1)
        for n, total in totals.items():
            assert total <= 4*bounds[n]
            if n not in primes:
                stats["false marks"] += total
        assert len([y for y in range(t//4, t, 2) if y % 3])*stride//modulus == t*t//(4*q*modulus)
        print("Toy mean / q", k, sum(direct[x, y] for x, y in direct
              if (2*y*y-x*x+1) % (2*modulus) == modulus)/(12*t*t/(4*modulus)))
    print("Toy checks", widths, dict(stats))


if __name__ == "__main__":
    local_checks()
    block_check()
    toy(((5, 3, 2), (6, 4, 2)))
    toy(((7, 4, 3), (8, 5, 3)))
    prices()
    priced_emitters()
