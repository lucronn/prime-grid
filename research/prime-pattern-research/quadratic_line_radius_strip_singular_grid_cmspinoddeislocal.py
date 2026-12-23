"""Certified scalar prices for the centered dyadic norm law under Dirichlet GRH."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, gcd, isqrt


K = 166_490_646
W = 55_000_000
D_BITS = K - W
LEVEL = 51_900_000
SLICES = 256
SCALE = 1 << 64
TINY = F(1, 1 << 256)


def up(n, d):
    return (n + d - 1) // d


@lru_cache(None)
def multipliers():
    """Return the three rounded Euler products, including every tail."""
    top = 65_536
    live = bytearray([1]) * (top + 1)
    for p in range(2, isqrt(top) + 1):
        if live[p]:
            live[p*p::p] = bytes((top-p*p)//p + 1)
    inert = cofactor = pair_mean = SCALE
    for p in range(3, top, 2):
        if not live[p]:
            continue
        if p % 8 in (1, 7):
            cofactor = up(cofactor * p**4, (p*p-1)**2)
            pair_mean += up(pair_mean * (2*p-1), p*(p-1)**2)
        else:
            inert = up(inert * p*p, p*p-1)
            if p > 3:
                cofactor += up(cofactor, p**4-1)
    tail = F(top + 1, top)
    return (F(inert, SCALE)*tail, F(cofactor, SCALE)*tail**2 - 1,
            F(pair_mean, SCALE) / (1 - F(2, top-1)))


def scalar(s):
    """Prime lower, false upper and distance exception per draw."""
    assert 7 <= s <= 24
    main = F(7 * (1 << s), 4)
    first = main / (2*K * F(693147181, 10**9)) * (1 - TINY)
    false = main / ((2*K-323) * F(693147180, 10**9)) * multipliers()[1]
    assert 2*K-3*D_BITS + 24 + 6 < -256
    assert W - 2*160 - 100 > 256
    return first, false + F(1, 1 << 45), TINY


def late_upper(s):
    # A nontrivial b with no prime <= 65536 has this all-integer Euler tail.
    main = F(7 * (1 << s), 4) / ((2*K-323)*F(693147180, 10**9))
    return main * (F(65537, 65536)**2 - 1) + F(1, 1 << 45)


@lru_cache(None)
def pair_coefficient():
    # Smallest possible box after the 256 height slices and v modulo three.
    area = 2*W - 24 - 12
    omega = (1 << 19) + (2*W+2)//20
    mixed = 6 + F(2*LEVEL + 27*(24**2-1) + 26 + omega - area, 2)
    axis = 5 + 24*27 + W - area
    constant = 5 + 2*LEVEL + 23*27 - area
    assert max(mixed, axis, constant) < -70_000
    gamma = F(6232, 10_000) * F(6931, 10_000) / 2
    return 2 * (multipliers()[0] / (gamma*(LEVEL-40)))**2


def pair_upper(s, selected_count):
    """Upper for at most four step-three runs in a height slice, span < 2^45."""
    assert 7 <= s <= 24 and 0 <= selected_count < 1 << 45
    m = selected_count
    return pair_coefficient() * (multipliers()[2]*m*m + 78*m) + TINY


def slice_slots(s, j, slices=SLICES):
    """Count possible offset cells, including every start phase."""
    q = 1 << s
    den = 4*slices
    lo = (slices + 3*j)*q
    hi = lo + 3*q
    low_sq = max(0, 2*lo*lo - (den*q)**2)
    high_sq = min(hi*hi, 2*hi*hi - (den*q)**2//8)
    bins = (isqrt(high_sq - 1) + 1 + den-1)//den - isqrt(low_sq)//den
    return 2 * up(2*bins, 3)


@lru_cache(None)
def moments(s, slices=SLICES):
    first, false, distance = scalar(s)
    m = [slice_slots(s, j, slices) for j in range(slices)]
    second = sum(pair_upper(s, n) for n in m) / slices
    return first, second, false, distance


def miss_upper(chance, draws):
    """Upper bound (1−chance)^draws, rounding every multiplication up."""
    term = ceil(SCALE * (1 - chance))
    value = SCALE
    while draws:
        if draws % 2:
            value = up(value * term, SCALE)
        term = up(term * term, SCALE)
        draws //= 2
    return F(value, SCALE)


def schedule(first, second, false, distance, target=F(502, 1000)):
    good = first - second - false - distance
    bad = second/6 + false + distance
    return crossing(good, bad, target)


def crossing(good, bad, target):
    if good <= 0 or good <= target * (good + bad):
        return None
    assert good + bad <= 1

    def success(count):
        return good / (good + bad) * (1 - miss_upper(good + bad, count))

    left, right = 0, 1
    while success(right) < target:
        left, right = right, right*2
    while right-left > 1:
        middle = (left + right)//2
        if success(middle) < target:
            left = middle
        else:
            right = middle
    # List penalties are valid up to the target, including the penultimate value.
    assert success(right-1) + F(2*right, SCALE) < target
    return right, success(right) - F(2, 1000)


@lru_cache(None)
def overflow_cost(capacity, r, target):
    def h(z):
        return F(z * (2*r+1-z), r * (r+1))

    def cost(z):
        return target + (1-target)*h(z)

    if cost(capacity + 1) > 0:
        return None
    penalty = max(cost(z) / (capacity + 1 - z) for z in range(capacity + 1))
    for z in range(capacity + 3):
        for f in range(capacity + 2):
            lower = cost(z) - penalty*f
            if z + f > capacity:
                assert lower <= 0
            elif z:
                assert lower <= 1
            else:
                assert lower <= target
    return penalty


def list_schedule(first, second, false, late, distance, capacity, target=F(502, 1000)):
    """Stop at the first decoded list with a survivor of the late screen."""
    choices = []
    for r in range(1, capacity//2+1):
        penalty = overflow_cost(capacity, r, target)
        if penalty is None:
            continue
        p = (2*r*first - second) / (r*(r+1))
        loss = penalty*false + late + distance
        result = crossing(p-loss, loss, target)
        if result:
            draws, floor = result
            choices.append((draws, -floor, r))
    if not choices:
        return None
    draws, negative, r = min(choices)
    return draws, -negative, r


def lists():
    for capacity in (3, 4, 6, 8, 10, 12):
        rows = []
        for s in range(7, 25):
            a, b, f, d = moments(s, SLICES)
            result = list_schedule(a, b, f, late_upper(s), d, capacity)
            if result:
                draws, floor, r = result
                rows.append((draws, -floor, s, r))
        draws, negative, s, r = min(rows)
        print("List t, s, r, draws, floor, bits, seconds per vector and bit",
              capacity, s, r, draws, float(-negative), 26*capacity*draws,
              86400*180.70372/draws, 86400*180.70372/draws/(26*capacity))
        print("Moments and late", *map(float, moments(s, SLICES)), float(late_upper(s)))


def price(s, slices=SLICES):
    return schedule(*moments(s, slices))


def optimize(slices):
    prices = [(price(s, slices), s) for s in range(7, 25)]
    draws, s, floor = min((result[0], s, result[1]) for result, s in prices if result)
    print("Slices, s, draws, floor", slices, s, draws, float(floor))
    print("First, second, false, distance", *map(float, moments(s, slices)))
    print("Nearby draws", [(t, result[0] if result else None)
                           for result, t in prices if abs(t-s) <= 2])
    print("Seconds per draw", *(float(86400*days/draws)
                               for days in (F(18070372, 100000), F(20384772, 100000))))
    print("Random bits and readout bits", (2*K-D_BITS-s-2)*draws, (s+2)*draws)


def local_pairs():
    checks = 0
    for p in (5, 7, 11, 17, 23, 31):
        split = p % 8 in (1, 7)
        for h in range(p):
            for centers in ((0,), (1,), range(p)):
                hits = sum(bool((2*y*y-x*x) % p and (2*y*y-(x+h)**2) % p)
                           for y in centers for x in range(p))
                if len(centers) == p:
                    expected = (p-(1 if h == 0 else 2))**2 if split else p*p-2+(h == 0)
                elif centers[0] == 0:
                    expected = p-2+(h == 0)
                elif split:
                    expected = p-4+2*(h == 0)+((h*h-8) % p == 0)
                else:
                    expected = p
                assert hits == expected
                checks += 1
    print("Local pair counts", checks)


def factors(n):
    p = 2
    while p*p <= n:
        e = 0
        while n % p == 0:
            e += 1
            n //= p
        if e:
            yield p, e
        p += 1
    if n > 1:
        yield n, 1


def multiplicities(x, y, n):
    content = gcd(x, y)
    ideals = ordinary = cofactor = 1
    for p, e in factors(n):
        ordinary *= e+1
        if p % 8 in (1, 7):
            common = 0
            while content % p == 0:
                content //= p
                common += 1
            ideals *= (common+1)*(e-common+1)
            cofactor *= e//2+1
        else:
            assert e % 2 == 0
            ideals *= e//2+1
            if (e//2) % 2:
                cofactor = 0
    return ideals//2 % 2, ordinary//2 % 2, cofactor


def toy(widths):
    stats = Counter()
    for k, d, s in widths:
        t, modulus = 1 << k, 1 << d
        q, stride = 1 << s, 1 << (k-s)
        assert stride >= modulus
        counts = Counter()
        bounds = {}
        seen = Counter()
        primes = {n for n in range(t*t//8, t*t) if n % 3 == 1
                  and n % (2*modulus) == modulus-1
                  and all(n % p for p in range(2, isqrt(n)+1))}
        for y in range(t//4, t):
            if y % 2 or not y % 3:
                continue
            roots = [a for a in range(1, modulus, 4)
                     if (a*a-1-2*y*y+modulus) % (2*modulus) == 0]
            assert len(roots) == 1
            for origin in range(roots[0], stride, modulus):
                stats["starts"] += 1
                used = 0
                for i in range(-q, q):
                    x = origin + stride*i
                    n = 2*y*y-x*x
                    if not (abs(x) < y and t*t//8 <= n < t*t and x % 3):
                        continue
                    used += 1
                    assert n % (2*modulus) == modulus-1 and n % 3 == 1
                    marked, ordinary, bounds[n] = multiplicities(x, y, n)
                    if n in primes:
                        assert marked
                        seen[n] += 1
                    else:
                        counts[n] += marked
                        stats["false"] += marked
                    stats["ordinary disagreements"] += (marked != ordinary)
                j = (4*y-t)*SLICES//(3*t)
                assert used <= slice_slots(s, j)
                stats["positions"] += used
        assert set(seen) == primes and all(n == 1 for n in seen.values())
        assert all(counts[n] <= bounds[n] for n in counts)
        stats["primes"] += len(primes)
    print("Toy widths", widths, dict(stats))


if __name__ == "__main__":
    print("Inert, false cofactor and pair-average uppers", *map(float, multipliers()))
    local_pairs()
    toy(((7, 4, 2), (8, 4, 3)))
    toy(((9, 6, 2), (10, 6, 3)))
    optimize(1)
    optimize(SLICES)
    lists()
