"""Primitive spin multiplicities against rotated words and small norm counts."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import gcd, isqrt, log, prod

from quadratic_line_radius_strip_singular_grid_cmdebris import COUNTS, OMISSION
from quadratic_line_radius_strip_singular_grid_cmspinjoin import (
    ideal_count, palindromes, raw_labels, signed, spin,
)


@cache
def factors(value):
    """Distinct odd prime factors of positive, odd pilot inputs by trial division."""
    assert value > 0 and value % 2
    primes = []
    trial = 3
    while trial*trial <= value:
        if value % trial == 0:
            primes.append(trial)
            while value % trial == 0:
                value //= trial
        trial += 2
    if value > 1:
        primes.append(value)
    return tuple(primes)


def divisors(value):
    for d in range(1, isqrt(value)+1, 2):
        if value % d == 0:
            yield d
            if d*d != value:
                yield value//d


def primitive_bit(left, delta, c):
    """Positive cross only. Repeated gcds peel the shared prime support."""
    common = gcd(delta, c)
    if left % common:
        return 0
    rest = delta//common
    while common > 1:
        shared = gcd(common, rest)
        if shared == 1:
            return 0
        common //= shared
        rest *= shared
    return 1


def check_triple(p, q, key, observed, stats, witnesses):
    t, s, z = key
    left, right = (4 << p)-t*t, (4 << q)-s*s
    delta = (4 << (p+q))-z*z
    m = t*s-2*z
    c = isqrt((left*right-m*m)//80)
    assert left*right == m*m+80*c*c and delta % 5
    common = gcd(delta, c)
    g = gcd(left, right, m, c)
    j = gcd(c, (t << (q+1))-z*s, (s << (p+1))-z*t)
    assert g == gcd(common, left) == gcd(common, right)
    assert j % g == delta % j == 0
    assert all(j % d == 0 and delta % (d*d) == 0 for d in observed)
    scale = 1 if c else 2
    assert sum(observed.values())*scale == ideal_count(g)
    stats["raw triples"] += 1
    stats["unrepresented"] += not observed
    stats["commuting"] += not c
    if observed[1] and sum(observed.values()) > observed[1]:
        stats["mixed lifts"] += 1
        witnesses.setdefault("mixed", (p, q, key, c, g, j, dict(observed)))

    for d in divisors(j):
        actual = sum(count for a, count in observed.items() if a % d == 0)
        predicted = 0
        if delta % (d*d) == 0:
            reduced = gcd(g, j//d, delta//(d*d))
            predicted = ideal_count(reduced)
        assert predicted == scale*actual, (p, q, key, d, actual, predicted)
        stats["content checks"] += 1
        stats["nontrivial content checks"] += d > 1

    endpoints = [r for r in factors(g) if delta//g % r]
    choices = prod(2 if r % 20 in (1, 3, 7, 9) else 0 for r in endpoints)
    assert scale*observed[1] == (choices if j == g else 0), (p, q, key, g, j)
    stats["omit J count errors"] += choices != scale*observed[1]
    if c:
        bit = primitive_bit(left, delta, c)
        assert bit == observed[1] % 2
        stats["ordinary bit errors"] += bit != sum(observed.values()) % 2
        stats["coprime bit errors"] += bit != (common == 1)
        if bit and delta % (common*common):
            stats["square requirement errors"] += 1
            witnesses.setdefault("square", (p, q, key, c, common, delta))
        stats["primitive odd triples"] += bit


def check(p, q, exhaustive, stats, witnesses):
    hist = defaultdict(Counter)
    labels = Counter()
    for (t, a, b), (word, _) in palindromes(p).items():
        for (s, x, y), (other, _) in palindromes(q).items():
            half = word[p//2:]+other[:q//2]
            long, u, v = spin(half, True)
            z = -long if q == 1 else long
            assert 4*z == 2*t*s-a*x-5*b*y
            content = gcd(u, v)
            assert content == gcd((t*x+s*a)//2, (t*y+s*b)//2, (a*y-b*x)//8)
            hist[t, s, z][content] += 1
            labels[abs(z)] += content == 1
            stats["words"] += 1
            stats["imprimitive words"] += content > 1

    if exhaustive:
        for t, left in raw_labels(p):
            for s, right in raw_labels(q):
                stats["raw pairs"] += 1
                for c in range(isqrt(left*right//80)+1):
                    stats["cross checks"] += 1
                    rem = left*right-80*c*c
                    root = isqrt(rem)
                    if root*root == rem:
                        key = (t, s, (t*s+signed(root))//2)
                        check_triple(p, q, key, hist.pop(key, Counter()), stats, witnesses)
        assert not hist
    else:
        for key, observed in hist.items():
            check_triple(p, q, key, observed, stats, witnesses)

    for z, delta in raw_labels(p+q):
        primes = factors(delta)
        split = all(r % 20 in (1, 3, 7, 9) for r in primes)
        expected = (1 << (len(primes)-1)) if split else 0
        assert labels[abs(z)] == expected
        nonsquare = delta % 5 in (2, 3)
        power = len(primes) == 1
        assert expected % 2 == (nonsquare and power)
        if nonsquare and power and primes[0] != delta:
            stats["proper power slots"] += 1
            witnesses.setdefault("power", (p, q, z, delta, primes[0]))
        stats["long label checks"] += 1
        stats["selected primes"] += nonsquare and power and primes[0] == delta


def price():
    h, width = 332981295, 1180672
    depth = (h-3)//2-width
    assert 3*(depth-1) > h
    lower = .95*3.6999/(h*log(2))
    upper = 3.7003/(99999999*log(10))
    floor = 0.
    for index in reversed(range(len(COUNTS))):
        count = COUNTS[index]
        pairs = 1.05*upper**2*(count**2+3*count/.0665848**2)*(1+3e-12)
        assert 0 <= floor <= .75
        floor += (1-floor)*(lower*count-pairs)-OMISSION[index]
        if index <= 2:
            print("Answers, floor after .002", 26-index, floor-.002)
            assert (floor-.002 > .5) == (index < 2)
    for linear in (0., .001):
        proof = 2*((h+7*width+13)*.0066899224+(h+19*width+38)*linear)
        days = proof*h/332192847/86400
        print("Proof pair and allowance", days, (365-75-.789130-1/86400-days)/25)


if __name__ == "__main__":
    pilot = tuple(product((2, 4, 6, 8), (1, 3, 5, 7)))
    fresh = ((8, 9), (10, 9), (10, 11), (12, 9), (12, 11), (12, 13),
             (14, 7), (14, 11))
    witnesses = {}
    for grid in (pilot, fresh):
        stats = Counter()
        for p, q in grid:
            check(p, q, grid is pilot, stats, witnesses)
        print("Length pairs", len(grid), dict(stats))
    print("Witnesses", witnesses)
    price()
