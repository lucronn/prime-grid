"""Endpoint-key grouping and traffic for literal nonempty cofactor rows."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import gcd, isqrt, lcm, log, prod
from time import process_time_ns


def signed(n):
    return n % 13 - 6, n % 17 - 8


@cache
def powers(n):
    """A^0 through A^9 at a divisor of a passing label."""
    row = [int(n == 1)] + [0] * 9
    for a in range(1, isqrt(n) + 1):
        if n % a:
            continue
        for b in {a, n // a}:
            if b < n:
                for j, value in enumerate(powers(b)[:9]):
                    row[j + 1] += value
    return row


@cache
def logarithm(n):
    tail = sum((-1)**j * (2520 // (j + 1)) * v for j, v in enumerate(powers(n)))
    return int(n > 1), tail


def contribution(a, b, values):
    x, y = values(a)
    u, v = values(b)
    return x * v + (u * y if a != b else 0)


def reference(start, step, length, values):
    total = 0
    hits = []
    for i in range(length):
        n = start + step * i
        for a in range(1, isqrt(n) + 1):
            if n % a == 0:
                b = n // a
                total += (i + 1) * contribution(a, b, values)
                hits.append((a, b, i))
    return total, sorted(hits)


def grouped(start, step, length, values, modulus, counts):
    """One progression per smaller factor with a final step check if coarsened."""
    end = start + (length - 1) * step
    keys = set()
    total = 0
    hits = []
    for a in range(1, isqrt(end) + 1):
        if gcd(a, step) != 1:
            continue
        residue = (start * pow(a, -1, modulus)) % modulus
        low = ((start - 1) // a - residue) // modulus
        high = (end // a - residue) // modulus
        if a * a < start:
            assert (residue, low) not in keys
            keys.add((residue, low))
            counts["keys"] += 1
        first = max(low + 1, (a - 1 - residue) // modulus + 1)
        found = 0
        for q in range(first, high + 1):
            b = residue + q * modulus
            i, remainder = divmod(a * b - start, step)
            if remainder:
                counts["coarse extras"] += 1
                continue
            total += (i + 1) * contribution(a, b, values)
            hits.append((a, b, i))
            found += 1
            counts["lower boundary"] += i == 0 and a > 1
        counts["empty" if not found else "nonempty"] += 1
    return total, hits


def replay(panels, values):
    records = [Counter(), Counter()]
    checked = skipped = 0
    started = process_time_ns()
    for start, step, length in panels:
        if gcd(start, step) > 1:
            skipped += 1
            continue
        checked += 1
        target = reference(start, step, length, values)
        if values is logarithm:
            flags = 0
            for i in range(length):
                n = start + i * step
                if all(n % a for a in range(2, isqrt(n) + 1)):
                    flags += i + 1
            assert target[0] == 2520 * flags
        for k, d in enumerate((step, step // 2)):
            assert grouped(start, step, length, values, d, records[k]) == target
    assert records[0]["lower boundary"] and records[1]["coarse extras"]
    print(values.__name__, checked, skipped, "CPU ms", (process_time_ns() - started) / 1e6)
    print("full / half", *map(dict, records))
    return checked, skipped


def endpoints():
    old = [(161 + 360 * j, 360 * s, l) for s in (1, 2, 3, 5, 7, 11)
           for l in (3, 4, 5) for j in range(61 - (l - 1) * s)]
    assert replay(old, logarithm) == (813, 24)
    new = product(range(101, 160, 2), range(2, 25, 2), range(2, 7))
    replay(new, signed)
    # A fixed lower-endpoint key can recur once the smaller-side condition is lost.
    assert 100 // 23 == 100 // 25 == 4 and 23 % 2 == 25 % 2 == 1


def harmonic(z, wheel):
    return sum((Q(1, d) for d in range(1, z + 1) if gcd(d, wheel) == 1), Q(0))


def moments():
    # All primes through 49 except 5 and 7, so a complete CRT cycle is tiny.
    wheel = prod((2, 3, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47))
    limit = 49
    counts = Counter()
    for w, length, offsets in product((1, 5, 7), (2, 3), ((0, 3, 6), (0, 5, 10), (0, 0, 7))):
        step = wheel * w
        ds = [a for a in range(2, limit + 1) if gcd(a, step) == 1]
        period = lcm(*ds)
        levels = [o + i * w for o in offsets for i in range(length)]
        sample = [sum((1 + wheel * (v + x)) % a == 0 for x in levels for a in ds)
                  for v in range(period)]
        mean = len(levels) * (harmonic(limit, step) - 1)
        assert Q(sum(sample), period) == mean
        second = sum(Q(1, lcm(a, b)) for x, y, a, b in product(levels, levels, ds, ds)
                     if (x - y) % gcd(a, b) == 0)
        assert Q(sum(t * t for t in sample), period) == second
        counts["periods"] += 1
        counts["intercepts"] += period
        variance = second - mean**2
        one = sum(Q(1, lcm(a, b)) - Q(1, a * b) for a, b in product(ds, ds))
        counts["independence failures"] += variance != len(levels) * one
        if len(set(levels)) < len(levels):
            counts["overlaps"] += 1
            continue
        within = sum(harmonic(limit // d, step)**2 / d for d in ds)
        cross = Q(0)
        for x, y in product(offsets, offsets):
            if x == y:
                continue
            for h in range(1 - length, length):
                gap = x - y + h * w
                cross += sum(Q(1, d) for d in ds if gap % d == 0)
        assert variance <= len(levels) * within + length * harmonic(limit, step)**2 * cross
        counts["gap bounds"] += 1
    assert counts["overlaps"] and counts["independence failures"]
    for primes in ((2, 3), (2, 3, 5, 7), (2, 3, 7, 13)):
        density = prod(1 - 1 / p for p in primes)
        cost = 1 + density + sum(log(p) / (p - 1) for p in primes)
        for z in range(1, 51):
            error = float(harmonic(z, prod(primes))) - density * log(z)
            assert 0 <= error <= cost
            counts["harmonic"] += 1
    print("controls", dict(counts))


def price():
    r, length, wheel_cut, panels = 166096404, 2**19, 2**25, 3
    log_low, log_high = Q(".693"), Q(".694")
    bits = 20000000
    record = 2 * r - bits
    cap = 320 * 10**9 * 8 * 31557600
    assert cap == 80787456000000000000
    # The slope Fourier error is bounded in first absolute moment.
    epsilon = Q("1.402e-10")
    assert 23 * log_high + Q(1, wheel_cut) < 16
    tail = Q(r + 149, 48 * 2**48)
    rare = Q(1, wheel_cut) + 16 * (epsilon + Q(1, 2**100)) + tail
    assert rare < Q("5e-8")
    assert Q(r + 149, 25 * wheel_cut) < Q(1, 5)
    assert Q(5, 4) * (16 + (2 * length - 1) * tail) < 22
    log_y = 25 * log_high
    assert 2 + log_y * (1 + log_y) + Q(r + 129, wheel_cut) * log_high < 400
    assert 2 * (bits + 21) + 2 < r + 240 - 100000000
    low = Q(".032") * Q(".999") * bits * log_low
    high = Q(".033") * bits * log_high
    n = panels * length
    minimum = n * (low - 2)
    ratio = ((low + 400) / (low - 2))**2
    relative = ratio * ((high + 400) / 3 + 400 + 22 * (panels - 1) + 1) / n
    budget = cap / (minimum * record)
    short = relative / (relative + (1 - budget)**2)
    prime = n * Q(13404080092, 10**17) * Q("1.000001")
    exception = 1000 * rare + panels * (rare + Q(1, 2**100)) + 3 * (2 * length - 1) * Q(1, 2**62)
    total = short + prime + exception
    assert budget < 1 and total < Q(".410")
    extended = budget * Q("1.37")
    extended_total = relative / (relative + (1 - extended)**2) + prime + exception
    assert extended < 1 and extended_total < Q(1, 2)
    expected_upper = 11 * length * (Q(".033") * (r + 1) * log_high + 401)
    print("cofactor bits", record, "annual cap", cap)
    print("rare, minimum, relative variance, cap ratio, lower tail, early, exception, ceiling")
    print(*map(float, (rare, minimum, relative, budget, short, prime, exception, total)))
    print("1.37 years, all-row mean upper", float(extended_total), float(expected_upper))


if __name__ == "__main__":
    endpoints()
    moments()
    price()
