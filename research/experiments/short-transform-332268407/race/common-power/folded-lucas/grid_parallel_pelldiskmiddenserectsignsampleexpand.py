"""Count different cyclotomic orders at one base and bound companion scores."""

import argparse
import resource
from collections import defaultdict
from fractions import Fraction
from math import gcd, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

DEGREE = 9_676_800
CUTOFF = 2**44
FIRST = 21_577_181_216
BASES = 1024


def divisors(parts):
    """Return all divisors and their totients."""
    out = {1: 1}
    for p, e in parts:
        prev = list(out.items())
        for j in range(1, e + 1):
            power = p**j
            for d, phi in prev:
                out[d * power] = phi * (power - power // p)
    return out


def orders(parts):
    """Enumerate all m with phi(m) equal to the factored input degree."""
    degree = prod(p**e for p, e in parts)
    available = sorted(d + 1 for d in divisors(parts) if fmpz(d + 1).is_prime())
    result = {}

    def descend(index, remain, path):
        if remain == 1:
            result[prod(p**e for p, e in path)] = path
        for j in range(index, len(available)):
            p = available[j]
            if p > remain + 1:
                break
            cost = p - 1
            e = 1
            while remain % cost == 0:
                descend(j + 1, remain // cost, (*path, (p, e)))
                e += 1
                cost *= p

    descend(0, degree, ())
    return result


def filter_exceptional(data):
    """Exclude every m for which a prime dividing m could divide Phi_m."""
    return {
        m: parts
        for m, parts in data.items()
        if all((p - 1) % (m // p**e) != 0 for p, e in parts)
    }


def upper(mu, step, ratio, count):
    x = arb(ratio).log()
    assert mu < x
    bound = count * ((x - mu - x * (x / mu).log()) / step).exp()
    print("Mean, step, ratio, union", mu.str(8), step.str(8), ratio, bound.str(8))
    return bound


def size():
    end = FIRST + BASES - 1
    error = arb(FIRST) / (FIRST - 1) ** 2
    lo = (arb(FIRST).log() * DEGREE - error) / arb(10).log()
    hi = (arb(end).log() * DEGREE + error) / arb(10).log()
    assert 100_000_000 < lo < hi < 100_000_001
    assert arb(DEGREE) / end > 2 * error
    print("Decimal log interval", lo.str(18), hi.str(18))
    for digits in (lo, hi):
        rate = arb.const_euler().exp() * arb(CUTOFF).log() / (digits * arb(10).log())
        half = -arb(2).log() / (1 - rate).log()
        assert 2_938_200 < half < 2_938_201
        print("Hypothetical 50% crossing", half.str(12))


def large():
    assert sorted(orders(((2, 1), (3, 14)))) == [3**15, 2 * 3**15]
    data = orders(((2, 11), (3, 3), (5, 2), (7, 1)))
    clean = filter_exceptional(data)
    assert len(data) == 6311 and len(clean) == 6297
    assert min(clean) == 9_683_057 and max(clean) == 53_993_940
    print(
        "All orders, selected orders, candidates",
        len(data),
        len(clean),
        len(clean) * BASES,
    )
    size()

    # Evaluate every sum of DEGREE/lcm(m,j) by counting shared divisors.
    # Round each DEGREE/j upwards, then subtract the exact self term.
    scale = 2**48
    sums = defaultdict(int)
    visits = 0
    for j, path in clean.items():
        phi = divisors(path)
        assert phi[j] == DEGREE
        visits += len(phi)
        weight = (scale * DEGREE + j - 1) // j
        for h in phi:
            sums[h] += weight
    report = {}
    for m, path in clean.items():
        total = sum(phi * sums[h] for h, phi in divisors(path).items())
        report[m] = Fraction(total - DEGREE * scale, m * scale)
    best = max(report, key=report.get)
    assert best == 17_193_715 and visits == 551_192
    # Independent lower bound at the maximizer, via direct pairwise gcd.
    lower = Fraction(
        sum((scale * DEGREE * gcd(best, j)) // j for j in clean if j != best),
        best * scale,
    )
    assert lower <= report[best] < Fraction(902, 1000)
    assert all(v < lower for m, v in report.items() if m != best)
    print("Largest overlap, order, visits per pass", float(report[best]), best, visits)
    step = arb(DEGREE) / (CUTOFF - DEGREE)
    assert upper(2 * step * arb(".902"), step, "1.000015", len(clean) * BASES) < arb(
        "5.09e-15"
    )


def general():
    # All orders giving at most 103 million digits for an integer base >= 2.
    d = 343_000_000
    assert d * arb(2).log() - 2 > 103_000_000 * arb(10).log()
    primes = [p for p in range(2, 32) if fmpz(p).is_prime()]
    assert prod(p - 1 for p in primes[:10]) > d
    assert prod(primes[:9]) < 7 * prod(p - 1 for p in primes[:9])

    # Bound the fifth power of (phi(m)/m) sum_{h|m} phi(h)/h.
    assert Fraction(8, 7) ** 5 < 2
    power = Fraction(7 * d)
    for p in primes:
        t = Fraction(p - 1, p)
        power *= max(
            [Fraction(1)] + [(t * (1 + a * t)) ** 5 / p**a for a in range(1, 7)]
        )
    assert power < 112**5
    step = arb(d) / (CUTOFF - d)
    mu = 2 * step * (1 + arb(7).log()) * 112
    assert upper(mu, step, "1.02", 2**64) < arb("3.70e-17")


def reduced(order, lo, *, lowest=False):
    degree = 24
    clean = filter_exceptional(orders(((2, 3), (3, 1))))
    assert sorted(clean) == [35, 45, 56, 70, 72, 84, 90]
    poly = {m: fmpz_poly.cyclotomic(m) for m in clean}
    primes = [p for p in range(order + 1, 1025, order) if fmpz(p).is_prime()]
    stride = prod(primes)
    weights = []
    for p in primes:
        peers = [m for m in clean if m != order and (p - 1) % m == 0]
        if not peers:
            continue
        strikes = [any(poly[m](b) % p == 0 for m in peers) for b in range(p)]
        assert sum(strikes) == len(peers) * degree
        # Both posterior multipliers share a positive denominator at p.
        weights.append(
            (p, [p - 1 - degree * (len(peers) + int(not hit)) for hit in strikes])
        )
    ranking = sorted(
        (prod(w[b % p] for p, w in weights), b)
        for b in range(lo, lo + 8192)
        if gcd(b, stride) == 1
    )
    if not lowest:
        ranking.reverse()
    records = []
    for _, b in ranking:
        n = poly[order](b)
        live = gcd(int(n), stride) == 1
        prime = live and bool(n.is_prime())
        records.append((live, prime))
    survivors = [r for r in records if r[0]]
    matched = sum(r[1] for r in survivors)
    print(
        "Order, start, eligible, screened, primes",
        order,
        lo,
        len(records),
        len(survivors),
        matched,
    )
    counts = [len(records), len(survivors), matched]
    for group in (records, survivors):
        size = len(group) // 4
        hits = sum(r[1] for r in group[:size])
        counts.append(hits)
        print(
            "Selected quarter size, primes, expectation",
            size,
            hits,
            matched * size / len(group),
        )
    return counts


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (7, 8))
    started = process_time()
    ctx.prec = 160
    parser = argparse.ArgumentParser()
    parser.add_argument("--panel", choices=("initial", "fresh", "reverse"))
    panel = parser.parse_args().panel
    if panel == "initial":
        assert reduced(35, 1024) == [7940, 3442, 242, 103, 51]
        assert reduced(56, 1024) == [8008, 4461, 270, 66, 63]
    elif panel == "fresh":
        assert reduced(35, 9216) == [7939, 3419, 200, 78, 48]
        assert reduced(56, 9216) == [8005, 4473, 248, 54, 45]
    elif panel == "reverse":
        assert reduced(35, 17408, lowest=True) == [7939, 3437, 185, 32, 48]
        assert reduced(56, 17408, lowest=True) == [8005, 4453, 254, 61, 63]
    else:
        large()
        general()
    print("CPU seconds", process_time() - started)
