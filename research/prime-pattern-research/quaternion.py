"""Small Eisenstein norm shells and a clipped trace-one selector."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import comb, gcd, isqrt, prod
from random import Random

from binary_rank import central_95, timed
from dyadic import prove
from dyadic_check import replay
from overlap_check import factor
from structure import primes_through


def eisenstein(limit):
    """Index the two coordinates by their norm, including all signs."""
    radius = isqrt(4 * limit // 3)
    cells = defaultdict(list)
    for a in range(-radius, radius + 1):
        for b in range(-radius, radius + 1):
            norm = a*a + a*b + b*b
            if norm <= limit:
                cells[norm].append((a, b))
    return cells


def shell(q, cells):
    ordinary, optimal = Counter(), Counter()
    for norm in range(q + 1):
        for a, b in cells[norm]:
            trace = 2*a + b
            if trace <= 0 or trace % 2 == 0:
                continue
            for c, d in cells[q - norm]:
                ordinary[trace] += 1
                optimal[trace] += gcd(b, c, d) == 1
    return ordinary, optimal


def rotate(t, b):
    """Take the other odd trace after multiplication by a non-real unit."""
    sign = 1 if (b + t) % 4 == 2 else -1
    return abs(t - sign * 3*b) // 2, abs(b + sign * t) // 2


def triples(q):
    ordinary, optimal = Counter(), Counter()
    for b in range(1, isqrt(4*q // 3) + 1, 2):
        remainder = 4*q - 3*b*b
        for u in range(1, isqrt(remainder // 4) + 1):
            square = remainder - 4*u*u
            t = isqrt(square)
            if t*t != square:
                continue
            v, w = rotate(t, b)
            assert v*w and v % 2 and w % 2
            assert v != t and rotate(v, w) == (t, b)
            assert v*v + 3*w*w == remainder - 4*u*u + 3*b*b
            ordinary[t] += 1
            optimal[t] += gcd(b, u) == 1
    return ordinary, optimal


def check_selectors(q, t):
    limit = 1
    while 4*limit <= isqrt(4*q) + 1:
        limit *= 2
    for signed in (t, -t):
        index = (signed*signed - 1) // 8
        weight = (-1)**(limit - 1) if index == 0 else comb(index - 1, limit - 1)
        assert weight % 2 == (abs(signed) == 1)
        previous, current = 1, signed
        for _ in range(1, 17):
            assert current % 2 == 1
            previous, current = current, signed*current - q*previous


def census():
    cells = eisenstein(1024)
    primes = primes_through(64)
    totals = Counter()
    for q in range(8, 1025, 12):
        full, primitive = shell(q, cells)
        reduced, optimal = triples(q)
        totals["shells"] += 1
        for t in range(1, isqrt(4*q - 1) + 1, 2):
            check_selectors(q, t)
            assert (full[t] > 0) == (t % 3 != 0)
            assert full[t] % 24 == 12 * (reduced[t] % 2)
            assert primitive[t] % 24 == 12 * (optimal[t] % 2)
            totals["odd traces"] += 1
            if t % 3:
                factors = factor(4*q - t*t, primes)
                tau = prod(e + 1 for _, e in factors)
                assert reduced[t] % 2 == (tau // 2) % 2
                assert optimal[t] % 2 == (len(factors) == 1)
                totals["admissible"] += 1
                totals["nonzero optimal"] += primitive[t] > 0
        assert reduced.total() % 2 == 0
        totals["positive odd elements"] += full.total()
        totals["triples"] += reduced.total()
        totals["odd optimal sums"] += optimal.total() % 2
        totals["ordinary trace-one hits"] += reduced[1] % 2
        if q == 56:
            assert (reduced.total(), optimal.total()) == (4, 3)
    print("shell checks", dict(totals))


def residue_roots():
    roots = defaultdict(list)
    for u in range(1, 128, 2):
        roots[u*u % 128].append(u)
    return roots


def aggregate(q, roots):
    """t² = 1 mod 512 selects t = ±1 mod 256 for odd t."""
    parity = 0
    for b in range(1, isqrt(4*q // 3) + 1, 2):
        remainder = 4*q - 3*b*b
        upper = isqrt(remainder // 4)
        for start in roots[(remainder // 4) % 128]:
            for u in range(start, upper + 1, 128):
                square = remainder - 4*u*u
                t = isqrt(square)
                if t*t == square and gcd(b, u) == 1:
                    parity ^= 1
    return parity


def trace_one(q):
    parity = 0
    for b in range(1, isqrt((4*q - 1) // 3) + 1, 2):
        square = (4*q - 1 - 3*b*b) // 4
        u = isqrt(square)
        if u and u*u == square and gcd(b, u) == 1:
            parity ^= 1
    return parity


def alias_check(q, primes):
    """Audit the aggregate after selection using the factorization at each trace."""
    hits = []
    for start in (1, 255):
        for t in range(start, isqrt(4*q - 1) + 1, 256):
            if t % 3 and len(factor(4*q - t*t, primes)) == 1:
                hits.append(t)
    return hits


def statistics(blocks):
    null = Counter({0: 1})
    for size, primes, quota, _ in blocks:
        counts = Counter()
        for hits in range(min(primes, quota) + 1):
            ways = comb(primes, hits)*comb(size - primes, quota - hits)
            for score, count in null.items():
                counts[score + hits] += count*ways
        assert counts.total() == null.total()*comb(size, quota)
        null = counts
    observed = sum(h for _, _, _, h in blocks)
    tail = Fraction(sum(v for k, v in null.items() if k >= observed), null.total())
    expected = sum(Fraction(k*v, null.total()) for k, v in null.items())
    rng = Random(8198)
    lifts = []
    for _ in range(4999):
        draw = rng.choices(blocks, k=len(blocks))
        mean = sum(p*k/m for m, p, k, _ in draw if m)
        if mean:
            lifts.append(sum(h for _, _, _, h in draw) / mean)
    print("expected, lift, exact tail, block interval, undefined",
          float(expected), float(observed / expected), str(tail), float(tail),
          central_95(lifts), 4999 - len(lifts))


def compare():
    limits = primes_through(isqrt(541 << 19))
    times, tests, hits = Counter(), Counter(), Counter()
    blocks, missed = [], []
    with timed(times, "common"):
        base = primes_through(64)
    with timed(times, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
    with timed(times, "aggregate"):
        roots = residue_roots()
    with timed(times, "shuffle"):
        rng = Random(8197)
    for n in range(11, 20, 2):
        with timed(times, "common"):
            first = 67 + 48*(19 - n)
            pool = [k for k in range(first, first + 96, 6)
                    if all(((k << n) - 1) % p for p in base)]
        with timed(times, "aggregate"):
            selected = [k for k in pool if aggregate(k << (n - 2), roots)]
        with timed(times, "trace one"):
            exact = [k for k in pool if trace_one(k << (n - 2))]
        with timed(times, "shuffle"):
            shuffled = pool.copy()
            rng.shuffle(shuffled)
        with timed(times, "TF997"):
            deeper = [k for k in shuffled if all(((k << n) - 1) % p for p in extra)]
        quota = len(selected)
        labels = {}
        for name, picks in (("uniform", pool), ("random", shuffled[:quota]),
                            ("TF997", deeper[:quota]), ("aggregate", selected),
                            ("trace one", exact)):
            with timed(times, name):
                positives = [k for k in picks if prove(n, k)]
                assert all(replay(n, k) for k in positives)
            labels[name] = set(positives)
            tests[name] += len(picks)
            hits[name] += len(positives)
        assert set(exact) == labels["uniform"]
        for k in pool:
            value = (k << n) - 1
            assert (factor(value, limits) == [(value, 1)]) == (k in exact)
            aliases = alias_check(k << (n - 2), limits)
            assert len(aliases) % 2 == (k in selected)
            if k in exact and k not in selected:
                missed.append((n, k, aliases))
        block = len(pool), len(exact), quota, len(labels["aggregate"])
        print("n, survivors, primes, quota, hits", n, block)
        blocks.append(block)
    for name in tests:
        seconds = times["common"] + times[name]
        if name in ("random", "TF997"):
            seconds += times["shuffle"]
        print(name, "tested, proved, seconds", tests[name], hits[name], seconds)
    print("misses, first example", len(missed), missed[:1])
    statistics(blocks)


if __name__ == "__main__":
    census()
    compare()
