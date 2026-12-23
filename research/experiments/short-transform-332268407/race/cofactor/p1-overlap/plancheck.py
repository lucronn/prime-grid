"""Verify PRPLL's stage-two schedule for the interval (10,000, 160,000]."""

from hashlib import sha256
from importlib import import_module
import json
from math import gcd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from yield_model import first_hit, histories, lcm_to, require, sieve

# The pilot's two-queue pairing reference takes the prime list explicitly.
expected = import_module("p1-pilot.coverage").expected
B1, B2 = 10_000, 160_000


def historical(d, jobs, smooth, primes):
    """Replay the difference product modulo each predicted historical factor."""
    _, factors = histories()
    centers = {k for k, n in jobs}
    offsets = {n for k, n in jobs}
    hits = []
    for p in sorted(factors):
        for q in sorted(factors[p]):
            cofactor = (q - 1) // (2 * p)
            divisors = (r for r in primes if cofactor % r == 0)
            order = first_hit(p, q, divisors, smooth, B1)
            if order is None:
                continue
            x = pow(3, 2 * p * smooth, q)
            require(pow(x, order, q) == 1, "incorrect control order")
            giant = {k: pow(x, (k * d) ** 2, q) for k in centers}
            baby = {n: pow(x, n * n, q) for n in offsets}
            acc = 1
            for k, n in jobs:
                acc = acc * (giant[k] - baby[n]) % q
            require(acc == 0, "historical factor missed")
            hits.append(p)
    require(len(hits) == len(set(hits)) == 6, "missing historical controls")
    return hits


def coverage(d, m, items):
    require(type(d) is int and d >= 4 and d % 2 == 0 and
            type(m) is int and m >= d // 2, "invalid D or M")
    all_primes = sieve(B2)
    smooth = lcm_to(all_primes, B1)
    require(smooth % d == 0, "unsupported wheel")
    primes = [q for q in all_primes if q > B1]
    require(len(primes) == 13_454, "unexpected prime count")
    table = {n for n in range(1, m, 2) if gcd(n, d) == 1}
    first, last = (B1 + 1 + d // 2) // d, (B2 + d // 2) // d
    jobs = [(k, n) for k, n in items]
    target = set(primes)
    covered = set()
    for k, n in jobs:
        require(type(k) is int and type(n) is int and first <= k <= last and n in table,
                "item outside stage-two table")
        a = k * d
        endpoints = {a - n, a + n} & target
        require(endpoints and all((a * a - n * n) % q == 0 for q in endpoints),
                "useless difference")
        covered.update(endpoints)
    require(covered == target, "missing prime endpoint")
    reference, pairs = expected(d, m, primes)
    require(len(jobs) == len(reference) and set(jobs) == reference,
            "duplicate item or pairing differs from the stock default window")
    hits = historical(d, jobs, smooth, primes)
    return dict(d=d, m=m, table_size=len(table), primes=len(covered), differences=len(jobs),
                pairs=pairs, cross_pairs=sum(2 * n > d for k, n in jobs),
                controls=len(hits), historical_hits=hits,
                schedule_sha256=sha256(json.dumps(jobs, separators=(",", ":")).encode()).hexdigest())
