"""Products of fixed quadratics and matched controls for zero_queries.md."""

from collections import Counter, defaultdict
from math import gcd, isqrt, prod

from binary_rank import timed
from character import jacobi
from inverse_block import certify, fibonacci_replay
from overlap_check import factor
from structure import primes_through
from torsion_controls import candidates
from word_sigma import C, SMALL


def roots(n, k):
    """Return a for the factors X²−a, on inputs coprime to the constants."""
    return (-1, -2, *(-ell*jacobi(ell, n) for ell in SMALL[:k]))


def matches(p, shifts):
    return all(pow(a, (p-1)//2, p) == p-1 for a in shifts)


def polynomial(x, shifts, n):
    square = x*x % n
    value = 1
    for a in shifts:
        value = value*(square-a) % n
    return value


def direct(n, shifts):
    result = 1
    for x in range(n):
        result = result*polynomial(x, shifts, n) % n
    return result


def paired(n, shifts, stats):
    for x in range(1, n//2+1):
        if gcd(polynomial(x, shifts, n), n) != 1:
            stats["probes"] += x
            return False
    stats["probes"] += n//2
    return True


def controls():
    stats = Counter()
    primes = primes_through(256)
    for k in (0, 1, 2, 4, 5, 6):
        for n in range(7, 512, 8):
            if gcd(n, prod(SMALL[:k])) > 1:
                continue
            shifts = roots(n, k)
            full = direct(n, shifts)
            expected = pow(prod(-4*a for a in shifts), n, n)
            parts = factor(n, primes)
            for p, e in parts:
                target = expected if matches(p, shifts) else 0
                assert (full-target) % (p**e) == 0
                stats["components"] += 1
            keep = paired(n, shifts, stats)
            assert keep == (gcd(full, n) == 1) == (full == expected)
            assert keep or parts != [(n, 1)]
            stats["inputs"] += 1
            stats["repeated"] += any(e > 1 for p, e in parts)
            stats["composites kept"] += keep and parts != [(n, 1)]
    print("local", dict(stats), "fixed shifts", roots(C, 6))


def stress():
    """Plant coincident sign vectors without expanding huge residue intervals."""
    primes = primes_through(4096)
    stats = Counter()
    for k in (0, 1, 2, 4, 5, 6):
        bins = defaultdict(list)
        for p in primes:
            if p > 17 and p % 8 == 7:
                bins[roots(p, k)].append(p)
        shifts, row = next((key, group) for key, group in bins.items() if len(group) >= 3)
        p, r, t = row[:3]
        for n in (p*r*t, p*p*r, p**3):
            assert n % 8 == 7 and roots(n, k) == shifts
            parts = factor(n, primes)
            assert all(matches(ell, shifts) for ell, e in parts)
            # Directly compute each complete local product, repeated about the other axes.
            for ell, e in parts:
                size = ell**e
                if size <= 50_000:
                    actual = pow(direct(size, shifts), n//size, size)
                    assert actual == pow(prod(-4*a for a in shifts), n, size)
                    stats["literal local"] += 1
            stats["planted false passes"] += 1
        if k == 6:
            print("matched triple", p, r, t, "shifts", shifts)
    print("stress", dict(stats))


def compare():
    times = Counter()
    with timed(times, "setup"):
        blocks = candidates()
    with timed(times, "trial"):
        trial = primes_through(97)
    with timed(times, "factors"):
        primes = primes_through(isqrt(150000))
    labels = {n for q, row in blocks for n in row if factor(n, primes) == [(n, 1)]}
    for method in ("uniform", "TF17", "TF97", "paired", "local"):
        charge = {"TF97": times["trial"], "local": times["factors"]}.get(method, 0)
        stats = Counter()
        for q, row in blocks:
            hit = False
            for n in row:
                with timed(times, method):
                    if method == "uniform":
                        keep = True
                    elif method == "TF97":
                        keep = all(n % p or n == p for p in trial)
                    elif any(n % p == 0 for p in SMALL[:6]):
                        keep = n in SMALL[:6]
                        stats["trial exits"] += 1
                    elif method == "TF17":
                        keep = True
                    else:
                        shifts = roots(n, 6)
                        if method == "paired":
                            keep = paired(n, shifts, stats)
                        else:
                            keep = all(matches(p, shifts) for p, e in factor(n, primes))
                    if keep and not hit:
                        stats["tests"] += 1
                        hit = certify(n)
                        assert hit == (n in labels)
                        if hit:
                            assert fibonacci_replay(n)
                            stats["replays"] += 1
                stats["false passes"] += keep and n not in labels
                stats["missed"] += not keep and n in labels
        assert stats["missed"] == 0 and stats["replays"] == 6
        print(method, dict(stats), "ms", 1000*(times["setup"]+times[method]+charge))


if __name__ == "__main__":
    controls()
    stress()
    compare()
