"""Find the earliest possible matched or reciprocal PRP residues for known factors."""
import argparse
from collections import Counter
from functools import lru_cache
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path


@lru_cache(maxsize=1)
def trial_primes():
    # The historical factors have k=(q-1)/(2p) with at most one prime
    # above 3 million. Check every remaining cofactor by trial division.
    limit = 3_000_000
    sieve = bytearray([1]) * (limit + 1)
    for t in range(2, isqrt(limit) + 1):
        if sieve[t]:
            sieve[t*t::t] = bytes(len(range(t*t, limit + 1, t)))
    return [t for t in range(2, limit + 1) if sieve[t]]


def factors(n):
    if n < 1:
        raise ValueError("expected a positive integer")
    counts = Counter()
    for t in trial_primes():
        if t*t > n:
            break
        while n % t == 0:
            counts[t] += 1
            n //= t
    if n > 1:
        if isqrt(n) > 3_000_000:
            raise ArithmeticError("unverified cofactor")
        counts[n] += 1
    return counts


def product(counts):
    return prod(t**a for t, a in counts.items())


def certify(p, q):
    if factors(p) != {p: 1} or (q-1) % (2*p) or pow(2, p, q) != 1:
        raise ArithmeticError("invalid historical divisor")
    counts = factors((q-1)//p)
    counts[p] += 1
    if product(counts) != q-1:
        raise ArithmeticError("incomplete factorization")
    # Pocklington with a complete factorization of q-1.
    for t in counts:
        if not any(pow(a, q-1, q) == 1 and gcd(pow(a, (q-1)//t, q) - 1, q) == 1
                   for a in range(2, 101)):
            raise ArithmeticError(f"missing primality witness for {q}, {t}")
    return counts


def order(base, modulus, counts):
    """Reduce a known multiple of the order and verify its minimality."""
    d = product(counts)
    result = counts.copy()
    for t in counts:
        while result[t] and pow(base, d//t, modulus) == 1:
            d //= t
            result[t] -= 1
        if not result[t]:
            del result[t]
    if pow(base, d, modulus) != 1 or any(pow(base, d//t, modulus) == 1 for t in result):
        raise ArithmeticError("invalid order")
    return result


def first_gap(odd):
    # The order modulo an odd number is the LCM over its prime powers.
    # If -1 occurs in <2>, it is the unique element of order two there.
    powers = []
    for t, a in odd.items():
        phi = factors(t-1)
        if a > 1:
            phi[t] = a-1
        powers.append(product(order(2, t**a, phi)))
    d = lcm(*powers)
    w = product(odd)
    if d % 2 == 0 and pow(2, d//2, w) == w-1:
        return d//2
    return d


def check(row):
    p, q = row["p"], int(row["q"])
    counts = order(3, q, certify(p, q))
    shift = counts.pop(2, 0)
    raw = first_gap(counts)
    # At i >= shift, X_i = 3^(2^i) has odd order w. For any i,
    # X_{i+d} = +/-X_i implies w | (2^d-1) after squaring. Likewise
    # X_{i+d} X_i = +/-1 requires w | (2^d+1). Confirm by substitution.
    def verify(gap, power):
        a = pow(3, power << shift, q)
        b = pow(a, pow(2, gap, q-1), q)
        if a != b and a*b % q != 1:
            raise ArithmeticError("failed to reproduce predicted collision")

    verify(raw, 1)
    if counts[p]:
        counts[p] -= 1
        if not counts[p]:
            del counts[p]
    raised = first_gap(counts)
    verify(raised, p)
    return dict(p=p, q=str(q), raw_gap=raw, raised_gap=raised, shift=shift)


def analyze(data):
    inputs = data["bounds"]["1780000"]["controls"]
    if len(inputs) != 31 or len({c["p"] for c in inputs}) != 31:
        raise ValueError("expected the 31 distinct historical exponents")
    rows = [check(row) for row in inputs]
    summary = {}
    for key in ("raw_gap", "raised_gap"):
        best = min(rows, key=lambda row: row[key])
        summary[key] = dict(minimum=best[key], p=best["p"],
                            within_test=sum(row[key] <= row["p"] for row in rows))
    return dict(summary=summary, controls=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("orders", type=Path, help="stage2-orders.json")
    print(json.dumps(analyze(json.loads(parser.parse_args().orders.read_bytes())), indent=2))
