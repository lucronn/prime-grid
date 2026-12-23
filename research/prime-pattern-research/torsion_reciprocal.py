"""A single inverse-sum test with locally totalized poles and no input factorization."""

from collections import Counter
from itertools import combinations
from math import gcd, prod

from binary_rank import lucas_trace
from overlap_check import factor
from structure import primes_through


def local_inverse(value, n):
    part = gcd(value, n)
    while True:
        full = gcd(part*part, n)
        if full == part:
            return part*pow(part*value, -1, n//part)
        part = full


def direct(n, q):
    total = naive = 0
    for x in range(n):
        value = lucas_trace(x, q, n)-2
        inverse = local_inverse(value, n)
        total += inverse
        if gcd(value, n) == 1:
            naive += inverse
    return 24*q*total % n, 24*q*naive % n


def check(n, q, primes, stats):
    parts = factor(n, primes)
    marked = [p for p, _ in parts if p % q in (1, q-1)]
    expected = sum(n//p for p in marked)*(q*q-1) % n
    result, naive = direct(n, q)
    assert result == expected
    assert n//gcd(result, n) == prod(marked)
    stats["inputs"] += 1
    stats["positions summed"] += n
    stats["marked"] += bool(marked)
    stats["repeated"] += any(e > 1 for _, e in parts)
    stats["naive sum errors"] += naive != expected
    stats["naive part errors"] += n//gcd(naive, n) != prod(marked)


if __name__ == "__main__":
    primes = primes_through(50)
    single = Counter()
    for q in (5, 7, 11):
        for n in range(1, 512):
            if gcd(n, 6*q) == 1:
                check(n, q, primes, single)
    print("local inputs", dict(single))
    pairs = Counter()
    for a, b in combinations(range(2, 50), 2):
        if gcd(a, b) == gcd(a*b, 42) == 1:
            check(a*b, 7, primes, pairs)
    print("product inputs", dict(pairs))
