"""Local trace zeros, matching supports and the cost of searching their indices."""

from collections import Counter
from itertools import combinations
from math import gcd, prod

from binary_rank import lucas_trace
from conic_divisor import valuation
from overlap_check import factor
from structure import primes_through
from trace_norm import binary


def trace_zeros():
    primes = primes_through(16)
    stats = Counter()
    for m in (3, 5, 7, 9, 11, 25, 27, 49, 8, 16, 32, 64):
        base = factor(m, primes)[0][0]
        for n in range(3, 256, 2):
            if n % base == 0:
                continue
            value = 1
            for x in range(n):
                if base == 2:
                    term = lucas_trace(x, m//4, n)
                else:
                    term = binary(lucas_trace(x, m//base, n), base, n)
                value = value*term % n
            parts = factor(n, primes)
            expected = prod(p**e for p, e in parts if p % m in (1, m-1))
            assert gcd(value, n) == expected
            stats["products"] += 1
            stats["all"] += expected == n
            stats["some"] += 1 < expected < n
            stats["repeated"] += any(e > 1 for p, e in parts)
    print("trace", dict(stats))


def recover(n, base):
    """One random-base ladder for the common-support case."""
    multiple = pow(n*n-1, n.bit_length())
    twos = valuation(multiple)
    value = pow(base, multiple >> twos, n)
    for _ in range(twos+1):
        divisor = gcd(value-1, n)
        if 1 < divisor < n:
            return divisor
        value = value*value % n
    return None


def compare_pairs():
    primes = primes_through(4096)
    support = {p: dict(factor(p*p-1, primes)) for p in primes[2:]}
    stats = Counter()
    prefix = Counter()
    max_base = (0, 0, 0)
    max_index = (0, 0, 0)
    matches = []
    for p, r in combinations(support, 2):
        a, b = support[p], support[r]
        bases = a.keys() | b.keys()
        first = min(q for q in bases if a.get(q) != b.get(q))
        index = min(q**(min(a.get(q, 0), b.get(q, 0))+1-(q == 2))
                    for q in bases if a.get(q) != b.get(q))
        assert (p % index in (1, index-1)) != (r % index in (1, index-1))
        max_base = max(max_base, (first, p, r))
        max_index = max(max_index, (index, p, r))
        stats["pairs"] += 1
        for q in primes:
            if q >= first or q > 31:
                break
            prefix[q] += 1
        if a.keys() != b.keys():
            continue
        stats["support"] += 1
        if all((p-r) % q == 0 for q in a if q != 2):
            stats["same odd orientations"] += 1
        if a[2] == b[2]:
            matches.append((p, r, index))
            stats["support and dyadic"] += 1
            if (p-r) % (1 << (a[2]-1)) == 0 and all((p-r) % q == 0 for q in a):
                stats["oriented with dyadic"] += 1
        n = p*r
        assert all((n*n-1) % q == 0 for q in a)
        split = next((x for x in range(2, 65) if recover(n, x)), None)
        stats["ladder misses by 64"] += split is None
        if split:
            stats["largest first base"] = max(stats["largest first base"], split)
    print("pairs", dict(stats), "unseparated through base", dict(sorted(prefix.items())))
    print("largest first base and index", max_base, max_index)
    print("dyadic examples", matches[:6])


if __name__ == "__main__":
    trace_zeros()
    compare_pairs()
