"""Binary order projectors, all-coefficient controls, and priced small screens."""

from collections import Counter
from math import gcd, isqrt, prod

from binary_rank import timed
from dyadic import prove
from dyadic_check import replay
from overlap_check import factor
from primitive import divide, divisors, multiply, phi, rotate
from reciprocal import SMALL
from structure import primes_through


def diagonal(n):
    """Elementary updates go down. Inverse geometric updates go up."""
    elementary = [1]+[0]*n
    inverse = [1]+[0]*n
    for j in range(1, n):
        for r in range(j, 0, -1):
            elementary[r] ^= rotate(elementary[r-1], j, n)
    for j in [*range(n), 0]:
        for r in range(1, n+1):
            inverse[r] ^= rotate(inverse[r-1], j, n)
    assert elementary[:-1] == elementary[-2::-1]
    mask = (1 << n)-1
    for a, b in zip(elementary, inverse):
        raw = multiply(a, b)
        yield (raw & mask) ^ (raw >> n)


def kernel(poly, n):
    modulus = (1 << n)+1
    while poly:
        modulus, poly = poly, divide(modulus, poly)[1]
    return modulus


def projector(n, d, primes):
    excess = d//prod(p for p in primes if d % p == 0)
    return sum(1 << j for j in range(n) if gcd(j, d) == excess)


def ring_checks():
    counts = Counter()
    primes = primes_through(95)
    for n in range(3, 96, 2):
        components = {d: projector(n, d, primes) for d in divisors(n)}
        expected = kernel_poly = product = 1
        derivative = folded = 0
        for r, value in enumerate(diagonal(n)):
            if r:
                product ^= rotate(product, r, n)
                if r in components:
                    kernel_poly = multiply(kernel_poly, phi(r))
                    expected ^= components[r]
                assert previous ^ value == components.get(r, 0)
            assert value == expected
            assert kernel(product, n) == kernel_poly
            assert (kernel_poly >> 1) & 1 == (value >> 1) & 1
            if 1 <= r < n:
                assert (kernel_poly == 3) == all(gcd(j, n) == 1 for j in range(1, r+1))
            if r == isqrt(n):
                assert (kernel_poly == 3) == (n in primes)
            if r % 2:
                derivative ^= value
            folded ^= rotate(value, r, n)
            previous = value
            counts["vectors"] += 1
            counts["coefficients"] += n
        assert previous == 0
        assert folded == (1 << n)-1
        even_units = sum(gcd(j, n) == 1 for j in range(2, n, 2))
        assert (derivative >> 1) & 1 == even_units % 2
        counts["rings"] += 1
    print("literal products, kernel gcd, derivative, and fold", dict(counts))


def squarefree_divisors(parts):
    values = [1]
    for p, _ in parts:
        values += [p*d for d in values]
    return values


def bits(n, parts, cutoff):
    above = sum(d > cutoff for d in squarefree_divisors(parts)) % 2
    return above, all(e == 1 for _, e in parts)


def prefix_failure(small_divisors, squarefree):
    """Invert the Ramanujan sums over the multiples of each index."""
    coefficients = {}
    for d in small_divisors:
        for a in divisors(d):
            if squarefree[d//a]:
                coefficients[a] = coefficients.get(a, 0) ^ 1
    # The first nonconstant term is also the first change in the divisor sum.
    return min(d for d, bit in coefficients.items() if d > 1 and bit)


def scalar_checks(limit=65536):
    primes = primes_through(limit-1)
    labels = set(primes)
    squarefree = bytearray([1])*limit
    for p in primes:
        if p*p >= limit:
            break
        for n in range(p*p, limit, p*p):
            squarefree[n] = 0
    threshold = bytearray(limit)
    for d in range(3, limit, 2):
        if squarefree[d]:
            for n in range(d, min(d*d, limit), 2*d):
                threshold[n] ^= 1
    counts = Counter()
    errors = []
    worst = (0, 0)
    for n in range(3, limit, 2):
        prime = n in labels
        assert bool(threshold[n] and squarefree[n]) == prime
        counts["odd"] += 1
        counts["prime"] += prime
        counts["squarefree"] += squarefree[n]
        if prime or not threshold[n]:
            continue  # A composite failing the first bit already fails at index one.
        assert not squarefree[n]
        errors.append(n)
        ds = divisors(n)
        least = ds[1]
        cutoff = isqrt(n)
        assert max(d for d in ds if d in labels) <= cutoff
        small = [d for d in ds if d <= cutoff]
        assert small[-1]**3 >= n
        first = prefix_failure(small, squarefree)
        assert first*first*least <= n
        # Independent literal check of the entire prefix through the first failure.
        excess = [(d, d//prod(p for p in ds if p in labels and d % p == 0))
                  for d in ds if d > cutoff]
        for m in range(1, first+1):
            bit = sum(gcd(m, d) == a for d, a in excess) % 2
            assert bit == (m < first)
        worst = max(worst, (first, n))
    print("scalar sieve", dict(counts), "false passes, first ten, longest (index,n)",
          len(errors), errors[:10], worst)


def strip_checks():
    counts = Counter()
    for m in SMALL:
        d = 1 << m
        primes = primes_through(d)
        for j in range(1, 1 << (3*m//4), 2):
            n = d*d-d*j+1
            above, clean = bits(n, factor(n, primes), d-1)
            ds = divisors(n)
            pairs = sum(a < n//a < d for a in ds)
            prime = len(ds) == 2
            assert above*clean == (prime ^ (clean and pairs % 2))
            counts["positions"] += 1
            counts["prime"] += prime
            counts["threshold false"] += above and not prime
            counts["both false"] += above and clean and not prime
            counts["two-small pairs"] += pairs
    print("shared strip", dict(counts))


def comparison():
    times = Counter()
    with timed(times, "common"):
        candidates = {}
        base = primes_through(64)
        for n in range(7, 24, 2):
            for k in range(1, 65, 3):
                candidates.setdefault((k << n)-1, (n, k))
        pool = [v for v in candidates if all(v % p for p in base)]
    with timed(times, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
        deep = [v for v in pool if all(v == p or v % p for p in extra)]
    with timed(times, "factor"):
        primes = primes_through(isqrt(max(pool)))
        parts = {v: factor(v, primes) for v in pool}
    with timed(times, "factor alone"):
        positive = [v for v in pool if parts[v] == [(v, 1)]]
    print("grid, TF64, primes", len(candidates), len(pool), len(positive))
    kept = {"uniform": pool, "TF997": deep, "factor alone": positive}
    with timed(times, "parity"):
        passed = []
        for v in pool:
            cutoff = isqrt(v)
            if sum(d > cutoff for d in squarefree_divisors(parts[v])) % 2:
                passed.append(v)
    kept["threshold"] = passed
    with timed(times, "squarefree"):
        kept["both"] = [v for v in passed if all(e == 1 for _, e in parts[v])]
    for name, selected in kept.items():
        with timed(times, name):
            proven = [v for v in selected if prove(*candidates[v])]
            assert all(replay(*candidates[v]) for v in proven)
        assert proven == positive
        cost = times["common"]+times[name]
        if name in ("factor alone", "threshold", "both"):
            cost += times["factor"]
        if name in ("threshold", "both"):
            cost += times["parity"]
        if name == "both":
            cost += times["squarefree"]
        print(name, "tested, hits, lift, seconds", len(selected), len(proven),
              len(pool)/len(selected), cost)
    print("phase seconds", dict(times))


if __name__ == "__main__":
    ring_checks()
    scalar_checks()
    strip_checks()
    comparison()
