"""Classify short linear recurrences for the signed boundary equations in F_3."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import ceil, lcm, log, prod
from time import perf_counter

from flint import ctx, fmpz, nmod_mat

from proth_divisor_order import M, family, products, screen_rows
from proth_divisor_signed import arrow

LIMIT = 100
CUTOFF = 1619


def factor_table():
    """First appearance among 3^e-1 gives the exact order of 3."""
    orders = {}
    for e in range(1, LIMIT+1):
        value = 3**e-1
        factors = fmpz(value).factor()
        assert prod(int(p)**k for p, k in factors) == value
        for factor, _ in factors:
            p = int(factor)
            if p > CUTOFF and p not in orders:
                assert factor.is_prime()
                assert pow(3, e, p) == 1
                assert all(pow(3, i, p) != 1 for i in range(1, e))
                orders[p] = e
    assert len(orders) == 145
    return orders


def signatures(hits):
    """Least bad order and a witness divisor, or no bad order in range."""
    candidates = [(e, p) for p, e in hits if e % 2]
    for (p, e), (q, f) in combinations(hits, 2):
        order = lcm(e, f)
        if order <= LIMIT and (e & -e) != (f & -f):
            candidates.append((order, p*q))
    return min(candidates, default=None)


def matches(p, left, right, split):
    """Enumerate exact factor hits using inverse left subset products."""
    buckets = {}
    for j, h in enumerate(right):
        buckets.setdefault(h % p, []).append(j)
    inverses = [-pow(2, -M, p) % p]
    for a in left:
        if a == p:
            inverses += [0]*len(inverses)
        else:
            multiplier = pow(a, -1, p)
            inverses += [b*multiplier % p for b in inverses]
    for i, residue in enumerate(inverses):
        if residue:
            for j in buckets.get(residue, ()):
                yield i, j, i+(j << split)


def sweep(factors):
    primes = [p for p in range(2, CUTOFF+1) if fmpz(p).is_prime()]
    split = len(factors)//2
    left, right = factors[:split], factors[split:]
    counts, rows = screen_rows(left, right, primes)
    assert counts[CUTOFF] == 23_816_454
    orders = factor_table()
    hits = {}
    columns = products(right)
    row_products = products(left)
    checked = 0
    for p, e in orders.items():
        # Count the same unscreened collisions with the two sides reversed.
        targets = Counter((-pow(2, M, p)*x) % p for x in row_products)
        inverted = [1]
        for q in right:
            inverse = pow(q, p-2, p)
            inverted += [x*inverse % p for x in inverted]
        expected = sum(targets[x] for x in inverted if x)
        found = 0
        for i, j, label in matches(p, left, columns, split):
            found += 1
            if (rows[i] >> j) & 1:
                hits.setdefault(label, []).append((p, e))
                checked += 1
        assert found == expected

    # Verify every surviving pair with an independent direct modular product.
    b = {p: pow(2, M, p) for p in orders}
    histogram = Counter()
    both = []
    records = bytearray()
    for label, witnesses in sorted(hits.items()):
        h = prod(p for i, p in enumerate(factors) if label >> i & 1)
        for p, _ in witnesses:
            assert (1+b[p]*h) % p == 0
        best = signatures(witnesses)
        if best:
            e, d = best
            assert pow(3, e, d) == 1 and (e % 2 or pow(3, e//2, d) != d-1)
            histogram[2*e] += 1
            if e % 2 == 0:
                both.append((label, e, d))
        records.extend(label.to_bytes(4, "big"))
        records.extend((len(witnesses), 0 if best is None else best[0]))
        for p, _ in sorted(witnesses):
            records.extend(p.to_bytes(20, "big"))
    digest = sha256(records)
    assert (checked, len(hits), histogram.total()) == (145_633, 145_220, 81_261)
    assert digest.hexdigest() == "302881129d6695c03e9567169327d1dea6441744f45d3314231382f7e1e68773"
    print("factor hits, distinct eliminated, remaining", checked, len(hits), counts[CUTOFF]-len(hits))
    print("recurrence certificates", histogram.total(), "two factors", len(both), Counter(d for _, _, d in both))
    print("cumulative minimum order", [(r, sum(v for k, v in histogram.items() if k <= r))
                                       for r in (32, 64, 100, 150, 200)])
    print("digest", digest.hexdigest())
    return bytes(records)


def recurrence_length(values):
    """Solve for the smallest forward recurrence by direct linear algebra."""
    for r in range(1, len(values)):
        hankel = nmod_mat([values[i:i+r+1] for i in range(len(values)-r)], 3)
        basis, nullity = hankel.nullspace()
        if any(basis[r, i] for i in range(nullity)):
            return r
    return len(values)


def model_ceiling():
    """Upper limit for a free, strengthened order filter under the stated model."""
    assert log(CUTOFF) > 7.38 and log(2) < 0.694
    penalty = Fraction(400, 738)+Fraction(2, 1618)+Fraction(1, 1023)
    assert penalty < Fraction(55, 100)
    # Alternating Taylor lower bound for exp(-0.55).
    x = Fraction(55, 100)
    assert 1-x+x*x/2-x**3/6 > Fraction(57, 100)
    rate = Fraction(58, 10**9)
    proof_time = 2_256_001
    attempts = (365*86400-1000)//proof_time-1
    assert attempts == 12
    for bits, extra in ((64, 0), (128, 0), (1024, 0), (2_000_000, 100)):
        exponent = 2*bits+10+extra
        survival = Fraction(57, 100)*Fraction(7380, 694*exponent)
        bound = attempts*rate/survival
        print("log2 order limit, extra bits, enrichment below, 12-test bound",
              bits, extra, ceil(1/survival), float(bound))
        assert bound < Fraction(46, 100)


def small_systems():
    """Enumerate the full set of possible readouts before fitting a recurrence."""
    checks = 0
    hist = Counter()
    for n in range(17, 1100, 24):
        cycles = []
        remaining = set(range(1, n//2+1))
        while remaining:
            start = min(remaining)
            x, sign = start, 1
            items = []
            while x in remaining:
                remaining.remove(x)
                items.append((x, sign))
                x, delta = arrow(n, x)
                sign *= delta
            assert x == start
            cycles.append((items, sign))
        free = [items for items, sign in cycles[1:] if sign == 1]
        if len(free) > 3:
            continue
        # All n here are 17 mod 24. The short-recurrence assertion only
        # needs odd n coprime to 3 and the stated size margin.
        limit = min(18, (n-13)//18)
        if limit < 1:
            continue
        good = []
        for d in range(5, n+1, 2):
            if n % d == 0:
                for e in range(1, limit//2+1):
                    if pow(3, e, d) == 1:
                        if all(pow(3, i, d) != d-1 for i in range(e)):
                            good.append(2*e)
                        break
        expected = min(good, default=limit+1)
        best = limit+1
        for choices in product(range(3), repeat=len(free)):
            values = [0]*(n//2)
            for i, sign in cycles[0][0]:
                values[i-1] = sign % 3
            for items, coefficient in zip(free, choices):
                for i, sign in items:
                    values[i-1] = coefficient*sign % 3
            # Any recurrence fitting the full vector must fit its prefix.
            width = recurrence_length(values[:2*limit+2])
            for r in range(width, min(best, limit+1)):
                matrix = nmod_mat([values[i:i+r+1] for i in range(len(values)-r)], 3)
                kernel, count = matrix.nullspace()
                if any(kernel[r, j] for j in range(count)):
                    best = r
                    break
            checks += 1
        assert best == expected, (n, best, expected)
        hist[best if best <= limit else 0] += 1
    print("small vectors checked and minimum widths, 0 above cutoff", checks, sorted(hist.items()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    ctx.threads = 1
    small_systems()
    model_ceiling()
    start = perf_counter()
    sweep(family())
    print("sweep seconds", perf_counter()-start)
