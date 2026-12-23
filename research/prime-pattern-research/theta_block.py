"""Exact block risk, conditional odds, and the clipped square-series census."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations
from math import comb, exp, gcd, log1p, prod
from operator import xor

from binary_rank import label, timed
from cf_sieve import PRIMORIAL
from cycle_bit import WITNESSES
from overlap import SIEVE
from overlap_check import factor
from primitive import divisors
from probe import DAYS, LO, M, YEAR, check_constants
from structure import primes_through
from theta_decode import Field, powers, short_decode


Y = 1 << SIEVE
RATE = Q(17_810_724, 10**7)*SIEVE/(2*M)
CASES = ((2**23, 2, 1), (2**23-1, 2, 3), (2**24-1, 5, 6))


def false_pass(size):
    """Probability of any spurious c(N) in a uniform fully screened block."""
    assert M - 2 - size.bit_length() - PRIMORIAL > 26
    assert size < Y and M//2 - 130 > 192
    raw = 2 / (Y*(M-386)*LO) + Q(1, 2**191)
    return raw*size / (Q(62, 1000)*(1-Q(1, 2**25)))


def binomial(size, capacity, rate):
    p = float(rate)
    return sum(comb(size, k)*p**k*exp((size-k)*log1p(-p))
               for k in range(1, capacity+1))


def local_model(size, capacity, rate_min=RATE, rate_max=RATE):
    """One-sided inclusion-exclusion using only the first 20 joint moments."""
    assert 0 < rate_min <= rate_max < 1
    lo = [comb(size, r)*rate_min**r for r in range(21)]
    hi = [comb(size, r)*rate_max**r for r in range(21)]
    lower = Q(0)
    for k in range(1, capacity+1):
        last = 20 if k % 2 else 19
        for r in range(k, last+1):
            if (r-k) % 2:
                lower -= comb(r, k)*hi[r]
            else:
                loss = Q(r*r, 2*(Y-r)) if r > 1 else 0
                lower += comb(r, k)*lo[r]*(1-loss)
    return lower


def budget():
    check_constants()
    seconds = (YEAR-75-2*DAYS)*86400
    print("p, seconds after reserves and proof pair", float(RATE), float(seconds))
    for size, capacity, evaluations in CASES:
        if evaluations == 1:
            order = 2**128-1
            wrong = Q((1+size+comb(size, 2))*(size-1), order)
            repeated = Q(comb(size, 2), order)
            assert wrong < Q(1, 2**59) and repeated < Q(1, 2**82)
            failure = wrong+repeated
        else:
            failure = Q(size-1, 2**82-1)
            assert failure < Q(1, 2**58)
        error = false_pass(size)
        assert error < Q(36 if size <= 2**23 else 72, 10**9)
        independent = binomial(size, capacity, RATE)
        success = local_model(size, capacity) - failure - error - Q(1, 2**128)
        assert Q(55, 100) < success < independent
        clustered = []
        for width in (Q(1, 4), Q(1, 2), 1):
            clustered.append(sum(binomial(size, capacity, RATE*(1+s*width))
                                 for s in (-1, 1))/2)
        print("length, capacity, false pass, decode, independent, adjusted, per sum (s)",
              size, capacity, float(error), float(failure), independent, float(success),
              float(seconds/evaluations))
        print("two-rate independent mixtures", clustered)


def square_lists(d):
    return range(1, d, 2), range(4, d, 4)


def clipped(d, start, step):
    """Visit only congruent pairs. Return the counts before any field arithmetic."""
    odd, even = square_lists(d)
    indexed = defaultdict(list)
    for y in even:
        indexed[y*y % step].append(y*y)
    counts = Counter()
    for x in odd:
        rest = start-x*x
        for value in indexed.get(rest % step, ()):
            counts[(value-rest)//step] += 1
    return counts


def support(n, primes):
    """Compute the oriented count and parity directly from the prime powers."""
    parts = factor(n, primes)
    tau = prod(e+1 for _, e in parts)
    chi = prod(e+1 if p % 4 == 1 else 1-e%2 for p, e in parts)
    square = tau % 2
    count = (chi-square)//2
    if not square:
        odd = [e for _, e in parts if e % 2]
        assert count % 2 == tau//2 % 2 == (len(odd) == 1 and odd[0] % 4 == 1)
    return count


def census_small():
    limit = 2**16
    primes = primes_through(256)
    odd, even = square_lists(256)
    counts = Counter(x*x+y*y for x in odd for y in even if x*x+y*y <= limit)
    squares = 0
    for n in range(1, limit+1, 8):
        ds = divisors(n)
        square = len(ds) % 2
        squares += square
        assert counts[n] == support(n, primes)
        assert counts[n] % 2 == ((sum(ds)-square) % 4)//2
    print("oriented counts, squares", limit//8, squares)


def lambert(pool):
    checks = 0
    for p in (3, 5):
        negative = {i for i in range(1, p) if pow(i, (p-1)//2, p) == p-1}
        if pool[0] % p not in negative:
            continue
        for n in pool:
            ds = divisors(n)
            assert sum(d % p in negative for d in ds)*2 == len(ds)
        checks += 1
    return checks


def compare():
    size = 8
    timings, totals = Counter(), Counter()
    methods = ("uniform", "TF23", "clipped", "decoded", "first")
    tests, successes = Counter(), Counter()
    with timed(timings, "setup"):
        field = Field(128)
        tags = powers(field, 2, size)
        index = {x: i for i, x in enumerate(tags)}
    for m in (9, 10, 11):
        d = 2**m
        with timed(timings, "common"):
            length = 15*(d//(4*size*15))
            step = 2*d*length
            starts = [1+d*(d//2+1+2*u) for u in range(length)]
            eligible = [n for n in starts if gcd(n, 15) == 1]
        primes = primes_through(d)
        extra = [p for p, _ in factor(step, primes) if p > 5]
        print("m, L, extra odd step primes, screened blocks", m, length, extra, len(eligible))
        totals["raw"] += size*length
        for start in eligible:
            with timed(timings, "common"):
                pool = [start+j*step for j in range(size)]
            assert pool[-1] < d*d and all(gcd(n, 15) == 1 for n in pool)
            totals["blocks"] += 1
            totals["shared factor pairs"] += sum(gcd(a, b) > 1 for a, b in combinations(pool, 2))
            witnesses = lambert(pool)
            totals["Lambert blocks"] += bool(witnesses)
            totals["Lambert witnesses"] += witnesses
            with timed(timings, "convolution"):
                counts = clipped(d, start, step)
            with timed(timings, "decode"):
                weighted = reduce(xor, (tags[i] for i in range(size) if counts[i] % 2), 0)
                decoded = short_decode(index, weighted)
            actual = tuple(i for i, n in enumerate(pool) if support(n, primes) % 2)
            assert all(counts[i] == support(n, primes) for i, n in enumerate(pool))
            assert decoded == (actual if len(actual) <= 2 else None)
            totals["over capacity"] += decoded is None
            totals["lower pairs"] += sum(v for j, v in counts.items() if j < 0)
            totals["upper pairs"] += sum(v for j, v in counts.items() if j >= size)
            folded = reduce(xor, (field.power(2, j) for j, n in counts.items() if n % 2), 0)
            totals["cyclic errors"] += folded != weighted
            for name in methods:
                with timed(timings, name):
                    if name == "uniform":
                        selected = pool
                    elif name == "TF23":
                        selected = [n for n in pool if all(n % p for p in WITNESSES if p > 5)]
                    elif name == "clipped":
                        selected = [n for i, n in enumerate(pool) if counts[i] % 2]
                    else:
                        candidates = decoded or ()
                        limit = 1 if name == "first" else 2
                        selected = [pool[i] for i in candidates[:limit]]
                    evidence = label(selected, 1, m, Counter())
                hits = {n for n, w in zip(selected, evidence) if w < 0}
                if name == "uniform":
                    truth = hits
                    assert truth == {n for n in pool if factor(n, primes) == [(n, 1)]}
                    totals["prime blocks"] += bool(hits)
                assert hits <= truth
                if name in ("clipped", "TF23"):
                    assert hits == truth
                tests[name] += len(selected)
                successes[name] += len(hits)
                totals[name+" blocks hit"] += bool(hits)
    print("census", dict(totals))
    for name in methods:
        elapsed = timings["common"]+timings[name]
        if name in ("clipped", "decoded", "first"):
            elapsed += timings["convolution"]
        if name in ("decoded", "first"):
            elapsed += timings["setup"]+timings["decode"]
        precision = successes[name]/tests[name]
        lift = precision*tests["uniform"]/successes["uniform"]
        print(name, "tested, primes, missed, precision, lift, seconds",
              tests[name], successes[name], successes["uniform"]-successes[name],
              precision, lift, elapsed)


if __name__ == "__main__":
    budget()
    census_small()
    compare()
