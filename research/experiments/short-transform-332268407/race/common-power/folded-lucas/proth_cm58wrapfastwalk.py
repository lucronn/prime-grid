"""Dyadic endpoint sampling and a reduction from finding a factor."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from math import comb, factorial, gcd, isqrt, prod
from random import Random
from time import process_time

BITS = 96
DEN = 1 << BITS
CUTOFF = 947_918_838
M = 332_192_807


def find_factor(n, sample):
    """The sampler takes j and returns the endpoint after 2^j steps from 1."""
    last = (n.bit_length()+1)//2
    lo, hi = 0, last
    while lo <= hi:
        j = (lo+hi)//2
        d = gcd(n, sample(j))
        if d == 1:
            lo = j+1
        elif d == n:
            hi = j-1
        else:
            return d
    for j in (hi, lo):
        if 0 <= j <= last:
            d = gcd(n, sample(j))
            if 1 < d < n:
                return d
    return 1


def small_poisson(q, rng):
    """Exact Poisson(q / DEN) for 0 < q <= DEN by geometric rejection."""
    assert 0 < q <= DEN
    while True:
        k = 0
        while rng.getrandbits(1):
            k += 1
        if rng.randrange(2*factorial(k) << (BITS*k)) < (2*q)**k:
            return k


def sample_exponent(p, a, j, rng):
    """Approximate the exponent of p in the endpoint GCD, capped at a."""
    if j >= (p*(2*a+512)).bit_length():
        return a
    numerator = 1 << (j+BITS)
    total = 0
    for weight, denom in ((1, p), (2, 2*p*p)):
        mean = numerator//denom
        while mean:
            chunk = min(mean, DEN)
            total += weight*small_poisson(chunk, rng)
            if total >= a:
                return a
            mean -= chunk
    return total


def endpoint(n, factors, j, rng):
    d = prod(p**sample_exponent(p, a, j, rng) for p, a in factors)
    m = n//d
    if m == 1:
        return 0
    while True:
        u = rng.randrange(m)
        if gcd(u, m) == 1:
            return d*u


def factor_small(n):
    out = []
    for p in range(3, isqrt(n)+1, 2):
        if n % p == 0:
            a = 0
            while n % p == 0:
                n //= p
                a += 1
            out.append((p, a))
    if n > 1:
        out.append((n, 1))
    return out


def gcd_counts(factors, t):
    """Exact endpoint GCD class counts out of n^t multiplier strings."""
    counts = {1: 1}
    for p, a in factors:
        local = {p**v: comb(t+v-1, v)*(p-1)**t*p**((a-1)*t-v) for v in range(a)}
        local[p**a] = p**(a*t)-sum(local.values())
        counts = {d*e: x*y for d, x in counts.items() for e, y in local.items()}
    return counts


def direct_checks():
    checks = 0
    for n in range(3, 46, 2):
        for x in range(n):
            d = gcd(x, n)
            m = n//d
            sizes = Counter(gcd(m, y) for y in range(m))
            rows = [int(i == x) for i in range(n)]
            for t in range(1, 6):
                nxt = [0]*n
                for i, count in enumerate(rows):
                    for u in range(n):
                        nxt[(i*u) % n] += count
                rows = nxt
                counts = gcd_counts(factor_small(m), t)
                assert sum(counts.values()) == m**t
                for y in range(n):
                    if y % d:
                        assert rows[y] == 0
                    else:
                        g = gcd(m, y//d)
                        assert rows[y]*sizes[g] == counts[g]*d**t
                    checks += 1
    print("Direct endpoint entries checked", checks)


def exact_success(n, factors):
    last = (n.bit_length()+1)//2
    law = []
    for j in range(last+1):
        t = 1 << j
        counts = gcd_counts(factors, t)
        unit = Fraction(counts[1], n**t)
        zero = Fraction(counts[n], n**t)
        law.append((unit, zero, 1-unit-zero))

    def win(lo, hi):
        if lo > hi:
            return 1-prod(1-law[j][2] for j in (hi, lo) if 0 <= j <= last)
        j = (lo+hi)//2
        unit, zero, good = law[j]
        return good+unit*win(j+1, hi)+zero*win(lo, j-1)

    return win(0, last)


def success_checks():
    wins = []
    for n in range(3, 4096, 2):
        factors = factor_small(n)
        if len(factors) >= 2:
            answer = exact_success(n, factors)
            assert answer >= Fraction(735, 1024)
            wins.append((answer, n))
    worst, first = min(wins)
    print("Exact bisections, minimum, modulus", len(wins), float(worst), first)


def poisson_checks():
    tests = 0
    with localcontext() as context:
        context.prec = 90
        for p in (3, 5, 47, 353, 1_200_129_041):
            for a in (1, 2, 3, 6):
                for t in (1, p//2, p, 3*p, 8*p):
                    mu = Decimal(t)/p
                    second = mu/(2*p)
                    base = (1-Decimal(1)/p)**t
                    diff = []
                    for v in range(a):
                        true = base*comb(t+v-1, v)/p**v
                        approx = (-mu-second).exp()*sum(
                            mu**(v-2*i)*second**i/(factorial(v-2*i)*factorial(i))
                            for i in range(v//2+1))
                        diff.append(true-approx)
                    tv = (sum(map(abs, diff))+abs(sum(diff)))/2
                    assert tv <= Decimal(a)/(3*p*(p-1))
                    tests += 1
    print("Two-term Poisson checks", tests)


def at_scale():
    width = M+63
    last = (width+1)//2
    calls = (last+1).bit_length()+2
    assert calls == 30 and Fraction(735-calls, 1024) > Fraction(2, 3)
    count = width//29
    # e^(-64) < 2^(-92), using ln 2 < 0.694.
    assert 92*694 < 64_000
    error = count*(Fraction(1, 3*CUTOFF*(CUTOFF-1))+Fraction(1, 2**92)+Fraction(2, DEN))
    assert error < Fraction(1, 2**37)
    print("Last j, calls, maximum Omega, TV bound", last, calls, count, float(error))


def sample_control():
    # Previously verified 129-bit control from proth_cm58wrapradix.py.
    n = 1+(29*(3073+6*54_850_605)**2 << 67)
    factors = ((146830489892078467, 1), (3156929730588544394027, 1))
    assert prod(p**a for p, a in factors) == n
    rng = Random(20261227)
    calls = 0

    def sample(j):
        nonlocal calls
        calls += 1
        return endpoint(n, factors, j, rng)

    results = Counter(find_factor(n, sample) for _ in range(512))
    assert all(d == 1 or 1 < d < n and n % d == 0 for d in results)
    assert max(results) > 1 and calls <= 512*9
    print("Factored endpoint control, calls, outcomes", calls, dict(results))


if __name__ == "__main__":
    start = process_time()
    at_scale()
    direct_checks()
    success_checks()
    poisson_checks()
    sample_control()
    print("CPU", process_time()-start)
