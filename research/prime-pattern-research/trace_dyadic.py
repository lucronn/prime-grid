"""Dyadic trace norms, exact-order controls and prices for the TF28 family."""

from collections import Counter
from math import ceil, gcd, isqrt, log, log1p, prod

from binary_rank import lucas_trace
from character import jacobi
from conic_divisor import sufficient, valuation
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS, parameter, prove
from dyadic_check import replay
from inert_cube import POPULATION, inert_pool
from overlap_check import factor
from probe import YEAR
from structure import primes_through


def local(p, r, n, modulus):
    v = valuation(p*p-1)-1
    if v >= r+2:
        return 0
    magnitude = pow(2, n*(1+(1 << (v-1))), modulus)
    return (-magnitude if r == 1 else magnitude) % modulus


def norms():
    primes = primes_through(32)
    stats = Counter()
    for n in range(3, 1024, 2):
        factors = factor(n, primes)
        values = range(n)
        previous = None
        for r in range(1, 9):
            values = [(x*x-2) % n for x in values]
            result = 1
            for x in values:
                result = result*x % n
            active = prod(p**e for p, e in factors if valuation(p*p-1) >= r+3)
            assert gcd(result, n) == active
            for p, e in factors:
                assert result % p**e == local(p, r, n, p**e)
                stats["components"] += 1
                stats["repeated"] += e > 1
            stats["products"] += 1
            if r >= 3:
                # Difference of levels r and r-1 singles out v = r+1.
                diff = (result-previous) % n
                assert previous*diff % n == 0
                label = diff*pow(2, -n*(1+(1 << r)), n) % n
                assert label*label % n == label
                for p, e in factors:
                    assert label % p**e == (valuation(p*p-1) == r+2)
                stats["differences"] += 1
                stats["nontrivial idempotents"] += label not in (0, 1)
            previous = result
    print("dyadic", dict(stats))


def chains():
    primes = primes_through(isqrt(64 << 11))
    stats = Counter()
    for modulus, (n, k) in inert_pool().items():
        prime = factor(modulus, primes) == [(modulus, 1)]
        assert prime == prove(n, k) == replay(n, k)
        stats["cases"] += 1
        stats["primes"] += prime
        base = parameter(modulus)
        if base is None:
            assert not prime
            continue
        assert jacobi(base+2, modulus) == -1 and jacobi(base-2, modulus) == 1
        for r in range(n-1):
            start = lucas_trace(base, k << (n-2-r), modulus)
            assert (lucas_trace(start, 1 << r, modulus) == 0) == prime
            stats["splits"] += 1
        if not prime:
            continue
        height = n+valuation(k)
        assert lucas_trace(base, (modulus+1)//2, modulus) == modulus-2
        odd = k >> valuation(k)
        order = next(t for t in range(1, odd+1) if odd % t == 0
                     and lucas_trace(base, t << height, modulus) == 2)
        for index in range(1, 2*k+1):
            start = lucas_trace(base, index, modulus)
            for r in range(height+1):
                expected = valuation(index)+r == height-2 and index % order == 0
                assert (lucas_trace(start, 1 << r, modulus) == 0) == expected
                stats["order checks"] += 1
                stats["zeros"] += expected
    print("chains", dict(stats))


def price():
    threshold = 83_065_262
    assert sufficient(N_BITS+28, 28, threshold)
    survivors = POPULATION-4_447
    rate = 1.7810724*28/(N_BITS+28)
    products = N_BITS-2+6*29+4
    path = products*SQUARE_SECONDS
    minimum = (N_BITS-2)*SQUARE_SECONDS
    for density in (rate, rate*POPULATION/survivors):
        trials = ceil(log(.5)/log1p(-density))
        assert trials <= survivors
        years = (trials+1)*path/(YEAR*86400)
        print("median, path days, years with replay", trials, float(path/86400), float(years))
    print("minimum prefix, suffix, days, ceiling ratio",
          N_BITS-threshold, threshold-2, float(minimum/86400), float(path/minimum))


if __name__ == "__main__":
    norms()
    chains()
    price()
