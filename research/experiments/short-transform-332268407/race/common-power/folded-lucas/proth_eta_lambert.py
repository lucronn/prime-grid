"""Test one common five-bit coefficient against factorizations and chosen sign patterns."""

from itertools import product
from math import comb, factorial, gcd, isqrt, prod
from random import Random
from time import process_time

from flint import arb, fmpz, nmod_poly

from proth_eta import CLEAN, EXPONENT, LIMIT


def symbol(a, d):
    return int(fmpz(a).jacobi(d))


def coefficients(size, seed, squarefree):
    """Expand the two periodic Lambert rows together, optionally with a squarefree mask."""
    remove = bytearray(size)
    if squarefree:
        for i in range(2, isqrt(size-1)+1):
            for j in range(i*i, size, i*i):
                remove[j] = 1
    values = [0]*size
    for d in range(1, size, 2):
        if remove[d]:
            continue
        weight = symbol(-4*seed, d)+symbol(-12*seed, d)
        if weight:
            for j in range(d, size, d):
                values[j] += weight
    return nmod_poly(values, 29)*15


def divisors(factors, squarefree):
    ds = [1]
    for p, e in factors:
        ds = [d*p**j for d in ds for j in range(2 if squarefree else e+1)]
    return ds


def direct(factors, seed, squarefree):
    return sum(symbol(-seed, d) for d in divisors(factors, squarefree)
               if symbol(3, d) == 1)


def matched_value(factors, seed):
    signs = [symbol(-seed, p) for p, _ in factors]
    mask = [symbol(3, p) for p, _ in factors]
    return 2**(len(factors)-1) if signs == mask or all(s == 1 for s in signs) else 0


def series_controls(size=10_000):
    seed = 4*Random(290017).getrandbits(96)+1
    ordinary = coefficients(24*size, seed, False)
    masked = coefficients(24*size, seed, True)
    primes = extra = powers = 0
    for k in range(size):
        n = 24*k+17
        factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
        value = direct(factors, seed, True)
        assert masked[n] == value % 29
        assert ordinary[n] == direct(factors, seed, False) % 29
        if gcd(n, seed) == 1:
            assert value == matched_value(factors, seed)
            assert (value % 29 == 1) == (len(factors) == 1)
        prime = bool(fmpz(n).is_prime())
        primes += prime
        if prime:
            assert masked[n] == ordinary[n] == 1
        elif gcd(n, seed) == 1:
            powers += int(masked[n] == 1)
            extra += int(ordinary[n] == 1)
    print("Series tests", size, "primes", primes,
          "extra coprime hits ordinary and masked", extra, powers)


def sign_controls():
    # At modulus 5 the first possible squarefree composite alias has five factors.
    ps = [17, 73, 97, 193, 241]
    n = prod(ps)
    assert n % 24 == 17
    factors = [(p, 1) for p in ps]
    counts = [0, 0]
    for target in product((1, -1), repeat=len(ps)):
        seed = 0
        for p, sign in zip(ps, target):
            a = next(i for i in range(1, p) if symbol(-i, p) == sign)
            seed += a*(n//p)*pow(n//p, -1, p)
        seed += n*((1-seed) % 4)
        assert seed % 4 == 1
        raw = direct(factors, seed, False)
        assert raw == matched_value(factors, seed)
        counts[0] += raw % 5 == 1
        counts[1] += raw % 29 == 1
    assert counts == [2, 0]

    # Check the first true modulus-29 alias without listing 2^29 divisors.
    primes = [17]+[p for p in range(73, 5000, 24) if fmpz(p).is_prime()][:28]
    assert len(primes) == 29 and prod(primes) % 24 == 17
    matching = [symbol(3, p) for p in primes]
    tests = [[1]*29, matching, [-1]*29, [1]+[-1]*28]
    for i in range(1, 29):
        signs = matching.copy()
        signs[i] *= -1
        tests.append(signs)
    assert len(set(map(tuple, tests))) == 32
    hits = 0
    for signs in tests:
        even, odd = 1, 0
        for p, sign in zip(primes, signs):
            if symbol(3, p) == 1:
                even, odd = even*(1+sign), odd*(1+sign)
            else:
                even, odd = even+sign*odd, odd+sign*even
        assert even == (1 << 28 if signs in tests[:2] else 0)
        hits += even % 29 == 1
    assert hits == 2
    print("Five-factor hits among 32 patterns mod 5, mod 29", counts,
          "29-factor hits among 32 chosen patterns", hits)


def forecast():
    assert next(k for k in range(1, 29) if pow(2, k, 29) == 1) == 28
    assert EXPONENT+28 < 2*EXPONENT
    low, high = arb(149)/10**9, arb(151)/10**9
    mean = CLEAN*high
    loss = mean**13/factorial(13)
    for k in range(2, 13):
        loss += mean**k*comb(k, 2)/(factorial(k)*(LIMIT-1))
    found = 1-(1-low)**CLEAN-loss
    risk = CLEAN*(arb(2)**-28+arb(2)**-64+arb(2)**-100)
    square = arb(CLEAN)/(7*LIMIT)
    assert risk < arb("0.02171")
    assert found-risk-square > arb("0.555")
    cost = 1000+arb("4.5")*CLEAN+2*2_256_001
    assert cost < 365*86400
    print("Whole-batch seed risk", float(risk), "modeled lower chances masked, ordinary",
          float(found-risk), float(found-risk-square), "conditional seconds", float(cost))


if __name__ == "__main__":
    start = process_time()
    series_controls()
    sign_controls()
    forecast()
    print("CPU seconds", round(process_time()-start, 3))
