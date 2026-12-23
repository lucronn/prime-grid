"""Maximize the count of primes p with p−1 dividing T in the viewer range.

For even T=2n each odd prime comes from a divisor d of n via p=2d+1.
Odd T contributes only p=2. A witnessed count of 350 odd primes lets
us skip all n with fewer than 350 divisors, while retaining every tie.
"""
from math import isqrt, prod
from time import process_time

from flint import ctx, fmpz


LIMIT = 536_838_144
BOUND = LIMIT//2
WITNESS = ((2, 4), (3, 3), (5, 2), (7, 1), (11, 1), (13, 1), (17, 1))


def divisors(factors):
    result = [1]
    for p, exponent in factors:
        powers = [p**k for k in range(1, exponent+1)]
        result += [d*power for power in powers for d in result]
    return result


def trial_prime(n):
    """Independent check for the starting witness and the tiny prime list."""
    if n % 2 == 0:
        return n == 2
    return n > 1 and all(n % d for d in range(3, isqrt(n)+1, 2))


def shapes(primes, threshold, shape=(), value=1, count=1):
    """Descending exponents on the smallest primes minimize the product."""
    if count >= threshold:
        yield shape
    p = primes[len(shape)]
    largest = shape[-1] if shape else BOUND.bit_length()-1
    for exponent in range(1, largest+1):
        value *= p
        if value > BOUND:
            break
        yield from shapes(primes, threshold, shape+(exponent,), value, count*(exponent+1))


def assignments(primes, shape, start=0, value=1, factors=()):
    """Assign the exponent multiset to increasing primes, skipping duplicates."""
    if not shape:
        yield value, factors
        return
    for pos, exponent in enumerate(shape):
        if pos and shape[pos-1] == exponent:
            continue
        rest = shape[:pos]+shape[pos+1:]
        for i in range(start, len(primes)-len(rest)):
            p = primes[i]
            partial = value*p**exponent
            # The cheapest completion grows monotonically as p increases.
            tail = prod(primes[i+1+j]**power for j, power in enumerate(rest))
            if partial*tail > BOUND:
                break
            yield from assignments(primes, rest, i+1, partial, factors+((p, exponent),))


def check():
    started = process_time()
    witness = prod(p**e for p, e in WITNESS)
    threshold = sum(trial_prime(2*d+1) for d in divisors(WITNESS))
    assert witness <= BOUND and threshold == 350

    # For any prime p dividing an eligible n, u=n/p satisfies
    # threshold <= tau(n) <= 2 tau(u) <= 4 sqrt(u).
    prime_limit = 16*BOUND//threshold**2
    primes = [p for p in range(2, prime_limit+1) if trial_prime(p)]
    assert len(primes) > BOUND.bit_length()
    cache = bytearray(1 << 23)

    def contributes(d):
        # Zero means unseen. Larger divisors have little reuse across inputs.
        if d >= len(cache):
            return int(fmpz(2*d+1).is_prime())
        if not cache[d]:
            cache[d] = 1+int(fmpz(2*d+1).is_prime())
        return cache[d]-1

    best = threshold
    winners = []
    profiles = tested = 0
    for shape in shapes(primes, threshold):
        profiles += 1
        for n, factors in assignments(primes, shape):
            hits = sum(map(contributes, divisors(factors)))
            tested += 1
            if hits > best:
                best = hits
                winners.clear()
            if hits == best:
                winners.append(2*n)
    print("Exponent profiles, eligible even steps", profiles, tested)
    print("Maximum including 2, all maximizing T", best+1, sorted(winners))
    print("CPU seconds", process_time()-started)
    assert (profiles, tested) == (290, 72_666)
    assert best+1 == 351 and winners == [367_567_200]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    check()
