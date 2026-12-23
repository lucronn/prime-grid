"""Inert TF28 block, Frobenius cube witnesses and matched low-cost controls."""

from collections import Counter
from fractions import Fraction as Q
from math import ceil, expm1, gcd, log, log1p
from random import Random

from bank_prefix import supply
from binary_rank import timed
from binomial_bounds import RATE
from cubic_resolvent import norm, product_eis
from cubic_sign_price import PAIR_ERROR, PROOF
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS
from eta import BOUND
from probe import YEAR
from signed_price import geometric
from signed_root import run_controls
from structure import primes_through


POPULATION = 2_590_181+2_588_951
ROUNDS = 20
ONE = (1, 0)
OMEGA = (0, 1)


def multiply(x, y, n):
    a, b = product_eis(x, y)
    return a % n, b % n


def conjugate(x, n):
    a, b = x
    return (a-b) % n, -b % n


def inverse(x, n):
    return multiply(conjugate(x, n), (pow(norm(x), -1, n), 0), n)


def power(x, exponent, n, counts):
    if exponent < 0:
        exponent = -exponent
        x = inverse(x, n)
    result = ONE
    for bit in bin(exponent)[2:]:
        result = multiply(result, result, n)
        counts["squares"] += 1
        if bit == "1":
            result = multiply(result, x, n)
            counts["multiplies"] += 1
    return result


def cube(x, n):
    return multiply(multiply(x, x, n), x, n)


def propose(x, n, projected, counts):
    """Return the input to be corrected and a root proposal using one short-form power."""
    m = (n+1)//3
    sign = 1 if m % 3 == 2 else -1
    t = (1+sign*m)//3
    assert 3*t == 1+sign*m
    bar = conjugate(x, n)
    if projected:
        z = multiply(x, inverse(bar, n), n)
        return z, power(z, t, n, counts)
    # At a prime, bar=x^n. 3*((1+sign)+(n-1-3*sign)*t)=1+sign*m*(n-1).
    square = multiply(x, x, n)
    if sign == 1:
        base = multiply(bar, inverse(multiply(square, square, n), n), n)
        return x, multiply(square, power(base, t, n, counts), n)
    return x, power(multiply(bar, square, n), t, n, counts)


def correction(root, x, n):
    check = cube(root, n)
    for s in range(3):
        if check == x:
            return s
        x = multiply(x, OMEGA, n)
    return None


def passes(n, x, projected, counts):
    if x == (0, 0):
        counts["zero"] += 1
        return True
    if gcd(norm(x), n) != 1:
        counts["singular"] += 1
        return False
    arg, root = propose(x, n, projected, counts)
    return correction(root, arg, n) is not None


def inert_pool():
    small = primes_through(64)
    cases = {}
    for n in (7, 9, 11):
        for k in range(1, 65):
            if k % 9 not in (3, 6):
                continue
            value = (k << n)-1
            if all(value % q for q in small):
                cases.setdefault(value, (n, k))
    return cases


def controls():
    times = Counter()
    with timed(times, "pool"):
        cases = inert_pool()
    with timed(times, "extra"):
        trial = primes_through(997)
    with timed(times, "words"):
        rng = Random(20261217)
        words = [(rng.getrandbits(164), rng.getrandbits(164)) for _ in range(ROUNDS)]
    run_controls(cases, "uniform", lambda n, counts: True, times["pool"])
    run_controls(cases, "TF997", lambda n, counts: all(n == q or n % q for q in trial),
                 times["pool"]+times["extra"])
    for projected in (False, True):
        def keep(n, counts):
            for i, (a, b) in enumerate(words):
                counts["attempts"] += 1
                if not passes(n, (a % n, b % n), projected, counts):
                    counts[f"failure {i+1}"] += 1
                    return False
            return True
        run_controls(cases, "torus" if projected else "full", keep, times["pool"]+times["words"])


def budget():
    h = POPULATION
    chance = supply(h)
    trials = ceil(log(0.5)/log1p(-float(RATE)))
    assert trials <= h
    print("supply, mean, moment floor, median trials, years", h, float(h*RATE), float(chance),
          trials, float((trials+1)*PROOF/(YEAR*86400)))
    for width in (0, Q(1, 4), Q(1, 2), 1):
        value = sum(-expm1(h*log1p(-float(RATE*(1+s*width)))) for s in (-1, 1))/2
        print("relative half-width and independent mixture", float(width), value)
    # Two shared words per round. Marginal and pair total variation are at most delta.
    delta = 2*ROUNDS*PAIR_ERROR
    rate = Q(1, 3)+Q(1, BOUND**2)
    mean, second = geometric(rate, ROUNDS)
    cap = Q(151, 100)
    slack = h*(cap-mean-ROUNDS*delta)-ROUNDS
    # Each counted composite requires at least one call. Bound its second moment from above.
    variance = h*(second-1+ROUNDS**2*delta)+3*h*h*ROUNDS**2*delta
    over = variance/(variance+slack**2)
    false = h*(rate**ROUNDS+delta)
    lower = chance-over-false
    assert slack > 0 and lower > Q(1, 2)
    print("rate, mean, cap, overrun, false, lower", *map(float, (rate, mean, cap, over, false, lower)))
    print("shared bytes", 2*ROUNDS*((2*(N_BITS+28)+128+7)//8))
    for ratio in (1, 2, 3):
        room = (YEAR-76)*86400-2*ratio*PROOF-h*Q(1, 1000)
        seconds = room/(h*cap)
        print("relative cost, seconds per draw, scalar product slots", ratio, float(seconds),
              int(seconds/(ratio*SQUARE_SECONDS)))
    for k in (3, 6, BOUND-4, BOUND-1):
        assert k % 9 in (3, 6)
        # |t| = |1 +/- (k/3) 2^n| / 3. Bound its bit length with a 10-bit prefix.
        top = (k//3) << 10
        left, right = (top-1)//3, (top+1)//3
        assert left.bit_length() == right.bit_length()
        print("raw k, power bits", k, N_BITS-10+left.bit_length())
    print("optimistic power days at one scalar square per step",
          float((N_BITS-2)*SQUARE_SECONDS/86400))


if __name__ == "__main__":
    controls()
    budget()
