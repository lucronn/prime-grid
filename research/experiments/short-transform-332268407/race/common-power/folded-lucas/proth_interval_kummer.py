"""One weighted binomial coefficient modulo a power of three."""

from fractions import Fraction
from math import comb, gcd, isqrt, lcm
from random import Random
from time import process_time

from flint import fmpz, nmod_poly
import numpy as np

from grid_proth_diagonal import refined_mask
from proth_binary_interval import COUNT, offset


FIELD = 8_388_617
RADIX = 3*FIELD
CHECK = 41
SEED_PRIME = 2**160 - 47
SEED_U = 2**158 + 129


def unit_product(c, length, r):
    """Product of c+3j for j=0..length-1 by a truncated Newton expansion."""
    modulus = 3**r
    step = 3*pow(c, -1, modulus)
    previous, current = 1, 0
    total, choose = 1, length
    for k in range(1, min(length, 2*r-2)):
        previous, current = current, step*k*(current + previous) % modulus
        choose = choose*(length-k)//(k+1)
        total = (total + current*choose) % modulus
    return total*pow(c, length, modulus) % modulus


def normalizer(t, r):
    """(-1)^t binom(3^(r-1)-1,t) mod 3^r without a long factorial."""
    modulus = 3**r
    value = 1
    for a in range(r-1, 0, -1):
        for c in (1, 2):
            length = (t+3-c)//3
            top = unit_product(c - 3**a, length, r)
            bottom = unit_product(c, length, r)
            value = value*top*pow(bottom, -1, modulus) % modulus
        t //= 3
    return value


def binomial(n, k, r):
    """Integer binomial by the valuation and unit portions of three factorials."""
    if n < k:
        return 0
    modulus = 3**r

    def factorial(v):
        power, unit = 0, 1
        while v:
            blocks, rest = divmod(v, modulus)
            if blocks % 2:
                unit = -unit
            for c in (1, 2):
                length = (rest + 3 - c)//3
                unit = unit*unit_product(c, length, r) % modulus
            v //= 3
            power += v
        return unit, power

    top, a = factorial(n)
    left, b = factorial(k)
    right, c = factorial(n-k)
    valuation = a-b-c
    if valuation >= r:
        return 0
    return 3**valuation*top*pow(left*right, -1, modulus) % modulus


def terminal(n, t, exponent, r, check):
    """Exact short factorial calculation. The modular power is still needed."""
    s = check+r-1
    scale = 3**(r-1)
    h = t*pow(3, r-1-exponent, n) % n
    precision = 3**(s+2*r-2)
    top = -(h+scale*t)*pow(n, -1, precision) % precision
    return binomial(top, (3**s-1)*scale, r)


def weight(i, r):
    x = i+1
    tag = x + RADIX*(x*x % FIELD) + RADIX**2*(x**3 % FIELD)
    return tag if r == 47 else 1 + 3**15*tag


def decode(coefficient, unit, r):
    """Return the labels, or the exact count with None when further splits are needed."""
    assert r in (47, 62)
    value = coefficient*pow(unit, -1, 3**r) % 3**r
    count = None
    if r == 62:
        value, count = divmod(value, 3**15)
        if count > 3:
            return count, None
    high, s1 = divmod(value, RADIX)
    s3, s2 = divmod(high, RADIX)
    e2 = (s1*s1 - s2)*pow(2, -1, FIELD) % FIELD
    e3 = (s3 - s1*s2 + e2*s1)*pow(3, -1, FIELD) % FIELD
    roots = nmod_poly([-e3 % FIELD, e2, -s1 % FIELD, 1], FIELD).roots()
    labels = sorted(int(x)-1 for x, _ in roots if x)
    if (any(i >= COUNT for i in labels) or
            count is not None and count != len(labels) or
            sum(weight(i, 47) for i in labels) != value):
        raise ValueError("Inconsistent power sums")
    return len(labels), labels


def small_checks():
    tested = 0
    for r in range(1, 8):
        for t in range(3**(r-1)):
            assert normalizer(t, r) == (-1)**t*comb(3**(r-1)-1, t) % 3**r
            tested += 1
    for r in range(1, 5):
        for n in range(65):
            for k in range(n+1):
                assert binomial(n, k, r) == comb(n, k) % 3**r
    print("Normalizer, ordinary binomial checks", tested, 4*65*66//2)
    cases = primes = forced = unforced = 0
    for y, labels in [(320, [5]), (800, [5]), (1280, [5]), (1760, [5, 11])]:
        exponent = y//2
        block = 3**exponent
        for a in labels:
            n = y//a+1
            prime = all(n % j for j in range(2, isqrt(n)+1))
            assert prime == (block % n == n-1)
            assert prime or gcd(block+1, n) == 1
            for r in (2, 3):
                if n < 2*7*3**(r-1):
                    continue
                for u in range(1, 7):
                    t = n*u//7
                    h = t*pow(block, -1, n) % n
                    for check in (1, 2, 3, 4):
                        s = check+r-1
                        precision = 3**(exponent+s+r+2)
                        alpha = -t*(1+block)*pow(n, -1, precision) % precision
                        value = binomial(alpha, (3**s-1)*block, r)
                        assert value == terminal(n, t, exponent, r, check)
                        cases += 1
                        if prime:
                            assert value == normalizer(3**(r-1)*u//7, r)
                            primes += 1
                        elif (t+h-n) % 3**check:
                            assert value == 0
                            forced += 1
                        elif value:
                            unforced += 1
    print("Full versus short, prime, forced zero, unforced nonzero", cases, primes, forced, unforced)


def controls(r, unit):
    # Scaled Proth interval. Evaluate every coefficient, including the composites.
    labels = range(8)
    y = lcm(*(offset(i) for i in labels))**2 << 277
    total, primes = 0, []
    for i in labels:
        n = y//offset(i)+1
        assert n > 2*SEED_PRIME*3**(r-1)
        prime = bool(fmpz(n).is_prime())
        assert prime == (pow(3, (n-1)//2, n) == n-1)
        if prime:
            primes.append(i)
        value = terminal(n, n*SEED_U//SEED_PRIME, y//2, r, CHECK)
        assert value == (unit if prime else 0)
        total = (total + weight(i, r)*value) % 3**r
    assert decode(total, unit, r) == (2, primes) and primes == [1, 6]
    print("Scaled Y bits, precision, residue, decoded labels", y.bit_length(), r, total, primes)


def bounds(size):
    assert fmpz(FIELD).is_prime() and FIELD > COUNT and RADIX**3 < 3**47
    assert size < 3**15 and fmpz(SEED_PRIME).is_prime()
    population = (Fraction(2**160*1000, 160*694)
                  - Fraction(125506*2**159*1000, 100000*159*693))
    assert population > 3*10**45
    eta = Fraction(115*((332192842+161)//159), 3*10**45) + Fraction(2, 2**159-1)
    bound = size*(Fraction(2, 3**CHECK) + Fraction(1, 2**256) + (3+332192842)*eta)
    assert bound < Fraction(406, 10**15)
    print("Labels, false contribution bound", size, float(bound))


def replay():
    live = refined_mask()
    assert int(live.sum()) == 7_382_624
    bounds(int(live.sum()))
    small_checks()
    rng = Random(9182)
    available = np.flatnonzero(live)
    for r in (47, 62):
        t = 3**(r-1)*SEED_U//SEED_PRIME
        start = process_time()
        unit = normalizer(t, r)
        print("Precision, normalizer, CPU seconds", r, unit, round(process_time()-start, 4))
        assert unit % 3 == 1
        controls(r, unit)
        for case in range(1000):
            count = case % (4 if r == 47 else 8)
            labels = sorted(int(available[i]) for i in rng.sample(range(len(available)), count))
            total = unit * sum(weight(i, r) for i in labels) % 3**r
            assert decode(total, unit, r) == (count, labels if count <= 3 else None)
        print("Synthetic decodes", 1000)


if __name__ == "__main__":
    replay()
