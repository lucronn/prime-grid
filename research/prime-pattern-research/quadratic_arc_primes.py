"""Finite norm-sieve checks for predicting only prime-bearing angular cells."""

from fractions import Fraction as Q
from itertools import product
from math import comb, gcd, prod

from probe import LO
from quadratic_gaussian import bilinear
from quadratic_reverse import norm
from quadratic_single_bounds import LIVE, N
from quadratic_support import exp_interval
from structure import primes_through


CHARACTERS = ((0, 1, 0, -1, 0, 1, 0, -1),
              (0, 1, 0, -1, 0, -1, 0, 1),
              (0, 1, 0, 1, 0, -1, 0, -1))


def density(p):
    if p % 8 == 1:
        return 1-Q(p-1, p)**4
    return 1-Q(p*p-1, p*p)**2


def local():
    checks = 0
    for p in (3, 5, 7, 17):
        zeros = 0
        for point in product(range(p), repeat=4):
            zeros += (norm(point)**2-2*bilinear(point)**2) % p == 0
        assert zeros == density(p)*p**4
        checks += p**4
    for character in CHARACTERS:
        for start, length in product(range(8), repeat=2):
            assert abs(sum(character[(start+i) % 8] for i in range(length))) <= 2
    print("Local norm tests, character intervals", checks, 3*64)


def convolution(limit):
    values = [int(i == 1) for i in range(limit+1)]
    for character in CHARACTERS:
        updated = [0]*(limit+1)
        for a in range(1, limit+1, 2):
            for b in range(1, limit//a+1, 2):
                updated[a*b] += values[a]*character[b % 8]
        values = updated
    total = 0
    for j in range(1, limit+1):
        total += values[j]
        assert abs(total)**3 <= 24**3*j*j
    counts = [0]*(limit+1)
    for d in range(1, limit+1, 2):
        for j in range(d, limit+1, 2*d):
            counts[j] += values[d]
    expected = [1]*(limit+1)
    for p in primes_through(limit)[1:]:
        for j in range(p, limit+1, 2*p):
            exponent = 1
            residual = j//p
            while residual % p == 0:
                residual //= p
                exponent += 1
            if p % 8 == 1:
                expected[j] *= comb(exponent+3, 3)
            else:
                expected[j] *= 0 if exponent % 2 else exponent//2+1
    assert counts[1::2] == expected[1::2]
    print("Partial sums and Euler coefficients", limit, len(counts[1::2]))


def square_checks():
    primes = (3, 5, 7, 17, 23, 41)
    checks = 0
    for cutoff in (41, 127, 501):
        mass, odds, mu = {1: Q(1)}, {1: Q(1)}, {1: 1}
        for p in primes:
            a = density(p)
            for d in list(mass):
                if d*p <= cutoff:
                    mass[d*p] = mass[d]*a
                    odds[d*p] = odds[d]*a/(1-a)
                    mu[d*p] = -mu[d]
        total = sum(odds.values())
        weights = {d: mu[d]*sum(odds[e] for e in odds if e % d == 0)/(total*mass[d])
                   for d in odds}
        assert weights[1] == max(map(abs, weights.values())) == 1
        assert sum(weights[d]*weights[e]*mass[d]*mass[e]/mass[gcd(d, e)]
                   for d, e in product(weights, repeat=2)) == 1/total
        absolute = sum(mass[d]*mass[e]/mass[gcd(d, e)] for d, e in product(weights, repeat=2))
        assert absolute <= prod(1+3*density(p) for p in primes)
        for mask in range(1 << len(primes)):
            divisor = prod(p for i, p in enumerate(primes) if mask & (1 << i))
            square = sum(w for d, w in weights.items() if divisor % d == 0)**2
            assert square >= int(mask == 0)
            checks += 1
    print("Selberg square majorants", checks)


def bounds():
    # Bounds on L(1,chi) and the class-one product from quadratic_support.
    half_product = Q(785*623*1110, 2*1000**3)
    assert half_product > Q(27, 100)
    part1 = exp_interval(Q(853_520_605_535, 10**12)+Q(84, 10**6))[1]
    overhead = (Q(1234, 1000)*part1)**2
    assert 1+600_000*Q(694, 1000) < 2**19
    for bits, pair_cost, error, missing in ((480_000, 960_000, -28_199, 12),
                                            (600_000, 36*19, -27_515, 11)):
        assert bits < 2*N-27
        level = 100_401+100_025+25*129+2*bits
        terms = pair_cost+25*129+8
        assert Q((level-703_651+1)*16, 15)+Q(16, 225) < 2**20
        assert -6_046_256+120+4*level+terms+400_100 == error
        normalization = (half_product*bits*LO-288)/overhead
        per_slot = Q(100004, 100000)*(1+Q(1, 2**80))/normalization
        upper = per_slot*LIVE/2**missing
        assert Q(1, 4) < upper < Q(1, 2)
        if missing == 12:
            assert upper < Q(32, 100)
        print("Bits, Euler overhead, G lower, per slot per unit area, missing bits, cap and one less",
              bits, float(overhead), float(normalization), float(per_slot), missing,
              float(upper), float(2*upper))


if __name__ == "__main__":
    bounds()
    local()
    convolution(4096)
    square_checks()

