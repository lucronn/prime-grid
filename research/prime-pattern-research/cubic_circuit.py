"""Finite checks for the cubic character, digit observations and cost threshold."""

from collections import Counter
from cmath import exp
from fractions import Fraction as Q
from math import log, pi, sqrt

from character import jacobi
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS
from structure import primes_through


def fourier(p, roots, counts):
    """Use running Fourier sums for all thresholds, and direct sums for bits."""
    sums = [0j]*p
    for x in range(p):
        assert sum(map(abs, sums))/p <= 2+log(p)
        counts["thresholds"] += 1
        for t in range(p):
            sums[t] += roots[t*x % p]
            assert (t-x) % p-t+x == p*int(x > t)
            counts["comparisons"] += 1
    assert sum(map(abs, sums))/p <= 2+log(p)
    counts["thresholds"] += 1
    for bit in range(p.bit_length()):
        ones = [x for x in range(p) if x >> bit & 1]
        l1 = sum(abs(sum(roots[t*x % p] for x in ones)) for t in range(p))/p
        assert l1 <= (3+log(2*p))**2
        counts["bits"] += 1


def mixed(p, phases, counts):
    omega = exp(2j*pi/3)
    generator = next(x for x in range(2, p) if pow(x, (p-1)//3, p) != 1)
    symbols = {pow(generator, k*(p-1)//3, p): omega**k for k in range(3)}
    character = [0]+[symbols[pow(x, (p-1)//3, p)] for x in range(1, p)]
    assert abs(sum(character)) < 1e-10
    signs = [jacobi(x, p) for x in range(p)]
    for factors in [(), (0, 1), (1, 2)]+[(a,)*j for a in (0, 1) for j in range(1, 7)]:
        values = character.copy()
        for a in factors:
            values = [z*signs[x-a] for x, z in enumerate(values)]
        for phase in ("constant", "linear", "inverse", "translated"):
            total = 0j
            for x in range(1, p):
                if phase == "constant":
                    exponent = 0
                elif phase == "linear":
                    exponent = x
                else:
                    denominator = x-int(phase == "translated")
                    if not denominator:
                        continue
                    exponent = pow(denominator, -1, p)
                total += values[x]*phases[exponent]
            # At most this many deleted sites plus one simple pole's Swan term.
            assert abs(total) <= (len(set(factors))+2)*sqrt(p)+1e-10
            counts["mixed sums"] += 1


def threshold():
    # log(2p) < 0.7(n+29), log_2(p) > n-1. Bound path count times l1.
    assert 3+Q(7, 10)*(N_BITS+29) < 2**28
    assert 4+Q(21, 20)*(N_BITS+29) < 2**29
    budget = 166_096_192
    assert budget+2 < 2**28
    assert 2*(budget+2**64+1) < 2**66
    # p-1 >= p/2. Add the two error bounds in log2 units by rounding upward.
    small = 1+66+budget-(N_BITS-1)
    mixed_loss = 1+2+28+budget-(N_BITS-1)//2
    assert max(small, mixed_loss)+1 <= -179
    parity = Q(86179, 100000)
    print("log2 bounds", small, mixed_loss, "products fitting", parity//SQUARE_SECONDS,
          "days for product-only threshold", float(budget*SQUARE_SECONDS/86400))


if __name__ == "__main__":
    counts = Counter()
    for p in primes_through(127):
        phases = [exp(2j*pi*t/p) for t in range(p)]
        fourier(p, phases, counts)
        if p % 3 == 1:
            mixed(p, phases, counts)
    print("finite controls", dict(counts))
    threshold()
