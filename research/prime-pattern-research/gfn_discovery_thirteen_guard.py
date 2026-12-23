"""Uniform guard for mixed-radix squares on the 2,3,5,7 exponent strip."""

from math import gcd, prod
from random import Random

import numpy as np
from flint import arb, ctx

from gfn_discovery_smooth_quadratic_cost import FIELDS, H, R
from gfn_discovery_smooth_twist import D_RAD, HEIGHT, K, LOW, bounds


PRIMES = (2, 3, 5, 7)
M = R*H
Q = prod(FIELDS[:13])
LIMIT = 3200


def mean(x):
    return x.expm1()/x


def pair_bound(p, q):
    weight = arb(p*q).log()/arb(210).log()
    a, b = 2*arb(p).log()/weight, 2*arb(q).log()/weight
    # With unequal coprime speeds at least one argument is reduced by >=2.
    def integral(u, v):
        return mean(a)*mean(b)*mean(u+v)/(mean(u)*mean(v))

    worst = max(integral(a/2, b), integral(a, b/2))
    jumps = arb(636)*210**2/R
    assert worst+jumps < LIMIT
    print("Pair, continuous ceiling, grid ceiling", p, q, float(worst), float(worst+jumps))
    return weight*(worst+jumps)


def guard():
    ceiling = pair_bound(2, 3)+pair_bound(5, 7)
    assert HEIGHT < 636 << K and ceiling < LIMIT
    beta = arb(9)/16

    def allowed(bits):
        return arb(99)*Q/(100*M*beta**2*arb(2)**(arb(2*bits)/M))

    room = allowed(HEIGHT)
    assert room > LIMIT and room/FIELDS[12] < 1
    # Each exponent is <636, hence each gcd with R is <636.
    old_lower = arb(D_RAD)**(1-arb(636)/R)
    minimum_radix = arb(2)**(arb(LOW)/M)/D_RAD
    assert minimum_radix > 2**161
    old_rounded = old_lower*(1-1/(beta*minimum_radix))**2
    assert old_rounded > allowed(LOW)/arb(".99")
    print("Combined, threshold, spare bits using 3200", float(ceiling), float(room),
          float((room/LIMIT).log()/arb(2).log()))
    print("Old row lower, maximum at Q", float(old_rounded), float(allowed(LOW)/arb(".99")))


def moment(exponents):
    # Independent diagnostic in original index order. Only the interval bound
    # above is used to certify the large family.
    i = np.arange(R, dtype=np.int64)
    log_height = np.zeros(R, dtype=np.float64)
    for p, e in zip(PRIMES, exponents, strict=True):
        residue = (-(e << (K-2))*i) % R
        log_height += np.log(p)*residue/R
    return np.exp(2*log_height).mean()


def examples():
    lo, hi = bounds(K-1)
    rng = Random(20261221989)
    rows = [(1, 2, 1, 2), (2, 1, 2, 1), (3, 6, 10, 5), (635, 1, 1, 2)]
    while len(rows) < 12:
        e, f, g = rng.randrange(1, 395), rng.randrange(1, 270), rng.randrange(1, 224)
        odd = 3**e*5**f*7**g
        u = ((lo-1)//odd).bit_length()
        if u and u != e and f != g and gcd(u, e, f, g) == 1:
            assert lo <= odd << u < hi
            rows.append((u, e, f, g))
    values = [moment(row) for row in rows]
    equal = moment((1, 1, 1, 1))
    assert max(values) < LIMIT and equal > 3424
    print("Samples, range, equal-speed control", len(rows), min(values), max(values), equal)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable interval checks")
    with ctx.workprec(180):
        guard()
    examples()
