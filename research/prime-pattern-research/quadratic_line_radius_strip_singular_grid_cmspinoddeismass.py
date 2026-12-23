"""Size-biased arithmetic of the three-selected positive integer count."""

from collections import Counter
from itertools import product
from math import floor, isqrt, log, log2

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import (
    coefficients, combined, factor,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddideal import ideal_half
from quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice import HEIGHT, K, U


def local_counts(p):
    """Count the actual four coordinates at one frozen nonzero Q."""
    roots = [u for u in range(p) if (u*u-2) % p == 0]
    extra = [u for u in range(p) if (u*u+3) % p == 0]
    count = Counter()
    for a, b, c, d in product(range(p), repeat=4):
        q, h = combined(a, b, c, d)
        if q % p == 1:
            count["given"] += 1
        if roots:
            t = 1+roots[0]
            u, v = (a+t*b) % p, (t*c-d) % p
            marked = (u+extra[0]*v) % p == 0 if extra else u == v == 0
            if marked:
                assert (q*(2+roots[0])+h*(1+roots[0])) % p == 0
                count["place"] += 1
                count["both"] += q % p == 1
        elif q % p == h % p == 0:
            count["either"] += 1
    assert count["given"] == p**3-p
    if roots:
        power = p if extra else p*p
        assert count["place"]*power == p**4
        assert count["both"]*power*(p+(1 if extra else -1)) == count["given"]*p
    else:
        assert count["either"] == 2*p*p-1
    print("Local residues", p, dict(count))


def lifts(p):
    modulus = p*p
    roots = [w for w in range(modulus) if (w*w+3) % modulus == 0]
    hist = Counter()
    for u, v in product(range(modulus), repeat=2):
        if roots:
            a, b = ((u+w*v) % modulus for w in roots)
            hist[a == 0, b == 0] += 1
        else:
            hist[u == v == 0, False] += 1
    if roots:
        assert hist[True, True] == 1 and hist[True, False] == modulus-1
    else:
        assert hist[True, False] == 1 and hist[False, False] == modulus**2-1
    print("Split-base lifts", p, sum(hist.values()))


def charges():
    width = 10_000_000
    assert 8+2+15_000_000+K//2-U+width < -402_760
    for m in range(1, 65):
        for e in range(1, 129):
            assert (e+1)**(m+1) <= 1 << (min(e, m)*(m+1)+e)
    for p in (5, 7, 11, 13, 17, 19, 23, 29):
        for e in range(1, 50):
            a = floor(e*log2(p))
            m = floor(a/log2(p))
            assert log2(e+1) <= min(e, m)+e*log2(p)/a
    assert 1+1/5+1/7+1/11 < 1.5
    sigma_cost = log((1+10*width*log(2))*1.5)
    tail = 4/6
    assert sigma_cost < 18.5
    upper = HEIGHT/width-1+(18.5*10/9+tail)*1.001
    assert upper < 54
    print("Cube margin, Euler leading, correction and total bits",
          U-8-2-15_000_000-K//2-width, sigma_cost, tail, upper)


def small_support():
    groups = factor(127)
    for lo, hi in ((2, 64), (66, 256)):
        total = occupied = points = 0
        weighted = 0.
        for y in range(lo, hi+1, 2):
            if y % 3 == 0:
                continue
            answer, _, _ = coefficients(groups, y)
            radius = isqrt(2*y*y)
            for x in range(1-4*((radius+1)//4), radius+1, 4):
                if x % 3 == 0:
                    continue
                amount = answer[(x-1)//4]
                divisor, _ = ideal_half(x, y)
                assert 0 <= amount <= divisor
                if amount:
                    occupied += 1
                    weighted += amount*log2(amount)
                total += amount
                points += 1
        implied = total*2**(-weighted/total)
        assert occupied >= implied
        print("Centers, positions, represented, lower, weighted bits",
              lo, hi, points, occupied, implied, weighted/total)


if __name__ == "__main__":
    charges()
    for prime in (5, 7, 11, 17):
        local_counts(prime)
    for prime in (7, 17):
        lifts(prime)
    small_support()
