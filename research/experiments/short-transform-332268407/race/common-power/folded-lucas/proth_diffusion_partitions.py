"""Nonzero Euler partitions at exact tag and x degrees, with all factors present."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import isqrt
from time import process_time

from flint import fmpz

from proth_diffusion_digits import enumerate_active
from proth_eta import EXPONENT


def squarefree(n):
    return bool(fmpz(n).moebius_mu())


def check_partition(m, degrees, parts, t):
    """Count actual placements of the prescribed distinct Euler parts as integers."""
    size = 29 << (m-3)
    assert all(j % 2 and squarefree(j) for j in parts)
    assert len(set(parts)) == len(parts)
    assert sum(parts) == size-2-23*t > 21 << (m-3)
    residuals = Counter({size: 1})
    minimum = sum(parts)
    for j in sorted(parts, reverse=True):
        minimum -= j
        following = Counter()
        for rest, ways in residuals.items():
            for degree in degrees:
                if rest-j*degree < minimum+2:
                    break
                following[rest-j*degree] += ways
        residuals = following
    count = sum(residuals[1 << s] for s in range(1, size.bit_length(), 2))
    assert count == 1


def triples(m, degrees):
    size = 29 << (m-3)
    count = 0
    for t in range(size//128+1, (size+95)//96):
        q = size-3-24*t
        if t % 8 == 5 and squarefree(t) and squarefree(q):
            check_partition(m, degrees, [1, t, q], t)
            count += 1
    return count


def odd_squarefree(lo, hi):
    return [j for j in range(lo+1, hi) if j % 2 and squarefree(j)]


def split_parts(m, degrees):
    D = 1 << ((m-3)//2)
    ts = [j for j in odd_squarefree(D, 2*D) if j % 8 == 5]
    optional = odd_squarefree(3*D, 4*D)
    B = odd_squarefree(2*D*D, 3*D*D)[0]
    choices = odd_squarefree(4*D*D, 5*D*D)
    # Use every even subset of the first eight eligible optional parts.
    count = 0
    for t in ts:
        for n in range(0, 9, 2):
            for selected in combinations(optional[:8], n):
                rest = 29*D*D-3-24*t-sum(selected)-B
                C = next(j for j in choices if squarefree(rest-j))
                parts = [1, t, B, C, rest-C, *selected]
                check_partition(m, degrees, parts, t)
                count += 1
    assert count == 128*len(ts)
    return len(ts), len(optional), count


def bounds():
    # sum_{j odd >= 3} 1/j^2 = pi^2/8 - 1 < 23/98.
    loss = Fraction(22, 7)**2 / 8-1
    assert loss == Fraction(23, 98)
    D = 1 << 20
    size = 29*D*D
    # At and above this D the linear or quadratic main terms dominate all errors.
    assert Fraction(size, 384*8)*(1-2*loss) - 1 - 12*D > Fraction(size, 6144)
    assert Fraction(29, 6144) > Fraction(1, 256)
    assert Fraction(D, 8)*(1-loss)-1-2*isqrt(D) > Fraction(D, 16)
    assert Fraction(D, 2)*(1-loss)-1-2*isqrt(D) > Fraction(D, 4)
    assert Fraction(D*D, 2)*(1-2*loss)-1-12*D > 0
    assert EXPONENT % 2 and (EXPONENT-3)//2 >= 20
    print("Log2 lower bounds, triples, split tags, optional exponent",
          EXPONENT-11, (EXPONENT-3)//2-4, (EXPONENT-3)//2-2)


if __name__ == "__main__":
    started = process_time()
    bounds()
    for m in range(11, 20, 2):
        degrees = sorted(d << (3*(d.bit_count()-1)) for d in enumerate_active(m+1))
        print("m and triple checks", m, triples(m, degrees))
        if m in (15, 17):
            print("split tags, optional pool and checked partitions", split_parts(m, degrees))
    print("CPU seconds", round(process_time()-started, 6))
