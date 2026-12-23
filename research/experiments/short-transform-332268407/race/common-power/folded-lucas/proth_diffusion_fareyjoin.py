"""Group the z-oriented row intervals over all common odd scale factors."""

from collections import Counter
from functools import cache
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareycap import at_infinity, evaluate
from proth_diffusion_fareywall import HEIGHTS, level_nodes


@cache
def solutions(c, n):
    return tuple(x for x in range(n) if (x*x-c) % n == 0)


def valuation(x, q):
    exponent = 0
    while x % q == 0:
        exponent += 1
        x //= q
    return exponent


def choices(q, e, w):
    """The multiplicities at q^r, including the option r=0."""
    yield 1, 1
    if q % 4 != 1:
        return
    z = min(valuation(w, q), e//2)
    for r in range(1, e-z+1):
        yield q**r, 2 if r <= z else 1


def scales(norm, w, maximum):
    """All g up to maximum with positive integer multiplicity, using only the trace norm."""
    result = [(1, 1)]
    if maximum < 5:
        return result
    for q, e in fmpz(norm).factor():
        if q % 4 != 1 or q > maximum:
            continue
        local = list(choices(int(q), int(e), w))
        result = [(g*d, m*t) for g, m in result for d, t in local if g*d <= maximum]
    return result


def grouped(level, k):
    """Visit each primitive interval once, then restore all allowed scales."""
    P = 1 << level
    result = Counter()
    for a in range(1, P, 2):
        if not solutions(-1, a):
            continue
        for p in HEIGHTS:
            for j in range(k):
                lower = 1 << (level+j)
                upper = a << (k-j)
                bound = isqrt(p*upper*upper-1)//lower
                if bound == 0:
                    break
                for b in range(1, bound+1, 2):
                    if gcd(a, b) > 1:
                        continue
                    alpha = b*lower
                    height = p*upper*upper-alpha*alpha
                    for u in solutions(-1, a):
                        # Each positive w fixes the primitive root u uniquely mod a.
                        start = alpha*u % a
                        if start % 2 == 0:
                            start += a
                        for w in range(start, isqrt(height-1)+1, 2*a):
                            rho, rem = divmod(w*w-height, a*b)
                            if rem or rho % 32 not in (1, 31):
                                continue
                            norm = rho*rho+(p << (2*(level+k+1)))
                            for g, multiplicity in scales(norm, w, P//a):
                                if g*a > 1:
                                    result[p, j, a, b, w, g] = multiplicity
    return result


def direct(level, k):
    """Independent signed row enumeration before identifying any common scales."""
    P, K = 1 << level, 1 << k
    result = Counter()
    for x, y, z in level_nodes(level)[1:]:
        D = x+y
        if D > P:
            continue
        for p in HEIGHTS:
            sq = p*K*K
            for C in range(1, isqrt(sq*D*D-1)//P+1):
                radius = isqrt(sq*D*D-C*C*P*P-1)
                for s in range(-((radius+C*y)//D), (radius-C*y)//D+1):
                    A, rem = divmod(s*s-sq, C)
                    if rem:
                        continue
                    B = A+C+2*s
                    rho = A*x+B*y+C*z
                    assert rho < 0
                    if rho % 32 not in (1, 31):
                        continue
                    j = valuation(C, 2)//2
                    n = C >> (2*j)
                    g = gcd(n, D)
                    w, rem = divmod(abs(C*y+s*D), g << j)
                    assert w % 2 and not rem and n % 2
                    result[p, j, D//g, n//g, w, g] += 1
    return result


def check_levels():
    comparisons = terms = repeated = 0
    for level, k in ((5, 3), (6, 4), (7, 5), (8, 5), (9, 4), (10, 3)):
        expected = direct(level, k)
        actual = grouped(level, k)
        assert actual == expected
        nodes = level_nodes(level)[1:]
        baseline = sum(at_infinity(x+y, y, k) for x, y, z in nodes if x+y <= (1 << level))
        combined = sum(evaluate("z", x+y, y, level, k) for x, y, z in nodes if x+y <= (1 << level))
        assert (baseline+actual.total()-combined) % 2 == 0
        print("Level, k, rows, nontrivial g, multiplicity > 1, parity",
              level, k, actual.total(), sum(v for key, v in actual.items() if key[-1] > 1),
              sum(v > 1 for v in actual.values()), combined % 2)
        comparisons += 1
        terms += actual.total()
        repeated += sum(v > 1 for v in actual.values())
    print("Complete D<=P regions, marked rows, repeated keys", comparisons, terms, repeated)


def check_local():
    """Directly convolve the two modular root sets, including singular primes."""
    counts = Counter()
    for level, k, j in ((5, 5, 0), (5, 5, 1), (4, 8, 2), (3, 8, 0), (8, 7, 0)):
        for a in range(1, 14, 2):
            for b in range(1, 14, 2):
                if gcd(a, b) > 1:
                    continue
                alpha = b << (level+j)
                beta = a << (k-j)
                for p in HEIGHTS:
                    height = p*beta*beta-alpha*alpha
                    if height <= 0:
                        continue
                    for w in range(1, min(100, isqrt(height-1)+1), 2):
                        rho, rem = divmod(w*w-height, a*b)
                        if rem:
                            continue
                        norm = rho*rho+(p << (2*(level+k+1)))
                        predicted = dict(scales(norm, w, 165))
                        for g in (*range(1, 56, 2), 65, 85, 125, 165):
                            expected = sum((alpha*u+beta*v-w) % (g*a*b) == 0
                                           for u in solutions(-1, g*a) for v in solutions(p, g*b))
                            assert predicted.get(g, 0) == expected
                            counts[expected] += 1
    print("Local multiplicities", sorted(counts.items()), "tests", counts.total())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_local()
    check_levels()
    print("CPU seconds", round(process_time()-start, 4))
