"""One constant-coefficient line per prefix across a range of Mersenne exponents."""

from collections import Counter
from math import gcd, isqrt
from time import process_time

import numpy as np

from principal_triangular import even_branch, limit, lucas, shared, triangle


def short_line(r, root, s):
    """Euclid on the tangent slope with an explicit bound for both coefficients."""
    d = 1 << (s//2)
    modulus = 4*d*d
    slope = (8*r*pow(root, -1, modulus)) % modulus
    older, rem = modulus, slope
    previous, weight = 0, 1
    while rem > 4*d:
        multiple, rest = divmod(older, rem)
        older, rem = rem, rest
        previous, weight = weight, previous-multiple*weight
    u = abs(weight)
    v = -rem if weight > 0 else rem
    assert 1 <= u <= d and abs(v) <= 4*d
    assert (u*slope+v) % modulus == 0
    full = modulus << s
    value = (u*root+v*r) % full
    if 2*value >= full:
        value -= full
    return u, v, value


def collect(result, h, line, determinant, w, r, s):
    u, v, value = line
    x, rem = divmod(8*u*value-v*w, determinant)
    b, rem2 = divmod(u*w-v*value, determinant)
    if rem or rem2 or x % 4 != 1 or b % (1 << s) != r:
        return False
    if not 0 < abs(x) < 2*b:
        return False
    a = abs(x)//2
    c = b-(1 << h)
    assert 0 <= c <= limit(h)
    assert b*b-triangle(a) == 1 << (2*h)
    if 8*value*value == determinant:
        content = gcd(u, v, value)
        divisor = abs(value)//content
        m = (1 << (2*h+3))-1
        assert divisor <= u//content and m % divisor == 0
        assert (divisor == 1) == (c == 0)
    result[h].add((a, c))
    return True


def lines(first, last):
    s = 2*((last+5)//3)
    assert s <= first and s <= 20
    result = {h: set() for h in range(first, last+1)}
    counts = Counter()
    rs = np.arange(1 << s, dtype=np.uint64)
    roots = 1+2*even_branch(rs, 2*s+1)
    for r, root in enumerate(map(int, roots)):
        line = short_line(r, root, s)
        u, v, value = line
        determinant = 8*u*u-v*v
        assert determinant
        constant = 8*value*value-determinant
        max_square = 2*(2*abs(u)+abs(v))**2 << (2*last)
        if value*value >= max_square:
            counts["outside"] += 1
            continue
        counts["tangent" if constant == 0 else "other"] += 1
        for h in result:
            target = constant+(determinant << (2*h+3))
            if target < 0:
                continue
            w = isqrt(target)
            if w*w != target:
                continue
            for signed in (w, -w) if w else (0,):
                if collect(result, h, line, determinant, signed, r, s):
                    counts["from tangent" if constant == 0 else "from other"] += 1
    return result, counts, s


def main():
    started = process_time()
    reference = shared(21)
    direct_time = process_time()-started
    print("small full range shared explicit roots CPU s", round(direct_time, 5))
    for low, high in ((6, 6), (8, 9), (10, 12), (12, 15), (14, 18), (16, 21)):
        started = process_time()
        results, counts, s = lines(low, high)
        elapsed = process_time()-started
        for h, pairs in results.items():
            assert pairs == reference[h] and (len(pairs) == 1) == lucas(2*h+3)
        raw = sum(limit(h)+1 for h in results)
        print("heights, offsets, lines, counts, CPU s", low, high, raw, 1 << s, dict(counts),
              round(elapsed, 5))

    for a, t in ((335_544_235, 500_000_000), (332_192_807, 332_268_407)):
        low, high = (a-3)//2, (t-3)//2
        s = 2*((high+5)//3)
        assert s <= low and 3*s >= 2*high+6
        print("exponent interval, heights, prefix bits", a, t, low, high, s)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
