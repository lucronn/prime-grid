"""Common odd Euler multiples on the clipped shift-48 grid. No giant numbers."""

from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, lcm, log2

from flint import fmpz
import gmpy2

from gfn_bases import L, YEAR
from gfn_clipped import LOW, HIGH, SHIFT, axes
from gfn_rectangle import HEIGHT
from structure import primes_through


QUOTA = 1_682_284
PLAIN = SHIFT*L-1
MAX_STEPS = HEIGHT-2
MIN_BITS = 332_192_806
YEAR_BITS = 320_000_000_000*8*YEAR


def toy():
    pairs = accepted = primes = shared = mixed = 0
    for level in (2, 3):
        length = 1 << level
        for shift in (6, 7, 8):
            ds = [d for d in range(5, min(1 << shift, 96)) if gcd(d, 6) == 1]
            numbers = {d:(d << shift)**length+1 for d in ds}
            labels = {d:bool(fmpz(n).is_prime()) for d, n in numbers.items()}
            primes += sum(labels.values())
            for a, b in combinations(ds, 2):
                m = lcm(a, b)
                exponent = (m**length) << (shift*length-1)
                x, y = numbers[a], numbers[b]
                for n, d in ((x, a), (y, b)):
                    assert exponent % ((n-1)//2) == 0 and (exponent//((n-1)//2)) % 2
                    assert (pow(3, exponent, n) == n-1) == labels[d]
                    if labels[d]:
                        assert pow(3, 2*exponent, n) == 1
                common = gcd(x, y)
                shared += common > 1
                assert common < x and common < y
                assert (pow(3, exponent, x*y) == x*y-1) == (labels[a] and labels[b])
                mixed += labels[a] != labels[b]
                accepted += labels[a] and labels[b]
                pairs += 1
    assert primes and shared and mixed and accepted
    print("Toy pairs, individual primes, both, shared divisor, mixed", pairs, primes, accepted, shared, mixed)


def charges(values):
    small = primes_through(isqrt(max(values)))
    counts = Counter()
    for value in values:
        largest = 1
        for p in small:
            if p*p > value:
                break
            while value % p == 0:
                largest = p
                value //= p
        counts[max(largest, value)] += 1
    items = sorted(counts.items(), key=lambda pair: log2(pair[0])/pair[1])
    # Certify the ordering with integer comparisons even if log prices are nearly tied.
    for (p, w), (q, v) in zip(items, items[1:]):
        assert p**v <= q**w
    return items


def knapsack(items, size):
    need = isqrt(4*size-1)+1
    product = 1
    covered = 0
    for p, w in items:
        if covered+w >= need:
            gap = need-covered
            # M^w >= product^w * p^gap by the fractional covering bound.
            certificate = product**w*p**gap
            lower = F((certificate**16).bit_length()-1, 16*w)
            approx = log2(product)+log2(p)*gap/w
            assert 0 <= approx-float(lower) <= 1/(16*w)+1e-10
            print("Items, need, covered, pivot, weight, gap, exact log floor, estimate",
                  size, need, covered, p, w, gap, lower, approx)
            return lower
        product *= p
        covered += w
    raise AssertionError("not enough axes")


def log_lower(value):
    with gmpy2.context(precision=128, round=gmpy2.RoundDown):
        x = gmpy2.log2(gmpy2.mpfr(value.numerator)/value.denominator)
        return F(int(gmpy2.floor(x*(1 << 64))), 1 << 64)


def log_upper(value):
    with gmpy2.context(precision=128, round=gmpy2.RoundUp):
        x = gmpy2.log2(gmpy2.mpfr(value))
        return F(int(gmpy2.ceil(x*(1 << 64))), 1 << 64)


def representation_cap(left, right, p, other):
    # d=p*u, other*u must both be in the strip. Count every possible representation.
    small = max(LOW, (LOW*p+other-1)//other)
    large = min(HIGH, (HIGH*p)//other)
    multiples = [y for y in right if y % p == 0]
    total = 0
    for x in left:
        ys = right if x % p == 0 else multiples
        total += bisect_right(ys, large//x)-bisect_left(ys, (small+x-1)//x)
    return total


def local(left, right):
    small = [(m, n) for m in range(1, 23) for n in range(m+1, HIGH*m//LOW+1)
             if gcd(m, 6) == gcd(n, 6) == gcd(m, n) == 1]
    assert small == [(17, 19)]
    assert HIGH*17**2 < LOW*19**2
    assert all(x in left and LOW <= x*47003 <= HIGH for x in (53125, 59375))
    assert 47003 in right and 53125*19 == 59375*17
    caps = [representation_cap(left, right, p, other) for p, other in ((17, 19), (19, 17))]
    # Loss from flooring is strictly below one stage per lane.
    extra = L*log_lower(F(17*19))/2-1
    best = 1-F(95, 100)*(1+extra/MAX_STEPS)
    other_extra = L*log_lower(F(23))-1
    assert F(95, 100)*(1+other_extra/MAX_STEPS) > 1
    assert best > 0
    saved = 2*min(caps)*best*MAX_STEPS
    relative = saved/(QUOTA*(MIN_BITS-1))
    print("Pair caps, average extra, 5% pair saving %, portfolio saving %",
          caps, float(extra), float(100*best), float(100*relative))
    return relative


def main():
    toy()
    left, right = axes()
    local(left, right)
    items = charges(left+right)
    assert sum(w for _, w in items) == len(left)+len(right)
    for size in (2, 3, 10, 100, 1000, 10000, 100000, QUOTA):
        axis = knapsack(items, size)
        quotient = max(F(17), F((3*size-4)*LOW, HIGH-LOW))
        gap = max(log_lower(quotient), axis-log_upper(HIGH))
        ratio = 1+(L*gap-1)/MAX_STEPS
        if size >= 3:
            assert ratio*F(95, 100) > 1
        print("Size, relative stages, after 5% lane discount",
              size, float(ratio), float(ratio*F(95, 100)))
    stages = PLAIN+int(L*axis)+1
    bits = QUOTA*MIN_BITS
    print("Common stages, ratio to individual ceiling, TB per fixed write",
          stages, stages/MAX_STEPS, bits/8e12)
    print("Minimum T4-years for prefix, whole chain", PLAIN*bits/YEAR_BITS, stages*bits/YEAR_BITS)


if __name__ == "__main__":
    main()
