"""A polynomial-move obstruction for simultaneous unitary divisor counts."""

from itertools import combinations_with_replacement
from math import gcd, comb
from time import process_time

from flint import arb, ctx


U = 166_096_403
MAX_S = 402_656_251
TRIAL = 1 << 25


def height_bits(t, bound):
    mass = max(60*bound**2*59**(2*t), 2*MAX_S*bound*59**t)
    return mass.bit_length()


def windows(t, bound):
    """Return exact integer supersets of the exceptional bit indices."""
    c = height_bits(t, bound)
    assert c+12*t < U
    intervals = []
    for q in range(1, 4*t+1):
        for r in range(q+1):
            if gcd(q, r) != 1:
                continue
            lower = max(25, (r*(U+11)-c)//q)
            upper = min(U+31, (r*(U+29)+c)//q)
            if lower <= upper:
                intervals.append((lower, upper))
    intervals.sort()
    assert all(right < nxt for (_, right), (nxt, _) in zip(intervals, intervals[1:]))
    count = sum(hi-lo+1 for lo, hi in intervals)
    print("Degree, height bits, intervals, covered bins", t, c, len(intervals), count)
    return intervals


def subset_gap():
    """Use the two endpoint estimates with outward ball arithmetic."""
    assert (U+11) > 56*(2_965_800+166)
    a = 167*arb(2).log()
    b = 2_965_800*arb(2).log()
    lower = (1-arb("0.7")/a)*(b/a).log()-arb("1.4")/(a*a)
    no_hit = (-lower).exp()
    assert lower > arb("9.72538") and 13_332_059*no_hit < 797
    print("Reference model exponent and expected no-hit cap", lower, 13_332_059*no_hit)


def outside(d, Z, t, bound):
    """Test all logarithmic windows by comparing integers."""
    c = height_bits(t, bound)
    for q in range(1, 4*t+1):
        for r in range(q+1):
            if d**q <= Z**r << c and Z**r <= d**q << c:
                return False
    return True


def coordinate_set(d, e, Z):
    """Every quadratic integer polynomial of coefficient mass at most three."""
    variables = [1, d, e, Z]
    monomials = [x*y for x, y in combinations_with_replacement(variables, 2)]
    choices = monomials+[-m for m in monomials]+[0]
    return {sum(terms) for terms in combinations_with_replacement(choices, 3)}


def direct_outputs(d, e, Z, u):
    values = coordinate_set(d, e, Z)
    outputs = set()
    for m in (1, 2, 3):
        integers = {v//m for v in values if v > 0 and v % m == 0}
        for z in integers:
            s, rem = divmod(z, 1 << u)
            if rem or not 3073 <= s <= MAX_S or (s-3073) % 6:
                continue
            target = 1+58*z*z
            for a in integers:
                b, remainder = divmod(target, a)
                if remainder == 0 and a <= b and b in integers and gcd(a, b) == 1:
                    outputs.add((a, b, z))
    return len(values), outputs


def constructed_example():
    # Choose a multiplier inside the pool and change only the shared exponent.
    u = 751
    s = 29**4
    assert 3073 <= s <= MAX_S and (s-3073) % 6 == 0
    Z = s << u
    x = 29 << 167
    n = 1+58*Z*Z
    assert n == x**9+1
    bound = 4096
    assert all(n % j for j in range(2, bound+1))
    d1, d2 = x+1, x*x-x+1
    d3 = d1*d2
    assert d3 == x**3+1
    assert outside(d1, Z, 2, bound) and outside(d2, Z, 2, bound)
    assert not outside(d3, Z, 2, bound)
    for d in (1, d1, d2):
        e, rem = divmod(n, d)
        assert rem == 0 and gcd(d, e) == 1
        count, outputs = direct_outputs(d, e, Z, u)
        assert outputs == {(d, e, Z), (1, n, Z)} or outputs == {(d, e, Z)}
        print("Source bits, distinct coordinate values, output triples",
              d.bit_length(), count, len(outputs))
    # At degree six an actual jump exists from d1, now in an exceptional bin.
    assert not outside(d1, Z, 6, bound)
    a = (d1-1)**3+1
    b = (d1-1)**6-(d1-1)**3+1
    assert a == d3 and a*b == n and gcd(a, b) == 1


def antichains():
    """Independent subset enumeration for the geometric counting step."""
    cases = 0
    for k in range(1, 11):
        for j in range(1, 5):
            weights = [167+(23*i*i+31*j*i) % 255 for i in range(k)]
            sums = [0]
            for w in weights:
                sums += [a+w for a in sums]
            sums.sort()
            left = 0
            for right, value in enumerate(sums):
                while value-sums[left] > 166:
                    left += 1
                assert right-left+1 <= comb(k, k//2)
            cases += 1
    print("Exhaustive short-window subset examples", cases)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 100
    start = process_time()
    for degree in (1, 2, 4, 8, 16, 32):
        spans = windows(degree, TRIAL)
        if degree == 2:
            assert spans[:2] == [(25, 80), (20_762_041, 20_762_064)]
    subset_gap()
    constructed_example()
    antichains()
    print("Total CPU seconds", process_time()-start)
