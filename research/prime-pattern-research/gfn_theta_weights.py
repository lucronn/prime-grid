"""Check valuations, coordinate reversion and the kernel on non-unary rows."""

from collections import Counter
from functools import lru_cache

from gfn_theta_join import series, terms
from gfn_theta_walk import multiply, power, valuation


def substitution(argument, limit):
    """Share binary powers of the argument across all the requested series."""
    mask = (1 << (limit+1))-1
    ladder = [argument & mask]
    while 1 << len(ladder) <= limit:
        ladder.append(multiply(ladder[-1], ladder[-1], mask))

    @lru_cache(maxsize=1024)
    def apply(poly):
        if poly < 2:
            return poly
        j = (poly.bit_length()-1).bit_length()-1
        split = 1 << j
        low = poly & ((1 << split)-1)
        return apply(low) ^ multiply(ladder[j], apply(poly >> split), mask)

    return apply


def inverse_coordinate(a, limit):
    # R is the odd Lambert series on denominators A±1 modulo 2A.
    unit = 0
    for sign in (-1, 1):
        for d in range(a+sign, limit+a, 2*a):
            for m in range(d, limit+a, 2*d):
                unit ^= 1 << (m-a+1)
    assert unit & 1
    order = 1 << limit.bit_length()
    mask = (1 << (limit+1))-1
    exponent = pow(a-1, -1, order)
    forward = (power(unit, exponent, mask) << 1) & mask
    inverse_unit = power(unit, -exponent % order, mask)
    # The unit is even, so the error valuation more than doubles at each step.
    inverse = 2
    precision = 1
    while precision < limit:
        precision = min(limit, 2*precision+1)
        keep = (1 << (precision+1))-1
        update = substitution(inverse, precision)
        inverse = (update(inverse_unit & keep) << 1) & keep
        update.cache_clear()
    change = substitution(inverse, limit)
    assert change(forward) == 2
    even = terms(range(0, limit+1, 2))
    assert (inverse | forward) & even == 0
    return change


def rank(vectors):
    basis = {}
    for x in vectors:
        while x:
            i = x.bit_length()
            if i not in basis:
                basis[i] = x
                break
            x ^= basis[i]
    return len(basis)


def check_weights(a, limit, angles, joined, counts):
    mask = (1 << (limit+1))-1
    unary = terms(i for i in angles if i <= limit)
    visible = [(c, value & mask) for c, value in enumerate(joined) if c and value & mask]
    pivots = [valuation(value) for _, value in visible]
    assert len(set(pivots)) == len(pivots)
    assert rank(value for _, value in visible) == len(visible)
    sums = Counter()
    for c, value in visible:
        t = valuation(c)
        sums[t] ^= value
        assert c < 2*a
        assert bool(unary >> valuation(value) & 1) == (c == 1 << t)
    for t, value in sums.items():
        predicted = terms(i for i, k in angles.items() if i <= limit and k and valuation(k) == t)
        assert value == predicted
    outside_rank = rank(value & ~unary for _, value in visible)
    assert len(visible)-outside_rank == len(sums)
    if len(visible) <= 16:
        good = 0
        word = 0
        for j in range(1 << len(visible)):
            if j:
                word ^= visible[valuation(j)][1]
            good += word & ~unary == 0
        assert good == 1 << len(sums)
        counts["exhaustive masks"] += 1 << len(visible)
    print("A, limit, visible, other-row rank, dimension", a, limit, len(visible),
          outside_rank, len(sums))


def check_coordinate():
    counts = Counter()
    for r in range(2, 7):
        a = 1 << r
        limit = 2*a*a+a
        angles, joined = series(1, a, limit)
        change = inverse_coordinate(a, limit)
        for c, value in enumerate(joined):
            if not value or c == 0:
                continue
            t = valuation(c)
            period = 1 << (t+r+1)
            start = ((a-1)*c + (0 if t == 0 else a << t)) % period
            allowed = terms(range(start, limit+1, period))
            transformed = change(value)
            assert transformed & ~allowed == 0 and valuation(transformed) == valuation(value)
            counts["visible columns"] += 1
            counts["checked transformed marks"] += transformed.bit_count()
            counts["wrong original marks"] += (value & ~allowed).bit_count()
        change.cache_clear()
        assert valuation(joined[2*a-1]) == 2*a*a-3*a+1
        for cutoff in (a*(a-1), 2*a*a-3*a, limit):
            check_weights(a, cutoff, angles, joined, counts)
    assert counts["wrong original marks"]
    print("Coordinate controls", dict(counts))


def compare_power(d, exponent):
    """Directed interval in 128-bit mantissas for (D·2^48)^(2^22)."""
    low = high = d
    shift = 48
    for _ in range(22):
        low *= low
        high *= high
        drop = max(0, high.bit_length()-128)
        low >>= drop
        high = (high+(1 << drop)-1) >> drop
        shift = 2*shift+drop
    if high.bit_length()+shift <= exponent:
        return -1
    if low.bit_length()+shift > exponent:
        return 1
    raise ArithmeticError("increase interval precision")


def supply():
    start, stop = 2_468_413_385, 2_911_999_925
    r = 2*55_532_140-2
    threshold = 3*r+3
    low, high = start, stop
    while high-low > 1:
        middle = (high+low)//2
        if compare_power(middle, threshold) < 0:
            low = middle
        else:
            high = middle
    assert compare_power(low, threshold) < 0 < compare_power(high, threshold)
    diameter = stop-low
    possible = sum(d % 6 in (1, 5) for d in range(high, stop+1))
    remaining = 6_151_504-possible
    assert remaining >= 4_141_863
    print("Threshold, D, diameter, coprime exceptions, minimum retained",
          threshold, low, diameter, possible, remaining)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    supply()
    check_coordinate()
