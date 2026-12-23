"""Exact interval checks for priority among whole signed progression words."""

from fractions import Fraction as Q
from math import comb
from time import process_time

from quadratic_line_radius_moments import response_prices
from quadratic_line_radius_strip import CIRCLE, DEBIT, EPS, P, UPPER, W, WideCircle


UNIT = 1 << 20
LENGTHS = (UNIT, 2*UNIT, 4*UNIT)
TWO = (4*UNIT, 4*UNIT)
SAMPLE_BITS = 82_292_888


def rounded_down(value):
    scaled = value * 10**12
    whole, fraction = divmod(scaled.numerator//scaled.denominator, 10**12)
    return f"{whole}.{fraction:012d}"


def loss(lengths):
    return sum(lengths)*DEBIT + EPS


def good(n, x):
    return max(Q(), n*x - comb(n, 2)*x*x)


def bad(n, x):
    return comb(n, 2)*x*x/3


def interval(lengths, left, right):
    """Concavity before clipping to zero, plus an upper debit for each earlier array."""
    assert left <= right
    last = lengths[-1]
    result = min(good(last, left), good(last, right))
    for n in reversed(lengths[:-1]):
        h = min(good(n, left), good(n, right))
        unsafe = bad(n, right)
        assert 0 <= h <= 1-unsafe and 0 <= result <= 1
        result = h + (1-h-unsafe)*result
    return result


def hand_bounds():
    assert Q(".1087") < UNIT*P < Q(".25") and Q(".7") < UNIT*UPPER < Q(".91")
    cases = (
        (".1087", ".25", (".102", ".193", ".340"), (".011", ".042")),
        (".25", ".375", (".21875", ".375"), (".0234375",)),
        (".375", ".7", (".3046875", ".42"), (".081667",)),
        (".7", ".91", (".455", ".1638"), (".138017",)),
    )
    for left, right, lower, upper in cases:
        a, b = Q(left), Q(right)
        for j, bound in enumerate(lower):
            assert min(y-y*y/2 for y in (a*2**j, b*2**j)) >= Q(bound)
        result = Q(lower[-1])
        for j in reversed(range(len(upper))):
            assert (b*2**j)**2/6 <= Q(upper[j])
            result = Q(lower[j]) + (1-Q(lower[j])-Q(upper[j]))*result
        assert result - loss(LENGTHS) > Q(".5025")
        print("Hand interval, before and after loss", left, right,
              rounded_down(result), rounded_down(result-loss(LENGTHS)))


def tight_bound():
    first = interval(LENGTHS, P, P)
    start = Q(1, 8*UNIT)
    # The note proves the priority bound increases through this first piece.
    assert P < start < UPPER and first < interval(LENGTHS, start, start)
    count = 128
    knots = [start + (UPPER-start)*i/count for i in range(count+1)]
    later = min(interval(LENGTHS, a, b) for a, b in zip(knots, knots[1:]))
    assert later > first
    print("Three queries, lower endpoint, later interval floor, charged floor",
          rounded_down(first), rounded_down(later), rounded_down(first-loss(LENGTHS)))


def two_queries():
    n = TWO[0]
    a = Q(n-1, 2*n)
    assert a*a*(36-128*a) < 0

    def floor(cap):
        assert P <= cap/W < UPPER and a*n*cap/W < 1
        lower = interval(TWO, P, P)
        endpoint = interval(TWO, cap/W, cap/W)
        return min(lower, endpoint)-loss(TWO)

    for cap in (Q("1.05"), Q(2), Q("2.88")):
        value = floor(cap)
        assert value > Q(1, 2)
        print("Two queries, Wx ceiling and floor", float(cap), rounded_down(value))
    lo, hi = 2_880_000, 3_000_000
    while hi > lo+1:
        mid = (lo+hi)//2
        if floor(Q(mid, 10**6)) >= Q(1, 2):
            lo = mid
        else:
            hi = mid
    passing, failing = (floor(Q(i, 10**6)) for i in (lo, hi))
    assert passing > Q(1, 2) > failing and good(n, UPPER) == 0
    print("Last sufficient Wx millionth and adjacent floors",
          lo, rounded_down(passing), rounded_down(failing))


def sampling_and_price():
    for lengths in (LENGTHS, TWO):
        samples = 2*len(lengths)
        assert samples*Q(1, 2**(SAMPLE_BITS-82_292_760)) < EPS
        assert sum(lengths) <= W and max(lengths) <= 2**22
        print("Slots, random bytes, accepted bytes, loss, seconds per query",
              sum(lengths), samples*SAMPLE_BITS//8, samples*82_292_760//8,
              rounded_down(loss(lengths)), response_prices(sum(lengths), len(lengths)))


def affine_controls():
    prime, sizes = 17, (2, 4, 8)
    checks = 0
    for marked in range(prime+1):
        x = Q(marked, prime)
        first_good = Q()
        for n in reversed(sizes):
            counts = [sum((a+b*i) % prime < marked for i in range(n))
                      for a in range(prime) for b in range(prime)]
            assert Q(sum(counts), prime**2) == n*x
            assert Q(sum(comb(c, 2) for c in counts), prime**2) == comb(n, 2)*x*x
            hit = Q(sum(c in (1, 2) for c in counts), prime**2)
            over = Q(sum(c >= 3 for c in counts), prime**2)
            assert hit >= good(n, x) and over <= bad(n, x)
            first_good = hit + (1-hit-over)*first_good
            checks += len(counts)
        if all(good(n, x)+bad(n, x) <= 1 for n in sizes[:-1]):
            assert first_good >= interval(sizes, x, x)
    print("Affine slot-count checks", checks)


def terminal():
    started = process_time()
    field = WideCircle()
    alpha = field.norm_one(2)
    assert alpha and field.power(alpha, CIRCLE//641) != 1
    assert field.power(alpha, 4*UNIT) != 1
    setup = process_time() - started
    size = 4096
    target = field.decode_tags(1 ^ field.power(alpha, size-1))
    started = process_time()
    value, found = 1, []
    for i in range(size):
        if value in target:
            found.append(i)
        value = field.mul(value, alpha)
    elapsed = process_time() - started
    assert found == [0, size-1]
    print("Setup, scan CPU, 2^22 scan projection in seconds",
          setup, elapsed, elapsed*(4*UNIT//size))


if __name__ == "__main__":
    hand_bounds()
    tight_bound()
    two_queries()
    sampling_and_price()
    affine_controls()
    terminal()
