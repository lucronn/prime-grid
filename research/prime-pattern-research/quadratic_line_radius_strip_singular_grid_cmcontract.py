"""One shifted spectral coordinate, joint binary sections and cubic trace."""

from collections import Counter
from functools import cache

from quadratic_line_radius_strip_singular_grid_cmcubic import (
    ALT, by_one_plus_t, by_t, field, rot, square,
)
from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, graph, target
from quadratic_line_radius_strip_singular_grid_cmdyadic import multiply
from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, step
from quadratic_line_radius_strip_singular_grid_cmrootcut import section, times_unit
from quadratic_line_radius_strip_singular_grid_cmslope import eigenpair, power, scaled_table

ZERO = (0, 0, 0)


def add(left, right):
    return tuple(a ^ b for a, b in zip(left, right))


def frobenius(triple, count, n):
    for _ in range(count):
        triple = square(triple, n)
    return triple


def section_element(values, size, n):
    """Materialize the whole numerator, then take the M-1 section."""
    polynomial = 0
    for i in range(size):
        term = times_unit(values[i % len(values)], n*i)
        polynomial ^= term << (2*n*i)
    for _ in range(size.bit_length()-1):
        polynomial = section(polynomial, 1)
    state = ZERO
    for j in reversed(range(polynomial.bit_length())):
        a, b, c = by_one_plus_t(state, n)
        state = (a ^ (polynomial >> j & 1), b, c)
    return by_t(state, n)


def folded(values, start, size, n):
    """Build the two row masks directly, without the middle ordinary section."""
    first = last = 0
    for i in range(size):
        t, x = divmod(n*i, size)
        h = (values[i] >> start) & ((1 << size)-1)
        if not start:
            last ^= (times_unit(h, x) >> (2*size-1-2*x) & 1) << t
        if 2*x < size:
            first ^= (times_unit(h, x) >> (size-1-2*x) & 1) << t
        elif start and 3*x >= 2*size:
            last ^= (times_unit(h, x) >> (3*size-1-2*x) & 1) << t
    if start:
        return first ^ rot(last, 1, n), first
    return first ^ last, last


def joint(values, e, n, stats):
    total = omitted = unsquared = ZERO
    for m in range(e-1, 0, -1):
        size = 1 << m
        total = square(total, n)
        omitted = square(omitted, n)
        for start in ((size, 0) if size == 2 else (size,)):
            mask = ((1 << size)-1) << start
            band = section_element([v & mask for v in values], size, n)
            assert folded(values, start, size, n) == band[1:]
            stats["pairs"] += 1
            total = add(total, band)
            unsquared = add(unsquared, band)
            if start:
                omitted = add(omitted, band)
    return square(total, n), square(omitted, n), square(unsquared, n)


@cache
def weight(n, e):
    inv_u = 1 << (n-1)
    return frobenius((0, inv_u, inv_u), e, n)


def project(state, n, e):
    _, p, q = weight(n, e)
    _, b, c = state
    # Coefficient U^(n-1) of the unreduced product suffices.
    return (multiply(p, c, -1) ^ multiply(q, b, -1)) >> (n-1) & 1


def newton(values, width, n):
    """Independent scalar using forward differences and ordinary series."""
    mask = (1 << width)-1
    x = (times_unit(1, n) << (2*n)) & mask
    inverse = 1
    term = x
    while term:
        inverse ^= term
        term = multiply(x, term, mask)
    scale = inverse
    stride = multiply(x, inverse, mask)
    answer = 0
    while scale and values:
        answer ^= multiply(scale, values[0], mask)
        values = [a ^ b for a, b in zip(values, values[1:])]
        scale = multiply(scale, stride, mask)
    return answer >> (width-1)


def paths(n, width, word, stats):
    nodes = [START]
    for _ in range(n//2):
        nodes = [step(node, sign) for node in nodes for sign in (1, -1)]
    modulus = 4*width
    counts = Counter(x % (modulus//2) for _, _, x in nodes)
    slots = {target(pow(5, j, modulus), n, modulus): j for j in range(width)}
    assert len(slots) == width
    for w in range(1, modulus//2, 4):
        j = slots[w*w % modulus]
        assert (word >> j & 1) == counts[w] % 2
        stats["signed"] += 1


def aligned(values, n, e, expected, stats):
    # Direct binary rational sections reach far beyond the available walks.
    width = 1 << e
    numerator = 0
    for i, value in enumerate(values):
        numerator ^= times_unit(value, n*i) << (2*n*i)
    for _ in range(e-1):
        numerator = section(numerator, 1)
    denominator = 1 ^ (times_unit(1, n) << (2*n))
    period = 3 if n == 1 else field(n)
    for jump in range(2*period+2):
        numerator = section(multiply(numerator, denominator, -1), 1)
        if jump % period == 0:
            assert (numerator & 1) == expected
            stats["aligned"] += 1
        elif jump % period == 1:
            stats["adjacent changes"] += (numerator & 1) != expected


def trial(roots, lengths):
    stats = Counter()
    for h in range(1, 5):
        e = h+1
        width = 1 << e
        mask = (1 << width)-1
        walks = closed_walks(graph(h), max(lengths))
        for n in lengths:
            traces = [power(root, n, width)[1] for root in roots[:width//2]]
            base = [(times_unit(trace, (-n*i) % width) << n) & mask
                    for i, trace in enumerate(traces)]
            result = 0
            for r in range(width):
                values = [times_unit(x, width-1-r) & mask for x in base]
                full = frobenius(section_element(values, width, n), e, n)
                total, omitted, unsquared = joint(values, e, n, stats)
                assert total == full
                bit = project(total, n, e)
                assert bit == newton(values, width, n) == (walks[n] >> r & 1)
                if r == 0:
                    aligned(values, n, e, bit, stats)
                stats["slots"] += 1
                stats["ones"] += bit
                stats["prefix errors"] += bit != project(omitted, n, e)
                stats["squaring errors"] += bit != project(unsquared, n, e)
                result |= bit << r
            unshifted = result >> (width-1)
            stats["shift errors"] += (result ^ (mask*unshifted)).bit_count()
            paths(n, width, result, stats)
    print(lengths, dict(stats))
    return stats


def prices():
    row = (ALT+7)//8
    e = (ALT-1)//2-24
    k = 165309972
    ell = k-(k-e) % 504
    passes = e-1
    unit = row/320e9/86400
    print("aligned exponent, gap, cycles, weight steps", ell, e-ell, (e-ell)//504, e % 504)
    print("row bytes, six rows, days for one pass per band, six passes, high six",
          row, 6*row, unit*passes, 6*unit*passes, 6*unit*(e-k))
    max_e = (ALT-1)//2+2
    print("shared low, 26 high upper scenario, mean days", 6*unit*(k-1),
          26*6*unit*(max_e-k), 6*unit*((k-1)/26+max_e-k))


if __name__ == "__main__":
    digits = 32
    table = scaled_table(2*15+digits+1, digits)
    roots = [eigenpair(i, digits, table) for i in range(16)]
    stats = trial(roots, (1, 3, 5, 7))
    stats.update(trial(roots, (9, 11, 13, 19)))
    for name in ("prefix errors", "squaring errors", "shift errors", "adjacent changes"):
        assert stats[name] > 0
    prices()
