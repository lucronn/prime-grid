"""Exact interval parities for Mersenne squares by summing whole tangent blocks."""

from math import isqrt
from time import process_time

import numpy as np

from principal_mersenne_runs import factors, from_factors, lucas, prime_table
from proth_diffusion_auxtrace import floor_sum


def slope(origin, modulus, width):
    """Last convergent of 2*origin/modulus with denominator at most width."""
    x, y = 2*origin, modulus
    previous, a = 0, 1
    previous_q, q = 1, 0
    while y:
        whole, remainder = divmod(x, y)
        following_q = previous_q+whole*q
        if following_q > width:
            break
        previous, a = a, previous+whole*a
        previous_q, q = q, following_q
        x, y = y, remainder
    return a, q


def count_below(width, q, residue, quadratic, linear, limit):
    """Count t in one residue class modulo q below a strict quadratic cutoff."""
    discriminant = linear*linear+4*quadratic*(limit-1)
    if discriminant < 0:
        return 0
    root = isqrt(discriminant)
    lower = max(0, -((root+linear)//(2*quadratic)))
    upper = min(width-1, (root-linear)//(2*quadratic))
    if upper < lower:
        return 0
    return (upper-residue)//q-(lower-1-residue)//q


def block_floors(p, origin, offsets):
    """Sum floor((x²+C)/M) over exactly 2^floor(p/3) consecutive x for each C."""
    m = (1 << p)-1
    width = 1 << (p//3)
    a, q = slope(origin, m, width)
    return scaled_floors(m, origin, width, a, q, 1, offsets)


def scaled_floors(m, origin, width, a, q, multiplier, offsets):
    """Use a reduced approximation a/q to the derivative of multiplier*x²/m."""
    linear = 2*origin*q*multiplier-m*a
    quadratic = multiplier*q
    assert abs(linear)*width <= m and quadratic*(width-1)**2 < m
    inverse = pow(a, -1, q)
    start = multiplier*origin*origin
    out = []
    for offset in offsets:
        k, r = divmod(q*(start+offset), m)
        total = floor_sum(width, q, a, k)
        zero = -inverse*k % q
        total -= count_below(width, q, zero, quadratic, linear, -r)
        for step in (1, 2):
            residue = (zero-step*inverse) % q
            size = (width-1-residue)//q+1
            total += size-count_below(width, q, residue, quadratic, linear, step*m-r)
        out.append(total)
    return out


def quarter(p):
    """Full central quarter count including zero squares, for odd p at least three."""
    assert p >= 3 and p % 2
    radius = (1 << (p-2))-1
    total = 0
    for origin in range(0, 1 << (p-1), 1 << (p//3)):
        high, low = block_floors(p, origin, (radius, -radius-1))
        total += high-low
    return total


def thresholds(p, fractions):
    """For h/2^s count both signs of each nonzero square below the threshold."""
    m = (1 << p)-1
    radii = []
    for h, s in fractions:
        assert 1 <= s < p and 0 < h < 1 << s
        radii.append((h << (p-s))-1)
    offsets = [0, -1]
    for radius in radii:
        offsets.extend((radius, -radius-1))
    totals = [0]*len(offsets)
    for origin in range(0, 1 << (p-1), 1 << (p//3)):
        values = block_floors(p, origin, offsets)
        for i, value in enumerate(values):
            totals[i] += value
    zeros = totals[0]-totals[1]
    return [totals[2*i+2]-totals[2*i+3]-zeros for i in range(len(radii))]


def direct(p, fractions):
    m = (1 << p)-1
    assert p <= 25
    answers = [0]*len(fractions)
    for origin in range(0, 1 << (p-1), 1 << 16):
        x = np.arange(origin, min(origin+(1 << 16), 1 << (p-1)), dtype=np.int64)
        y = x*x % m
        for i, (h, s) in enumerate(fractions):
            radius = (h << (p-s))-1
            answers[i] += int(np.count_nonzero((y > 0) & (y <= radius)))
            answers[i] += int(np.count_nonzero(y >= m-radius))
    return answers


def verify_blocks():
    cases = exact_edges = 0
    for p in range(5, 16):
        m = (1 << p)-1
        width = 1 << (p//3)
        for origin in range(0, 1 << (p-1), width):
            hit = origin+(origin//width) % width
            cuts = [0, -1, (1 << (p-3))-1, -(1 << (p-3)), -(hit*hit % m)]
            truth = [sum((t*t+c)//m for t in range(origin, origin+width)) for c in cuts]
            assert block_floors(p, origin, cuts) == truth
            cases += len(cuts)
            exact_edges += 1
    print("block sums, forced exact edges", cases, exact_edges)


def verify_words():
    controls = comparisons = 0
    for p in range(5, 18):
        m = (1 << p)-1
        width = (p+3)//4
        cuts = [(1, j) for j in range(1, p)]
        cuts.extend((h, width) for h in range(2, 1 << width))
        result = thresholds(p, cuts)
        assert result == direct(p, cuts)
        parts = factors(m)
        word = from_factors(parts, -1, p)
        for (h, s), value in zip(cuts, result):
            expected = 0
            for q, e in parts:
                if q % 4 == 3:
                    for j in range(1, e+1):
                        expected ^= (h*q**j) >> s
            if h == 1:
                assert (word >> s) % 2 == expected % 2
            assert value % 2 == expected % 2
            comparisons += 1
        if p in prime_table(17):
            assert (word == m-1) == lucas(p)
        controls += 1
    print("labels, threshold counts", controls, comparisons)


def direct_quarter(p):
    assert 3 <= p <= 25
    m = (1 << p)-1
    answer = 0
    for origin in range(0, 1 << (p-1), 1 << 16):
        x = np.arange(origin, min(origin+(1 << 16), 1 << (p-1)), dtype=np.int64)
        y = x*x % m
        answer += int(np.count_nonzero((y >> (p-1)) == ((y >> (p-2)) & 1)))
    return answer


def timing():
    for p in range(3, 26, 2):
        start = process_time()
        result = quarter(p)
        measured = process_time()
        check = direct_quarter(p)
        end = process_time()
        assert check == result
        for _ in range(5000):
            prime = lucas(p)
        ll = (process_time()-end)/5000
        assert result <= (1 << (p-2))
        assert (result == 1 << (p-2)) == prime
        print("p, terms, blocks, count, blocked / numpy / LL CPU s",
              p, 1 << (p-1), 1 << (p-1-p//3), result,
              round(measured-start, 6), round(end-measured, 6), round(ll, 9))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    verify_blocks()
    verify_words()
    timing()
