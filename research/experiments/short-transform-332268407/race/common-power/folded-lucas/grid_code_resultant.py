"""Cyclic polynomial circuit for the two shifted reciprocal-trace coefficients."""
from math import isqrt
from time import process_time

from flint import ctx, nmod_poly
import numpy as np

from grid_igusa_code import field_tables, column_weights
from grid_run_theta import odd_pairs


def readers(d):
    """Both exact indicator polynomials at every allowed precision."""
    period = (1 << d)-1

    def mul(a, b):
        product = a*b
        return product.truncate(period)+product.right_shift(period)

    def linear_maps(a):
        # The last term of the odd-degree half-trace is sqrt(a).
        root = h = a
        for _ in range(d//2):
            square = mul(root, root)
            root = mul(square, square)
            h = h+root
        trace = mul(h, h)+h+a
        return root, h, trace

    s = v = nmod_poly([0]*(1 << (d-1))+[1], 2)
    guard = nmod_poly([1], 2)
    for r in range(2, d-1):
        root, h, trace = linear_maps(s)
        selected = mul(guard, trace)
        digit = linear_maps(mul(v, h))[2]+(r+1) % 2
        right = mul(selected, digit)
        yield r, selected+right, right
        if r == d-2:
            return
        guard += selected
        s = mul(root, linear_maps(v)[1])
        v = s+root


def check(d):
    powers, _, trace = field_tables(d)
    weights = column_weights(trace)
    period = len(powers)
    target = (period-1)//3
    tags = powers[(-target*np.arange(period)) % period]
    heights = np.arange(1, isqrt(4*(period+1))+1, 2)
    z = np.where(heights % 4 == 1, heights, -heights)
    good = np.array([t % 3 != 0 and bool(odd_pairs(4*(period+1)-int(t)**2))
                     for t in z])
    queries = ones = evaluations = 0
    for r, left, right in readers(d):
        if d == 15 and r == 7:
            sizes = [sum(map(int, p.coeffs())) for p in (left, right)]
            assert sizes == [16148, 16556]
        for c, polynomial in ((1, left), (3, right)):
            hits = (weights+(c << (r-2))) % (1 << r) == 0
            expected = np.bitwise_xor.reduce(tags[hits], initial=0)
            counted = good[(z-1-(c << r)) % (4 << r) == 0].sum() % 2
            assert int(polynomial[target]) == expected == counted
            if d <= 9:
                indices = np.flatnonzero(np.array(polynomial.coeffs(), dtype=int))
                exponents = (np.arange(period)[:, None]*indices) % period
                values = np.bitwise_xor.reduce(powers[exponents], axis=1, initial=0)
                assert np.array_equal(values, hits)
                evaluations += period
            queries += 1
            ones += int(expected)
    print("Degree, bits, ones, literal field evaluations", d, queries, ones, evaluations)
    return queries, ones, evaluations


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    start = process_time()
    totals = np.sum([check(d) for d in range(5, 16, 2)], axis=0)
    assert tuple(totals) == (84, 19, 7272)
    print("Total bits, ones, literal field evaluations", *totals)
    print("CPU seconds", round(process_time()-start, 3))
