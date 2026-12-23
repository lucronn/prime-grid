"""Lift the viewer's binary trace, then read signed classes from cyclic squares."""
from math import isqrt
from time import process_time

from flint import ctx, fmpz, nmod_poly
import numpy as np

from grid_code_resultant import readers
from grid_igusa_code import column_weights, field_tables
from grid_run_theta import odd_pairs
from grid_sphere_lucas import candidate, certify
from grid_translate_family import locate


def cyclic(left, right, period):
    product = left * right
    return product.truncate(period) + product.right_shift(period)


def lift(poly, precision, period):
    """The unique idempotent lift of a binary idempotent through 2^precision."""
    current = nmod_poly([int(x) for x in poly], 1 << precision)
    for _ in range((precision - 1).bit_length()):
        square = cyclic(current, current, period)
        current = cyclic(square, 3 - 2*current, period)
    return current


def weights(d, precision):
    period = (1 << d) - 1
    trace = nmod_poly([], 2)
    for i in range(d):
        trace[1 << i] = 1
    lifted = lift(trace, precision, period)
    out = []
    for k in range(period):
        value = int(lifted[k])
        w = k.bit_count() if k else d
        assert value & -value == (1 << (w-1) if w <= precision else 0)
        out.append(period * value**2 % (1 << precision))
    return nmod_poly(out, 1 << precision)


def digit_polys(weight, period):
    current = weight
    while True:
        yield nmod_poly([int(c) & 1 for c in current], 2)
        if current.modulus() == 2:
            return
        diff = current - cyclic(current, current, period)
        values = [int(c) for c in diff]
        assert all(x % 2 == 0 for x in values)
        current = nmod_poly([x//2 for x in values], current.modulus()//2)


def project(digits, residue, length, period):
    """Mask for w = residue mod 2^length, using the same digit map on both sides."""
    assert 0 <= length <= len(digits)
    value = residue % (1 << length)
    mask = nmod_poly([1], 2)
    for i, digit in enumerate(digits[:length]):
        mask = cyclic(mask, digit + 1 - value % 2, period)
        value = ((value - value*value)//2) % (1 << (length-1-i))
    return mask


def initial(digits, r, period):
    zeros = project(digits, 0, r-2, period)
    active = cyclic(zeros, digits[r-2], period)
    third = cyclic(active, digits[r-1], period)
    if r == 2:
        return third, active + third
    return active + third, third


def check_inverse(weight, digits, r, period, g1, g3):
    """Solve the two-component linear system by strata of the valuation."""
    modulus = 1 << r
    offset = modulus//4
    real = nmod_poly([], modulus)
    for i in range(r-1):
        exact = project(digits, offset + (1 << i), i+1, period)
        real += (1 << (r-1-i)) * lift(exact, r, period)
    # omega^2 = -1-omega, and the final component is omega*g1 + omega^2*g3.
    right = lift(g3, r, period)
    real -= right
    imag = lift(g1, r, period) - right
    base = nmod_poly([int(x) for x in weight], modulus) - offset
    assert cyclic(base, real, period) - 2*offset*imag == nmod_poly([2*offset], modulus)
    assert cyclic(base, imag, period) + 2*offset*(real-imag) == nmod_poly([], modulus)


def compare(d):
    period = (1 << d) - 1
    target = (period-1)//3
    weight = weights(d, d-2)
    digits = list(digit_polys(weight, period))
    powers, _, trace = field_tables(d)
    literal = column_weights(trace)
    tags = powers[(-target*np.arange(period)) % period]
    heights = np.arange(1, isqrt(4*(period+1))+1, 2)
    z = np.where(heights % 4 == 1, heights, -heights)
    hit = np.array([t % 3 != 0 and bool(odd_pairs(4*(period+1)-int(t)**2))
                    for t in z])
    if d <= 9:
        values = literal.copy()
        for digit in digits:
            support = [i for i, x in enumerate(digit) if int(x)]
            terms = powers[(np.arange(period)[:, None]*support) % period]
            actual = np.bitwise_xor.reduce(terms, axis=1, initial=0)
            assert np.array_equal(actual, values % 2)
            values = (values-values**2)//2 % (1 << (d-2))
    ones = 0
    for r, left, right in readers(d):
        pair = initial(digits, r, period)
        assert pair == (left, right)
        if d <= 11:
            check_inverse(weight, digits, r, period, *pair)
        for c, poly in zip((1, 3), pair):
            offset = c << (r-2)
            assert poly == project(digits, -offset, r, period)
            active = (literal+offset) % (1 << r) == 0
            value = np.bitwise_xor.reduce(tags[active], initial=0)
            expected = hit[(z-1-(c << r)) % (4 << r) == 0].sum() % 2
            assert int(poly[target]) == value == expected
            ones += int(value)
    return 2*(d-3), ones


def decode(r, b):
    """Use coefficient queries to select a signed label without supplying its factors."""
    d = 2*(r+b)-1
    period = (1 << d)-1
    target = (period-1)//3
    digits = list(digit_polys(weights(d, r+b), period))
    cache = {}

    def read(c, modulus):
        if (c, modulus) not in cache:
            length = r + modulus.bit_length() - 3
            mask = project(digits, -(c << (r-2)), length, period)
            cache[c, modulus] = int(mask[target])
        return cache[c, modulus]

    label = locate(read, b)
    calls = len(cache)
    limit = isqrt(2 << (2*b))
    truth = {}
    for j in range(-limit, limit+1):
        if j % 2 and (1 + (j << r)) % 3:
            n = candidate(r, b, j)
            truth[j] = odd_pairs(n)
            assert certify(r, b, j) == bool(fmpz(n).is_prime())
    for bits in range(2, b+3):
        modulus = 1 << bits
        for c in range(1, modulus, 2):
            expected = sum(v for j, v in truth.items() if j % modulus == c) % 2
            assert read(c, modulus) == expected
    assert label == locate(lambda c, m: sum(v for j, v in truth.items() if j % m == c) % 2, b)
    if label is not None:
        assert truth[label]
    print("r, b, calls, checked, label, number, prime", r, b, calls, len(cache), label,
          candidate(r, b, label) if label is not None else None,
          certify(r, b, label) if label is not None else None)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    result = np.sum([compare(d) for d in range(5, 16, 2)], axis=0)
    assert result.tolist() == [84, 19]
    print("Initial queries, ones", *result)
    for r, b in ((4, 1), (5, 1), (6, 1), (7, 1), (8, 1), (6, 2), (7, 2)):
        decode(r, b)
    print("CPU seconds", round(process_time()-start, 3))
