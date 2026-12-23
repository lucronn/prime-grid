"""Odd-valuation class counts from the two linear twists over binary fields."""
from math import isqrt
from time import process_time

from flint import ctx
import numpy as np

from grid_cube_control import field, forms
from grid_igusa_code import column_weights
from grid_igusa_witt import BITS, LIMIT, artin_hasse, multiply, times, transfer
from grid_run_theta import odd_pairs
from proth_diffusion_orbit_trace import negative_log_quarter, unit_root


def by_trace(degree):
    """Add the actual field elements in each trace class, then only noncubes."""
    size = 1 << degree
    period = size-1
    powers = field(degree)[0] if degree > 1 else np.array([1], np.int64)
    indices = np.arange(period)
    trace = np.zeros(period, np.int64)
    for i in range(degree):
        trace ^= powers[(indices << i) % period]
    assert trace.max() == 1 and trace.sum() == size//2
    weights = column_weights(trace)
    assert np.array_equal(weights % 2, trace)
    z = size+1-4*weights
    assert np.all(z*z < 4*size)
    noncube = indices % 3 != 0 if degree % 2 == 0 else np.zeros(period, bool)
    labels, bins = np.unique(z, return_inverse=True)
    sums = np.zeros((len(labels), 2), np.int64)
    np.bitwise_xor.at(sums[:, 0], bins, powers)
    np.bitwise_xor.at(sums[:, 1], bins[noncube], powers[noncube])
    assert sums.max() <= 1
    counts = np.bincount(bins)
    restricted = np.bincount(bins[noncube], minlength=len(labels))
    return labels, sums, counts, restricted


def matrix_trace(matrix):
    value = 0
    for i, row in enumerate(matrix):
        value ^= row[i]
    return value


def products(series, maximum):
    """Traces for a and for a times the noncube indicator, in destination-row order."""
    zero, one = transfer(series)
    zero_one = times(zero, one)
    one_zero = times(one, zero)
    linear = zero
    first, second = zero_one, times(zero, zero)
    for degree in range(1, maximum+1):
        if degree > 1:
            linear = times(linear, one)
        restricted = 0
        if degree % 2 == 0:
            if degree > 2:
                first = times(one_zero, first)
                second = times(zero_one, second)
            restricted = matrix_trace(first) ^ matrix_trace(second)
        yield degree, (matrix_trace(linear), restricted)


def check():
    maximum = 18
    classes = forms(4 << maximum)
    series = artin_hasse()
    characters = [1]
    for _ in range(1, LIMIT):
        characters.append(multiply(series, characters[-1]))
    history = {}
    totals = [0, 0, 0, 0, 0]
    for degree, product in products(series, maximum):
        size = 1 << degree
        labels, sums, counts, restricted = by_trace(degree)
        encoded = [0, 0]
        selected = [0, 0]
        hits = [0, 0]
        checked = 0
        for i, z in enumerate(labels.tolist()):
            disc = 4*size-z*z
            assert classes[disc] == counts[i]
            root = unit_root(z, size, BITS)
            ell = negative_log_quarter(root, BITS)
            value = characters[ell]
            for side in (0, 1):
                if sums[i, side]:
                    encoded[side] ^= value
            if degree % 2:
                continue
            h = 2 << (degree//2)
            a, b = h-z, h+z
            assert a*b == disc and a % 4 == 3 and b % 4 == 1
            scalar = int(classes[disc//9]) if disc % 9 == 0 else 0
            j = int(classes[disc])-scalar if disc % 3 == 0 else 0
            assert restricted[i] == j
            assert (ell % 2 == 1) == (a % 8 == 3 and b % 8 == 5)
            if ell % 2 == 0:
                continue
            checked += 1
            unit = degree & -degree
            assert counts[i] % unit == 0 and j % unit == 0
            expected = [odd_pairs(a) and odd_pairs(b),
                        3*isqrt(a//3)**2 == a and odd_pairs(b)]
            assert sums[i].tolist() == [counts[i]//unit % 2, j//unit % 2] == expected
            for side in (0, 1):
                if expected[side]:
                    selected[side] ^= value
                    hits[side] += 1
        assert tuple(encoded) == product
        history[degree] = encoded
        if degree % 2 == 0:
            for side, previous in enumerate(history[degree//2]):
                assert selected[side] == encoded[side] ^ multiply(previous, previous)
            d = degree//2
            assert len(labels) == 1 << d and checked == 1 << (d-1)
            print("d, parameters, trace classes, selected, pair hits, triple hits",
                  d, size-1, len(labels), checked, *hits)
            row = [size-1, len(labels), checked, *hits]
            totals = [a+b for a, b in zip(totals, row, strict=True)]
    assert totals == [349515, 1022, 511, 111, 30]
    print("Totals for even degrees", totals)
    print("Degrees with both transfer traces checked", len(history))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    check()
    print("CPU seconds", round(process_time()-start, 3))
