"""Check weighted direction sums by integer displacement tables and direct phases."""

from collections import Counter
from itertools import product

import numpy as np

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelblocks import direction_weight
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph import graph, phase


def labels(grad, k):
    return tuple(value*pow(grad[3], -1, 1 << bits) % (1 << bits)
                 for value, bits in zip(grad[:3], (k, k, k+1), strict=True))


def histogram(period, index, f, start):
    """Orthogonality in the two unused axes leaves one full displacement."""
    out = np.zeros((3, period), dtype=np.int64)
    displacement = np.arange(period)
    for first in range(0, period//8, 32):
        z = np.arange(first, min(first+32, period//8))[:, None]
        offsets = (f[0]-f-(start+8*z)*displacement) % period
        for power in range(3):
            weights = np.broadcast_to(z**power, offsets.shape)
            sums = np.bincount(offsets.ravel(), weights.ravel(), minlength=period)
            out[power] += sums.astype(np.int64)
    out -= np.roll(out, period//2, axis=1)
    assert np.all(out % period == 0), index
    return out//period


def axis(chart, u, i, j, stats):
    period = 1 << j
    k = j//2+1
    depth = k+int(i == 2)
    high = period >> depth
    point = list(u)
    point[i] += np.arange(period)
    f, grad = graph(*point, chart, period)
    eta = np.array([int(a)*pow(int(b), -1, 1 << depth) % (1 << depth)
                    for a, b in zip(grad[i], grad[3], strict=True)])
    start = int(eta[0] % 8)
    assert np.all(eta % 8 == start)
    raw = histogram(period, i, f, start)
    expected = np.zeros_like(raw)
    roots = Counter()
    for w in range(high):
        base = int(eta[w])
        for upper in range(high):
            alpha = base+(upper << depth)
            z = (alpha-start)//8
            t = int(f[0]-f[w]-alpha*w) % period
            if w:
                r = high.bit_length()-(w & -w).bit_length()
                assert t and (t & -t) == 1 << (j-2*r)
                if upper < (1 << r):
                    roots[t] += 1
            for d, value in enumerate((1, z, z*z)):
                expected[d, t] += value
                expected[d, t ^ (period//2)] -= value
    assert max(roots.values()) <= 4
    assert np.array_equal(expected, raw*high)
    stats["root max"] = max(stats["root max"], max(roots.values()))
    rho = np.zeros(period, dtype=np.int64)
    rho[0], rho[period//2] = 1, -1
    width = 1 << (k-3)
    b = int(eta[0]//8) % width
    for degree in range(3):
        prediction = rho*b**degree
        if degree == 1 and i != 2:
            prediction[::period//4] += width//2
        assert np.all((raw[degree]-prediction) % width == 0)
        stats["univariate"] += period
    stats["outside linear"] += int(np.count_nonzero(raw[1, rho == 0]))
    stats["last bit"] += int(np.count_nonzero((raw[1]-rho*b) % width))
    # Every nonzero offset of odd valuation below the final lift cancels.
    t = np.arange(1, period)
    keep = np.zeros(period, dtype=bool)
    for bit in range(1, j-1, 2):
        keep[1:] |= (t & -t) == 1 << bit
    assert not np.any(raw[:, keep])
    stats["clean offsets"] += int(keep.sum())


def mixed(chart, u, j, stats):
    """Compare a two-axis product with the shifted single-axis formula."""
    period = 1 << j
    k = j//2+1
    high = period >> k
    modulus = 1 << (j-6)
    f0, gradient = graph(*u, chart, period)
    label0 = labels(gradient, k)
    numerator = np.zeros(period, dtype=np.int64)
    singles = np.zeros(period, dtype=np.int64)
    size = high*high
    for v, w in product(range(high), repeat=2):
        shifted = u[0]+v, u[1]+w, u[2]
        root, g = graph(*shifted, chart, period)
        a, b, _ = labels(g, k)
        for p, q in product(range(high), repeat=2):
            h1, h2 = a+(p << k), b+(q << k)
            t = (f0-root-h1*v-h2*w) % period
            value = (h1//8)*(h2//8)
            numerator[t] += value
            numerator[t ^ (period//2)] -= value
            if w == 0 and q == 0:
                single = (h1//8)*(b//8)*high
                singles[t] += single
                singles[t ^ (period//2)] -= single
            if v == 0 and p == 0:
                single = (a//8)*(h2//8)*high
                singles[t] += single
                singles[t ^ (period//2)] -= single
    base = (label0[0]//8)*(label0[1]//8)*size
    singles[0] -= base
    singles[period//2] += base
    assert np.all(numerator % size == 0)
    assert np.all((numerator-singles) % (size*modulus) == 0)
    stats["mixed"] += period
    stats["differ above precision"] += int(np.count_nonzero(numerator-singles))
    if j == 8:
        explicit = np.zeros(period, dtype=np.int64)
        for z in product(range(period//8), repeat=3):
            freq = tuple((a % 8)+8*b for a, b in zip(label0, z, strict=True))
            angle = phase((*freq, 1), chart, j)-sum(a*b for a, b in zip(freq, u, strict=True))-f0
            for t in range((-angle) % (period//8), period, period//8):
                explicit[t] += z[0]*z[1]*direction_weight(j, (angle+t) % period)
            stats["direct directions"] += 1
        assert np.array_equal(numerator*(1 << (3*(j-2)//2-1)), explicit*size)


if __name__ == "__main__":
    totals = Counter()
    for chart in product(range(2), repeat=2):
        for j in (8, 10, 12):
            point = (j-9, 5+chart[0], -3+chart[1])
            for i in range(3):
                axis(chart, point, i, j, totals)
            if j == 8 or j == 10 and chart == (1, 0):
                mixed(chart, point, j, totals)
    print("Moment controls", dict(totals))
