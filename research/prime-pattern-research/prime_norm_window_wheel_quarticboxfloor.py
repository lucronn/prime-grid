"""Explicit discrepancy and adaptive work bounds for Gaussian modular boxes."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, log2

import numpy as np

from prime_norm_window_wheel_quarticgaussian import LOW, value
from prime_norm_window_wheel_quarticthreeforms import HIGH


def inverse(modulus):
    lookup = [None]*modulus
    for h in range(modulus):
        lookup[(h+4*h*h) % modulus] = h
    assert None not in lookup
    return lookup


def small_fourier():
    comparisons = worst = 0
    for d in (2, 4, 8):
        m = d*d
        root = inverse(m)
        cells = np.arange(m)
        phases = np.exp(2j*np.pi*np.outer(cells, cells)/m)
        for rhs in (0, 1, m//2-1):
            graph = [root[(rhs-s*s) % m] for s in range(m)]
            for group in (range(d), range(0, d, 2), [1]):
                active = [s for s in range(m) if s % d in group]
                direct = phases[:, [graph[s] for s in active]] @ phases[active, :]
                split = np.zeros((m, m), dtype=complex)
                for s in group:
                    slope = -2*s*pow(1+8*graph[s], -1, d) % d
                    for j in range(d):
                        assert graph[s+d*j] == (graph[s]+d*j*slope) % m
                    allowed = (cells[:, None]*slope+cells[None, :]) % d == 0
                    split += d*allowed*np.outer(phases[:, graph[s]], phases[:, s])
                assert np.max(abs(split-direct)) < 2e-10
                for u, v in product(range(m), repeat=2):
                    if u % d:
                        order = u & -u
                        if v % (2*order):
                            assert abs(direct[u, v]) < 2e-10
                        assert abs(direct[u, v]) < 2*order*d+2e-10
                    else:
                        assert v % d == 0 or abs(direct[u, v]) < 2e-10
                    comparisons += 1
            for i in range(2*(d.bit_length()-1)):
                length = 1 << i
                gap = np.minimum(cells, m-cells)
                tent = np.maximum(0, length-gap)
                windows = np.array([np.roll(tent, j) for j in range(m)])
                mass = np.abs(np.fft.fft(tent/length))/m
                for power in range(m.bit_length()):
                    step = 1 << power
                    assert abs(mass[::step].sum()-max(1/step, length/m)) < 1e-12
                # For each translate, take all positive and all negative errors.
                plus = np.zeros((m, m), dtype=np.int64)
                minus = np.zeros_like(plus)
                for s in range(d):
                    block = windows[:, graph[s::d]] @ windows[:, s::d].T
                    error = m*m*block-d*length**4
                    plus += np.maximum(0, error)
                    minus += np.maximum(0, -error)
                assert max(plus.max(), minus.max()) <= d*m*m*length**2
                worst += m*m
    assert 3*(64//4)//4 > 8  # A flat zero graph violates the bound for D=8.
    print("Frequencies, all-translate subset extrema, flat error", comparisons, worst, 12)


def exact_counts(a, v, t, d):
    radius = 1 << (2*a)
    target = (value(a, v, t)-1)//16
    length = radius//8
    m = d*d
    w = np.arange(1, 2*length, dtype=np.int64)
    rhs = (target-w*w) % m
    # Fixed-point iteration gains at least two bits per step.
    h = rhs.copy()
    for _ in range(d.bit_length()-1):
        h = (rhs-4*h*h) & (m-1)
    assert np.all((h+4*h*h-rhs) % m == 0)
    h = np.where(h >= m//2, h-m, h)
    inside = abs(h) < length
    other_h = np.arange(1-length, length, dtype=np.int64)
    keys = (other_h+4*other_h*other_h) % m
    order = np.argsort(keys)
    index = order[np.searchsorted(keys[order], rhs) % len(keys)]
    assert np.array_equal(keys[index] == rhs, inside)
    assert np.array_equal(other_h[index[inside]], h[inside])
    weights = (length-abs(h[inside]))*(length-abs(w[inside]-length))
    # All entries are integers below the exact double mantissa bound.
    assert int(weights.sum()) < 2**53
    raw = np.bincount(w[inside] % d, weights=weights, minlength=d).astype(np.int64)
    unit = length**2
    # The expected tent mass per prefix is d*length²/m².
    expected = d*length**4
    discrepancies = [int(r)*m*m-expected for r in raw]
    plus = sum(max(0, diff) for diff in discrepancies)
    minus = sum(max(0, -diff) for diff in discrepancies)
    ratio = max(plus, minus)/(d*m*m*unit)
    assert ratio <= 1
    return np.bincount(w[inside] % d, minlength=d), ratio


def panels():
    for a in (8, 9, 10):
        x = 1 << a
        totals = np.zeros(4, dtype=np.int64)
        peak = 0
        for v, t in product((-239, -4, 1, 239), (-1, 1)):
            best = None
            previous = None
            for j in (2, 1, 0):
                d = x << j
                count, ratio = exact_counts(a, v, t, d)
                peak = max(peak, ratio)
                totals[j] += d+int(count.sum())
                if previous is not None:
                    assert np.all(previous[:d]+previous[d:] <= count)
                    best = np.minimum(count+1, best[:d]+best[d:])
                else:
                    best = count+1
                previous = count
            totals[3] += int(best.sum())
        assert totals[3] <= min(totals[:3])
        print("Height, fixed and ideal adaptive costs, largest discrepancy / D",
              a, totals.tolist(), peak)


def tilted():
    checks = 0
    for d, width, height, slope in product((16, 32, 64), (8, 32, 64), (4, 16), (-2, -5, -8)):
        m = d*d
        points = [(i, j) for i in range(-width//2, width//2+1)
                  for j in range(-width-height, width+height+1)
                  if abs(8*j-slope*i) <= 4*height]
        count = len(points)
        assert count >= (width-1)*(height-1)
        for i in range(d.bit_length()):
            step = 1 << i
            mod = m//step
            classes = Counter((x % mod, y % mod) for x, y in points)
            pairs = sum(c*c for c in classes.values())
            lhs = pairs*m*m-count*count*step*step
            assert 0 <= lhs <= count*(m*m+2*(width+height)*m*step)
            checks += 1
    print("Tilted nonzero mass checks", checks)


def geometry():
    checked = 0
    for a in (12, 15, 18):
        r = 1 << (2*a)
        for v, t in product((-239, 239), (-1, 1)):
            n = value(a, v, t)
            for j in range(4, 2*a//3+1):
                side = r >> j
                cell = side//4
                for start in (r//8, 3*r//16-cell):
                    def scaled_height(w):
                        return isqrt((n-16*w*w) << 8)
                    left = scaled_height(start)
                    center = scaled_height(start+cell//2)
                    right = scaled_height(start+cell)
                    assert left-right >= 32*cell
                    assert (2*center-left-right-2)*r >= 256*cell*cell//8
                    checked += 1
    print("Curvature and slope intervals", checked)


def physical():
    for a in (LOW, HIGH):
        # rho=1/16. Bound exponents using integer cubes only.
        axis = (4*a-19-16-9)//3
        rotated = (4*a-27-16-24-a.bit_length())//3
        full = (4*a-7)//3-1
        assert 2**a.bit_length() >= a+1
        print("a and floor bits: full box, axis-aligned, rotated", a, full, axis, rotated)
    for i in range(1, 1025):
        z = 1024+i
        assert 16*(2*z*2048**3-z**4) >= 15*2048**4


if __name__ == "__main__":
    small_fourier()
    panels()
    tilted()
    geometry()
    physical()
