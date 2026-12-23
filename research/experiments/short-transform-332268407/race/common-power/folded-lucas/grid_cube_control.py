"""Independent cubic-character and class-number checks on even-degree fields."""
from math import isqrt
from time import process_time

from flint import ctx, fmpz, fq_default_ctx
import numpy as np

from grid_igusa_code import column_weights
from grid_run_theta import odd_pairs


def field(degree):
    """Enumerate generator powers in FLINT's polynomial basis."""
    binary = fq_default_ctx(2, degree, 'x')
    modulus = sum(int(c) << j for j, c in enumerate(binary.modulus().coeffs()))
    size = 1 << degree
    period = size-1
    powers = np.empty(period, np.int64)
    logs = np.full(size, -1, np.int64)
    value = 1
    for i in range(period):
        powers[i] = value
        value <<= 1
        if value >= size:
            value ^= modulus
    logs[powers] = np.arange(period)
    assert value == 1 and logs[0] == -1 and logs[1:].min() == 0
    return powers, logs


def experiment(d):
    """For every a, compute z by field traces, chi by powering and root counts by inversion."""
    q = 1 << d
    h, size = 2*q, q*q
    powers, logs = field(2*d)
    period = size-1
    indices = np.arange(period)
    trace = np.zeros(period, np.int64)
    for i in range(2*d):
        trace ^= powers[(indices << i) % period]
    assert trace.max() == 1 and trace.sum() == size//2
    weights = column_weights(trace)
    # Literal evaluation for each parameter through d=5 and 16 more per larger field.
    support = np.flatnonzero(trace)
    sample = indices if d <= 5 else np.linspace(0, period-1, 16, dtype=np.int64)
    for i in sample:
        assert weights[i] == trace[(i-support) % period].sum()
    z = size+1-4*weights
    assert (np.abs(z) < h).all() and (z % 4 == 1).all()
    chi = powers[indices*(period//3) % period]
    assert np.all(powers[3*logs[chi] % period] == 1)

    # A nonzero root of x^4 + x^3 + a gives u=1/x and a=(1+u)/u^4.
    nonzero = indices[1:]
    a_logs = (logs[1 ^ powers[1:]] - 4*nonzero) % period
    roots = np.bincount(a_logs, minlength=period)
    assert np.array_equal(roots == 1, chi != 1)
    assert np.array_equal(roots == 0, z % 3 == 0)
    assert np.all((roots == 0) | (roots == 1) | (roots == 4))
    bins = (z+h-1)//4
    sums = np.zeros(q, np.int64)
    np.bitwise_xor.at(sums, bins, chi)
    assert sums.max() == 1
    counts = np.bincount(bins, minlength=q)
    noncubes = np.bincount(bins[chi != 1], minlength=q)
    assert counts.min() > 0
    assert np.array_equal(np.bincount(bins[1::3], minlength=q),
                          np.bincount(bins[2::3], minlength=q))
    return counts, noncubes, sums


def forms(limit):
    """Count all reduced forms of odd discriminant -n, allowing nonprimitive forms."""
    numbers = np.zeros(limit+1, np.int64)
    for b in range(1, isqrt(limit//3)+1, 2):
        for a in range(b, isqrt((limit+b*b)//4)+1):
            # c starts at a. Only positive b when a=b or a=c.
            start = 4*a*a-b*b
            numbers[start::4*a] += 1 if a == b else 2
            if a > b:
                numbers[start] -= 1
    return numbers


def genus(n):
    factors = sorted((int(p), exponent) for p, exponent in fmpz(n).factor())
    kernel = [p for p, exponent in factors if exponent % 2]
    p = kernel[-1]
    even = (dict(factors)[p]//2) % 2 == 0
    odd = kernel == [p] and even
    half = p % 3 == 2 and even and (kernel == [3, p] or (kernel == [p] and n % 9 == 0))
    return odd, half


def check(d, classes):
    q = 1 << d
    counts, noncubes, sums = experiment(d)
    first = second = cancelled = 0
    for i, z in enumerate(range(1-2*q, 2*q, 4)):
        a, b = 2*q-z, 2*q+z
        n = a*b
        count = int(classes[n])
        scalar = int(classes[n//9]) if n % 9 == 0 else 0
        noncube = 0 if z % 3 == 0 else count-scalar
        assert counts[i] == count and noncubes[i] == noncube and noncube % 2 == 0
        odd, half = genus(n)
        assert odd == count % 2 and half == (noncube//2) % 2
        assert sums[i] == (odd ^ half)
        x, y = isqrt(b), isqrt(a//3)
        hit_b = x*x == b and x % 3 != 0 and odd_pairs(4*q-x*x)
        hit_a = 3*y*y == a and odd_pairs(4*q-3*y*y)
        assert not (hit_b and hit_a)
        assert sums[i] == (hit_b or hit_a)
        first += hit_b
        second += hit_a
        cancelled += odd and half
    print("d, parameters, traces, B hits, A hits, chi hits, cancellations",
          d, q*q-1, q, first, second, int(sums.sum()), cancelled)
    return (q*q-1, q, first, second, int(sums.sum()), cancelled)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    classes = forms(1 << 20)
    totals = np.sum([check(d, classes) for d in range(1, 10, 2)], axis=0)
    assert totals.tolist() == [279615, 682, 21, 17, 38, 10]
    print("Totals", totals.tolist())
    print("CPU seconds", round(process_time()-start, 4))
