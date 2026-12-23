"""Reciprocal trace hyperplane formula for a single filtered prime-grid query."""
from math import isqrt
from time import process_time

from flint import ctx, nmod_poly
import numpy as np

from grid_igusa_witt import POLYS
from grid_run_theta import odd_pairs
from grid_translate_family import E, R, J


def field_tables(d):
    q = 1 << d
    period = q-1
    powers = np.empty(period, np.int64)
    value = 1
    for i in range(period):
        powers[i] = value
        value *= 2
        if value >= q:
            value ^= POLYS[d]
    assert value == 1 and len(np.unique(powers)) == period
    logs = np.empty(q, np.int64)
    logs[0] = -1
    logs[powers] = np.arange(period)
    trace = np.zeros(period, np.int64)
    for i in range(d):
        trace ^= powers[(np.arange(period) << i) % period]
    assert trace.max() == 1 and trace.sum() == q//2
    return powers, logs, trace


def product(d, powers, logs, trace):
    """Literal product in F_q[X,Y]/(X^(q-1)-1) on the small fields."""
    period = len(powers)
    limit = (1 << (d-1)) if d <= 7 else d+1
    state = np.zeros((limit+1, period), np.int64)
    state[0, 0] = 1
    for count, i in enumerate(np.flatnonzero(trace), start=1):
        stop = min(limit, count)
        previous = logs[state[:stop]]
        for h in range(d):
            scale = (previous-(i << h)) % period
            terms = np.where(previous == -1, 0, powers[scale])
            state[1:stop+1] ^= np.roll(terms, 1 << h, axis=1)

    tag = (period-1)//3
    assert tag.bit_count() == d//2
    for k in range(1, period):
        w = k.bit_count()
        assert not state[:w, k].any() and state[w, k] == 1
        # One extra selection splits one bit. Only starts of cyclic runs contribute.
        previous = ((k << 1) & period) | (k >> (d-1))
        assert state[w+1, k] == (k & ~previous).bit_count() % 2
    assert state[0, 0] == state[d, 0] == 1 and not state[1:d, 0].any()
    return state


def column_weights(trace):
    """Counts of u with trace(u)=trace(a/u)=1 by cyclic convolution over integers."""
    period = len(trace)
    modulus = 1 << 30
    assert period < modulus
    poly = nmod_poly(trace.tolist(), modulus)
    squares = poly*poly
    return np.array([int(squares[i])+int(squares[i+period]) for i in range(period)],
                    np.int64)


def literal_reader(state, r, c):
    target = (state.shape[1]-1)//3
    exponent = (c << (r-2))-1
    mask = (1 << r)-1
    answer = 0
    for j in range(min(len(state), mask+1)):
        if (j | exponent) == mask:
            answer ^= int(state[j, target])
    return answer


def small():
    comparisons = successes = literals = leading = 0
    for d in range(3, 16, 2):
        powers, logs, trace = field_tables(d)
        weights = column_weights(trace)
        n = len(powers)
        # g(a) = 1 iff a has the requested weight. The coefficient at K
        # in the interpolating polynomial equals the sum of a^(-K) g(a).
        tag = (n-1)//3
        tags = powers[(-tag*np.arange(n)) % n]
        assert np.all(powers[(3*logs[tags]) % n] == powers)
        state = None
        if d <= 9:
            state = product(d, powers, logs, trace)
            leading += n
        heights = np.arange(1, isqrt(4*(n+1))+1, 2)
        z = np.where(heights % 4 == 1, heights, -heights)
        hit = np.array([int(t % 3 != 0 and odd_pairs(4*(n+1)-int(t)**2)) for t in z])
        total = 0
        for r in range(2, d-1):
            for c in (1, 3):
                active = (weights+(c << (r-2))) % (1 << r) == 0
                value = np.bitwise_xor.reduce(tags[active], initial=0)
                expect = hit[(z-1-(c << r)) % (4 << r) == 0].sum() % 2
                assert value == expect
                if d <= 7:
                    assert literal_reader(state, r, c) == value
                    literals += 1
                comparisons += 1
                successes += int(value)
                total += int(active.sum())
        print("Degree, field elements, selected parameter counts", d, n, total)
    assert (leading, comparisons, successes, literals) == (676, 84, 19, 12)
    print("Moment columns, queries, ones, literal readers", leading, comparisons, successes, literals)


def cyclic_support():
    """Count Fourier coefficients directly on two nontrivial small instances."""
    for d, r in ((9, 4), (11, 5), (13, 6), (15, 7)):
        powers, _, trace = field_tables(d)
        period = len(powers)
        weights = column_weights(trace)
        for c in (1, 3):
            indices = np.flatnonzero((weights+(c << (r-2))) % (1 << r) == 0)
            if not len(indices):
                continue
            coefficients = np.empty(period, np.int64)
            for first in range(0, period, 128):
                k = np.arange(first, min(first+128, period))
                terms = powers[(-k[:, None]*indices) % period]
                coefficients[first:first+len(k)] = np.bitwise_xor.reduce(terms, axis=1)
            count = np.count_nonzero(coefficients)
            assert count*len(indices) >= period
            print("Degree, precision, class, support sizes, period",
                  d, r, c, len(indices), count, period)


def prize():
    d = E-2
    m = (d-1)//2
    assert d == 2*m+1 and d >= R+2
    # sqrt(4q/3) < 2^(m+1). Upper bounds on its harmonic sum and half-scale sum.
    assert 10+7*(m+1) < 10*(1 << 27)
    assert 20+7*(m+1) < 20*(1 << 26)
    for c in (1, 3):
        count = (J-c)//4+(J+c)//4+1
        assert count < 1 << 27
    # Coefficient index K has exactly m set bits, alternating from bit 1.
    # A central binomial coefficient is at least 2^d/(d+1).
    leading_floor = d-(d+1).bit_length()
    support_floor = d-(m+1+27+26+27)
    assert (leading_floor, support_floor) == (332192810, 166096339)
    print("Leading layer and folded indicator strict lower exponents",
          leading_floor, support_floor)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    start = process_time()
    small()
    cyclic_support()
    prize()
    print("CPU seconds", round(process_time()-start, 3))
