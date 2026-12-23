"""Check the mod-four character weights and the two-sign XOR on Mersenne controls."""

from math import gcd
from time import process_time

import numpy as np

from principal_mersenne_quarter import character, sine_signs
from principal_mersenne_runs import factors, lucas, prime_table


def bit(a, n):
    symbol = character(a, n)
    assert symbol
    return int(symbol < 0)


def weight_table(r):
    """Obtain the sawtooth bins at their midpoints independently of the recurrence."""
    bins = []
    for j in range(r):
        scaled = sum(character(a, r)*(r-1-2*((j+a) % r)) for a in range(1, r))
        assert scaled % (2*r) == 0
        bins.append(scaled//(2*r))
    assert bins == bins[::-1] and bins[0] % 2
    assert all((weight-bins[0]-j) % 2 == 0 for j, weight in enumerate(bins))
    return np.array(bins, dtype=np.int64)


def twisted(y, m, r, weights):
    indices = r*((r*y) % m)//m
    return character(m, r)*int(weights[indices].sum())


def downward_flip(y, multiplier, m):
    """The initial residue is above half, its multiple is below half."""
    return (2*y > m) & (2*((multiplier*y) % m) < m)


def direct(m, u, v, weights):
    """Evaluate the original bin sums and the XOR without looking at divisors."""
    assert m < 1 << 24 and u*v < 1 << 16 and gcd(u*v, m) == 1
    mixed = 0
    folded = 0
    single = 0
    seven = 0
    shifted = 0
    count = 0
    for start in range(1, m//2+1, 1 << 16):
        x = np.arange(start, min(start+(1 << 16), m//2+1), dtype=np.int64)
        y = x*x % m
        uy = u*y % m
        vy = v*y % m
        uvy = v*uy % m
        mixed += sine_signs(y, m)-sine_signs(uy, m)-sine_signs(vy, m)+sine_signs(uvy, m)
        folded += int((v*np.minimum(y, m-y)//m-v*np.minimum(uy, m-uy)//m).sum())
        count += int(np.count_nonzero(downward_flip(y, v, m) ^ downward_flip(uy, v, m)))
        if weights is not None:
            seven += twisted(y, m, v, weights)
            shifted += twisted(uy, m, v, weights)
            single += sine_signs(vy, m)-sine_signs(y, m)
    assert mixed % 4 == folded % 2 == 0
    plus, minus = (folded//2) % 2, (mixed//4) % 2
    assert count % 2 == plus ^ minus
    if weights is None:
        return plus, minus, None
    initial = int(weights[0])
    excess = (character(m, v)-1)*initial+2*seven
    assert excess % 2 == single % 2 == (seven-shifted) % 2 == 0
    assert (seven-shifted)//2 % 2 == plus
    assert excess//2 % 2 == (bit(m, v)+(m-1)//2+single//2) % 2
    return plus, minus, excess//2 % 2


def local(parts, u, v, with_bins):
    plus = minus = 0
    low = 0 if with_bins else None
    for q, e in parts:
        term = ((e+1)//2)*bit(u, q)*bit(v, q)
        if q % 8 == 1:
            plus ^= term % 2
            if with_bins:
                low ^= e*bit(q, v) % 2
        else:
            assert q % 8 == 7
            minus ^= term % 2
            if with_bins:
                low ^= (e//2)*(1-bit(q, v)) % 2
    return plus, minus, low


def controls():
    tables = {r: weight_table(r) for r in (7, 11, 19, 23, 31, 43, 47, 59)}
    assert list(tables[7]) == [1, 0, -1, 0, -1, 0, 1]
    cases = [(1 << p)-1 for p in (5, 7, 9, 11, 13, 15, 17, 19, 23)]
    cases += [7**4*23, 7**5, 23**2*31, 23*89**2, 23*31*47, 31*73*89, 89**2]
    count = weighted = 0
    for m in cases:
        parts = factors(m)
        pairs = [(3, 7)] if m > 1 << 18 else [
            (u, v) for v in (*tables, 2, 3, 5, 6, 9, 10, 15, 21, 25, 33) for u in (3, 5, 11, 17)
        ]
        for u, v in pairs:
            if gcd(u*v, m) > 1:
                continue
            observed = direct(m, u, v, tables.get(v))
            assert observed == local(parts, u, v, v in tables)
            count += 1
            weighted += v in tables
            if u == 3 and v == 7 and m in (2047, (1 << 23)-1):
                print("M, plus, minus, H7 low, XOR, prediction", m, *observed,
                      observed[0] ^ observed[1], bit(u, m)*bit(v, m))
    print("moduli, two-sign checks, weighted checks", len(cases), count, weighted)


def rank_check(parts):
    """Check the full character truth table on both inputs."""
    size = 1 << len(parts)
    diag = sum((((e+1)//2) % 2) << i for i, (_, e) in enumerate(parts))
    jac = sum((e % 2) << i for i, (_, e) in enumerate(parts))
    misses = 0
    nonzero = 0
    for a in range(size):
        row = (a & diag) ^ (jac if (a & jac).bit_count() % 2 else 0)
        nonzero += row != 0
        for b in range(size):
            observed = (a & b & diag).bit_count() % 2
            prediction = ((a & jac).bit_count() % 2)*((b & jac).bit_count() % 2)
            assert observed ^ prediction == (row & b).bit_count() % 2
            misses += observed == prediction
    assert size*size-misses == nonzero*size//2
    fourth = sorted(e % 4 for _, e in parts) == [0]*(len(parts)-1)+[1]
    assert (nonzero == 0) == fourth
    assert nonzero == 0 or 2*nonzero >= size
    return nonzero/(2*size)


def predictions():
    trials = []
    fixed = []
    for p in prime_table(113):
        if p < 5:
            continue
        m = (1 << p)-1
        parts = factors(m)
        rate = rank_check(parts)
        if lucas(p):
            assert rate == 0
            continue
        assert rate > 0
        trials.append((p, rate))
        a, b, _ = local(parts, 3, 7, False)
        if a ^ b ^ (bit(3, m)*bit(7, m)):
            fixed.append(p)
    assert rank_check([(7, 4), (23, 1)]) == 0
    print("small composite rates", trials)
    print("rejected by 3 and 7", fixed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    start = process_time()
    controls()
    predictions()
    print("CPU seconds", round(process_time()-start, 4))
