"""Check orientation-independent degree and sparsity for Mersenne power signs."""

from math import gcd
from time import process_time

import numpy as np
from flint import fmpz

from principal_mersenne_power_sign import orientation, power_array, prediction
from principal_mersenne_runs import factors
from principal_mersenne_seven_low import bit


def anf(table):
    """Boolean truth table to multilinear coefficients, in subset order."""
    coefficients = table.copy()
    stride = 1
    while stride < table.size:
        pairs = coefficients.reshape(-1, 2, stride)
        pairs[:, 1] ^= pairs[:, 0]
        stride *= 2
    return coefficients


def orientations(p):
    m = (1 << p)-1
    y = np.arange(m, dtype=np.int64)

    def rotate(a):
        return ((a << 1) & m) | (a >> (p-1))

    edges = y ^ rotate(y)
    long_runs = edges & ~rotate(edges)
    odd = np.bitwise_count(y) % 2 == 1
    for signs in (orientation(m, "top"), orientation(m, "hash"),
                  odd, odd ^ (np.bitwise_count(long_runs) % 2 == 1)):
        assert not signs[0] and np.all(signs[1:] != signs[:0:-1])
        yield signs


def probe_checks(p):
    m = (1 << p)-1
    x = np.arange(m+1, dtype=np.int64)
    rotate = ((x << 1) & m) | (x >> (p-1))
    y = power_array(x, p, m)
    parts = factors(m)
    pairs = [(u, v) for u in (3, 5, 7, -1) for v in (3, 5, 11, -1)
             if gcd(u*v, m) == 1]
    positive = rejection = checked = 0
    smallest = m
    largest = 0
    for signs in orientations(p):
        residues = x[:-1]
        for u, v in pairs:
            flips = signs & ~signs[residues*pow(v, p, m) % m]
            raw = flips[y] ^ flips[y*pow(u, p, m) % m]
            assert not raw[0] and np.array_equal(raw, raw[::-1])
            assert np.array_equal(raw, raw[rotate])
            expected = prediction(parts, p, u, v)
            assert np.count_nonzero(raw[:m//2+1]) % 2 == expected
            checked += 1
            coefficients = anf(raw)
            assert not coefficients[m] and np.array_equal(coefficients, coefficients[rotate])
            assert np.all(coefficients[m ^ (1 << np.arange(p))] == expected)
            if not expected:
                continue
            positive += 1
            rejection += 1-bit(u, m)*bit(v, m)
            support = np.count_nonzero(coefficients)
            assert support % p == 0
            smallest = min(smallest, support)
            largest = max(largest, support)
            for shift in (0, (m//3) ^ 3):
                full = anf(raw[x ^ shift])
                upper = anf(raw[x ^ shift][1 << (p-1):])
                a = np.count_nonzero(full[:1 << (p-1)])
                b = np.count_nonzero(upper)
                assert a*b >= 1 << (p-1)
                assert np.count_nonzero(full) >= 1 << (p//2)
    print("p, checks, positive, rejecting positive, min/max support", p, checked,
          positive, rejection, smallest, largest)


def uncertainty():
    """Exhaust all full-degree coefficient vectors in dimensions one through four."""
    tested = 0
    for n in range(1, 5):
        size = 1 << n
        masks = [sum(1 << j for j in range(size) if j >> k & 1) for k in range(n)]
        tight = 0
        for a in range(1 << (size-1), 1 << size):
            b = a
            for k, mask in enumerate(masks):
                b ^= (b & mask) >> (1 << k)
            support = a.bit_count()*b.bit_count()
            assert support >= size
            tight += support == size
            tested += 1
        assert tight
    print("full-degree polynomial pairs", tested)


def examples():
    """Choose a one-transition orientation for a prime M and a known generator."""
    for p in (5, 7, 13, 17, 19):
        m = (1 << p)-1
        assert fmpz(m).is_prime()
        h = p//2
        table = np.zeros(m+1, dtype=bool)
        word = (1 << h)-1
        for _ in range(p):
            table[word] ^= True
            table[m-word] ^= True
            word = ((word << 1) & m) | (word >> (p-1))
        support = np.count_nonzero(anf(table))
        assert np.count_nonzero(table[:m//2+1]) == p
        assert support == p*(1 << h)
        parts = factors(m-1)
        v = next(a for a in range(2, m)
                 if all(pow(a, (m-1)//q, m) != 1 for q, _ in parts))
        w = pow(v, p, m)
        r = (m-1)//(2*p)
        signs = orientation(m, "top")
        target = pow(word, 2*p, m)
        value = target
        for _ in range(r):
            value = value*w % m
            signs[value] = False
            signs[m-value] = True
        assert value == m-target and np.all(signs[1:] != signs[:0:-1])
        x = np.arange(m+1, dtype=np.int64)
        y = power_array(x, p, m)
        flips = signs & ~signs[x[:-1]*w % m]
        assert np.array_equal(flips[y] ^ flips[-y % m], table)
        print("balanced orbit p, generator, ANF support", p, v, support)


def weight_checks():
    """Check integer weights, including negatives, on local windows."""
    p = 11
    m = (1 << p)-1
    x = np.arange(m+1, dtype=np.int64)
    repeated = x | (x << p)
    trials = 0
    for width in (1, 2, 3):
        window = (1 << width)-1
        counts = sum((i-4)*((repeated >> i) & window == window) for i in range(p))
        for precision in (1, 2, 3):
            for target in range(1 << precision):
                table = counts % (1 << precision) == target
                support = np.flatnonzero(anf(table))
                assert np.bitwise_count(support).max(initial=0) <= width*((1 << precision)-1)
                trials += 1
    print("weighted feature checks", trials)
    p_min = 335_544_235
    assert (p_min-1)//2-29 == 167_772_088
    assert 64*((1 << 22)-1) < p_min-1 <= 64*((1 << 23)-1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    start = process_time()
    uncertainty()
    examples()
    weight_checks()
    for prime in (5, 7, 11, 13, 17):
        probe_checks(prime)
    print("CPU seconds", round(process_time()-start, 4))
