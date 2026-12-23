"""Finite-frequency checks for simultaneous coordinate-residue centering."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd

import numpy as np


def scaled(mod, a, q):
    assert gcd(a, q) == gcd(3, mod) == 1
    length = mod*mod*q
    h = np.arange(length)
    g = gcd(2*a, mod)
    nonzero = wrong = 0
    at_zero = {}
    for weight in (1, 3):
        classes = Counter()
        for z in range(mod):
            signal = np.zeros(length, dtype=complex)
            w = np.arange(z, length, mod)
            signal[w] = np.exp(2j*np.pi*((a*weight*w*w) % length)/length)
            sums = np.fft.fft(signal)/(mod*q)
            mask = (h-2*a*weight*z) % mod == 0
            assert np.max(abs(sums[~mask])) < 1e-10
            assert np.max(abs(sums))**2 <= gcd(2*weight, q)/q+1e-11
            classes[2*a*weight*z % mod] += 1
            wrong += np.count_nonzero((abs(sums) > 1e-10) & ((h-a*weight*z) % mod != 0))
            nonzero += np.count_nonzero(abs(sums) > 1e-10)
            at_zero[weight, z] = sums[0]
        assert classes == Counter({t: g for t in range(0, mod, g)})
    # Test zero-mode projection on the actual primitive oriented fibers.
    fibers = {}
    points = 0
    for u, v, c, d in product(range(1, mod, 4), range(0, mod, 2), repeat=2):
        if gcd(u, v, c, d, mod) > 1:
            continue
        value = at_zero[1, u]*at_zero[1, v]*at_zero[3, c]*at_zero[3, d]
        key = (u*u+v*v+3*c*c+3*d*d) % (2*mod)
        assert abs(value-fibers.setdefault(key, value)) < 1e-10
        points += 1
    return Counter({"modes": 2*length*mod, "nonzero": int(nonzero),
                    "wrong": int(wrong), "zero tests": points})


def labels(m, wheel):
    width = 1 << m
    period = 4*width*wheel
    entries = []
    for u in range(1, period, 4):
        for v in range(0, period, 2):
            n = (u*u+v*v-1)//4
            e = (v*v+2*u*v-u*u+1)//8
            entries.append((u % wheel, v % wheel, n, e))
    counts = Counter()
    fibers = defaultdict(set)
    for a, b, n, e in entries:
        for c, d, j, f in entries:
            if gcd(a, b, c, d, wheel) > 1:
                continue
            key = 4*(n+3*j+1) % (2*period)
            vector = a, b, c, d
            fibers[key].add(vector)
            counts[key, vector, n % width, e % width, (e-3*f) % width] += 1
    for key, vectors in fibers.items():
        expected = 1 if wheel == 1 else (wheel**3-wheel if key % wheel else wheel**3+wheel**2-wheel-1)
        assert len(vectors) == expected
    assert set(counts.values()) == {2}
    assert len(counts) == width**3*sum(map(len, fibers.values()))
    return len(counts)


def production():
    k, odd = 166490646, 47693
    assert 302*36*256*5 < 2**24
    for m, h, tolerance in ((41000000, 0, 1000000), (27000000, 27000000, 2000000)):
        risk = 4*m+2*h+87+2*tolerance+4*odd-k
        individual = 6*m+85+2*tolerance+6*odd-k
        bits = m+2*h
        hits = k-bits-26-odd
        splits = k-2*bits-458-2*odd
        addresses = k-2*bits-522-2*odd
        print("m h c, log risk, log count floors, remaining bits",
              m, h, tolerance, risk, hits, splits, addresses, 166442935-m)
        assert risk == -299787
        if m == h:
            print("Individual residue log risk", individual)
            assert individual == -204403


if __name__ == "__main__":
    checks = Counter()
    for period in (4, 8, 16, 20, 40):
        for a, q in ((1, 1), (2, 3), (3, 4), (5, 2), (period//2, 1), (period, 3)):
            checks.update(scaled(period, a, q))
    assert checks["wrong"]
    print("Frequency checks", dict(checks))
    print("Two-point groups", [labels(m, p) for m, p in ((1, 1), (2, 1), (3, 1), (1, 5), (1, 7))])
    production()
