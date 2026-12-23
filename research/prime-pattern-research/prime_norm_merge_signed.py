"""A zero-mean test supported inside a mixed cohort, including signed interval sums."""

from collections import Counter
from itertools import product
from math import gcd

import numpy as np

from prime_norm_merge_padding import tent
from prime_norm_wheel import progression


def witness(q, p, counts):
    n = 11*q//16
    assert len(counts) >= n
    first = (p - 31) * pow(24**2, -1, p*p) % (p*p)
    length = len(range(first, n, p*p))
    width = 1 << ((length + 1).bit_length() - 2)
    u = (np.arange(q) - first) * pow(p*p, -1, q) % q
    hole = tent(u, width - 1, width, q)
    middle = tent(np.arange(q), q//4, q//4, q)
    test = hole - (4*width/q)*middle
    assert test.sum() == 0 and not test[n:].any()
    assert hole[:n] @ counts[:n] == 0
    response = test[:n] @ counts[:n]
    assert response < 0 and response == -(4*width/q) * (middle[:n] @ counts[:n])
    freq = np.fft.fft(test)/q
    assert abs(freq).sum() <= 1 + 4*width/q + 1e-9
    assert abs(freq[::q//width]).max() < 1e-9
    return test


def spectral(q, test, stats):
    """Check each time-frequency bound and every prefix, independently of phase."""
    weights = abs(np.fft.fft(test)/q)
    frequencies = np.flatnonzero(weights > 1e-10)
    valuations = sorted({int(h & -h) for h in frequencies})
    blocks = {}
    for h in valuations:
        blocks[h] = weights[frequencies[(frequencies & -frequencies) == h]].sum()
    for a, b, c, s, odd in product((4, 12, 32, 48), (1, 5), (0, 7),
                                   range(q.bit_length()-1), (1, 3)):
        d = odd << s
        period = q >> s
        x = d*np.arange(period) % q
        labels = (a*x*x + b*x + c) % q
        values = test[labels]
        upper = 0
        for h, mass in blocks.items():
            phase = np.exp(2j*np.pi*((h*labels) % q)/q)
            measured = abs(np.fft.fft(phase) / period).max()
            bound = min(1.0, (2*gcd(period, h*a*(odd**2 << s))/period)**0.5)
            assert measured <= bound + 1e-9
            upper += mass*bound
            stats["complete sums"] += 1
            stats["constant phase"] += abs(phase-1).max() < 1e-9
            stats["wrong stride bound"] += measured > (2*gcd(q, h*a)/q)**0.5 + 1e-9
        # A Fourier coefficient bound for the test, then the interval l1 cost.
        assert abs(np.fft.fft(values)/period).max() <= upper + 1e-9
        assert abs(np.cumsum(values)).max() <= (2+np.log(period))*period*upper + 1e-8
        stats["prefix checks"] += period


def signed_orders(q, counts, test):
    """Subtract two full cycles, then correct positive and negative levels in other orders."""
    n = len(counts)
    indices = np.arange(q)
    target = np.zeros(q, dtype=np.int64)
    target[:n] = counts
    target[n:] = indices[n:] % 7
    actual = np.full(q, 3, dtype=np.int64)
    actual[::2] -= 1
    actual[1::2] -= 1
    absolute_weight = 2
    moment = float(test[::2].sum() * -1 - test[1::2].sum())
    for a, b, sign, heights in ((4, 1, 1, np.maximum(target-2, 0)),
                                 (12, 5, -1, np.maximum(2-target, 0))):
        order = (a*indices**2 + b*indices + 7) % q
        assert len(np.unique(order)) == q
        arranged = heights[order]
        # The integral levels are reconstructed by interval difference arrays.
        changes = np.diff(arranged, prepend=0, append=0)
        absolute_weight += int(changes[changes > 0].sum())
        actual[order] += sign*np.cumsum(changes[:-1])
        prefix = np.cumsum(test[order])
        moment -= sign * (changes[1:] @ prefix)
    assert np.array_equal(actual, target)
    assert moment == test[:n] @ counts
    print("signed reconstruction, entries, absolute weight, test", n, absolute_weight, moment)


def physical():
    e = 111070929
    assert 2 + e < 2**27
    for v in (111070072, 1000000):
        exponent = (e - v - 56)//2 - 28 - 57
        print("maximum valuation, necessary weight exponent", v, exponent)
        assert exponent == (315 if v > 1000000 else 55035351)


def replay():
    stats = Counter()
    counts = np.array(progression(31, 24**2, 11*(1 << 18)//16))
    for q in (256, 1024, 4096):
        for p in (5, 11):
            spectral(q, witness(q, p, counts), stats)
    assert stats["wrong stride bound"] and stats["constant phase"]
    print("signed spectra", dict(stats))
    q = 1 << 18
    signed_orders(q, counts, witness(q, 5, counts))


if __name__ == "__main__":
    physical()
    replay()

