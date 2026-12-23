"""Exact compression checks and refined affine sample thresholds."""

from fractions import Fraction as Q
from itertools import product
from math import factorial, prod
from time import process_time

import numpy as np

from quadratic_line_affine_moments import (
    EPS, HIGH, LOW, RISK, W, binomial, circuits, correction, floor_for,
    price, schedule, zero_tuples,
)


RHO = Q(".08")
FACTOR = Q(".746")


def fourth(weights):
    """Sum of fourth powers of unnormalized Walsh coefficients, one row per law."""
    size = weights.shape[1]
    matrix = np.array([[(-1)**((i & j).bit_count()) for i in range(size)]
                       for j in range(size)], dtype=np.int64)
    return np.sum((weights @ matrix)**4, axis=1)


def complete_law():
    values = (np.arange(256)[:, None] >> np.arange(8)) & 1
    count = np.zeros(256, dtype=np.int64)
    for x, y, z in product(range(8), repeat=3):
        count += values[:, x]*values[:, y]*values[:, z]*values[:, x ^ y ^ z]
    assert np.array_equal(count*8, fourth(values))
    assert all(count[(1 << n)-1] == zero_tuples(n, 4) for n in range(9))
    # Five occupied points can have nonzero characters below half the DC.
    example = values[31]
    spectrum = [sum(int(w)*(-1)**((x & h).bit_count()) for x, w in enumerate(example))
                for h in range(8)]
    assert sum(v**4 for v in spectrum if 2*abs(v) >= 5) < count[31]*8
    print("Three-bit sets, ordered triples, omitted fourth power",
          len(count), len(count)*8**3, sum(v**4 for v in spectrum if 2*abs(v) < 5))


def compression():
    # One table of exact energies lets all 15 directional tests reuse the same sums.
    energy = np.zeros(1 << 16, dtype=np.int64)
    limits = np.array([zero_tuples(n, 4) for n in range(17)])
    pairs = []
    for d in range(1, 16):
        top = 1 << (d.bit_length()-1)
        left = np.array([j for j in range(16) if not j & top])
        pairs.append((left, left ^ d))
    batch = 2048
    for start in range(0, len(energy), batch):
        values = (np.arange(start, start+batch)[:, None] >> np.arange(16)) & 1
        block = fourth(values)//16
        assert np.all(block <= limits[values.sum(axis=1)])
        energy[start:start+batch] = block
    assert all(energy[(1 << n)-1] == limits[n] for n in range(17))
    strict = 0
    for start in range(0, len(energy), batch):
        values = (np.arange(start, start+batch)[:, None] >> np.arange(16)) & 1
        for left, right in pairs:
            x, y = values[:, left], values[:, right]
            dest = ((x | y) << left).sum(axis=1) + ((x & y) << right).sum(axis=1)
            change = energy[dest]-energy[start:start+batch]
            assert change.min() >= 0
            strict += np.count_nonzero(change)
    # Along direction one, orient just the initial singleton to the opposite side.
    mask = sum(1 << i for i in (0, 2, 4, 6))
    assert energy[mask ^ 3] < energy[mask]
    print("Directional checks, strict increases, bad orientation",
          len(energy)*len(pairs), strict, energy[mask], energy[mask ^ 3])


def fractional():
    # Denominator two, with the exact matching mass on a doubled space.
    weights = np.array(list(product(range(3), repeat=8)), dtype=np.int64)
    count = weights.sum(axis=1)
    measured = fourth(weights)
    limits = np.array([zero_tuples(n, 4) for n in range(17)])
    assert np.all(measured <= 16*limits[count])
    failures = np.count_nonzero(measured > 128*limits[count//2])
    assert failures
    print("Fractional inputs, failures after rounding down", len(weights), failures)


def certificate():
    mu = Q(".000027895")
    assert mu*(1+Q(1, 2**99)) < EPS
    exponent = 1700*RHO**2/2
    assert sum(exponent**j/factorial(j) for j in range(16)) > EPS/LOW
    assert 2**80/LOW < 2**104
    edges = (Q(".198"), Q(".417"))
    assert edges[0] < 256*LOW/EPS-1 < 256*HIGH/EPS-1 < edges[1]
    for t in edges:
        assert (1+6*t*t+t**3)/(1+t)**3 < Q(".744")
    assert EPS*(RHO**2+(1-RHO**2)*Q(".744")) + Q(1, 2**80) < EPS*FACTOR
    assert mu*(1+Q(1, 2**1800)) < EPS
    assert mu*Q(1, 2**1800) < (EPS-mu)*FACTOR*EPS*LOW
    print("Relative energy cap, absolute coefficient", float(FACTOR), float(FACTOR*EPS))


def loss(n, method):
    if method == "ceiling":
        counts = Q(n**3, 24), Q(n**5, 720), Q(n**4, 48)
    else:
        counts = circuits(n)
    return FACTOR*correction(n, LOW, *counts, EPS*LOW**3, EPS*LOW**5, EPS**2*LOW**4)


def score(slots, method):
    miss = prod((1+binomial(n, LOW, 6))/2+loss(n, method) for n in schedule(slots))
    return 1-miss-RISK*slots/W


def thresholds():
    for method in ("ceiling", "exact"):
        left, right = 1, 6_000_000
        while left+1 < right:
            n = (left+right)//2
            if score(n, method) < Q(1, 2):
                left = n
            else:
                right = n
        before, after = score(left, method), score(right, method)
        assert before < Q(1, 2) <= after
        assert floor_for(schedule(right), method) < Q(1, 2)
        assert floor_for(schedule(right+1), method) >= Q(1, 2)
        print("Balanced crossing, lengths, adjacent scores, six million",
              method, right, schedule(right), float(before), float(after), float(score(6_000_000, method)))
    price(schedule(right))


if __name__ == "__main__":
    start = process_time()
    complete_law()
    compression()
    fractional()
    certificate()
    thresholds()
    print("Process seconds", process_time()-start)
