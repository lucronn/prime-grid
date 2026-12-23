"""Translated mask, triangular mixture and integer rank controls."""

from collections import Counter

import numpy as np

from character import jacobi
from orbit_rank import first_field
from smooth import row_rank


def triangle_controls():
    total = 0
    for length in range(1, 11):
        size = 2**length
        # Scale the indicator by 2L, so every triangle contributes integers.
        mass = [2*size]+[0]*(size-1)
        loss_counts = Counter({length: 2})
        for loss in range(1, length+1):
            radius = size >> loss
            centers = {radius, size-radius}
            weight = 2 if loss == 1 else 1
            for center in centers:
                loss_counts[loss] += weight*radius
                for offset in range(1-radius, radius):
                    mass[center+offset] += weight*(size//radius)*(radius-abs(offset))
        assert mass == [2*size]*size
        for loss in range(1, length+1):
            assert sum(v for j, v in loss_counts.items() if j >= loss) == 4*size//2**loss
        total += size
    print("exact mixture positions", total)


def indicator_rank(rows, columns, selected):
    return row_rank(sum((i+j in selected) << pos for pos, j in enumerate(columns))
                    for i in rows)


def mask_controls(s):
    p, group = first_field(s)
    width = 2*s-2
    window = 2**width
    remaining = set(range(1, p))
    orbits = []
    while remaining:
        x = min(remaining)
        orbit = {x*h % p for h in group}
        remaining -= orbit
        orbits.append(orbit)
    ranks = []
    for free in range(1, window):
        # The most significant bit of each free run forms the center.
        center = free & ~(free >> 1)
        varying = free ^ center
        starts = np.array([j for j in range(window) if j & ~varying == 0])
        assert len(starts) == 2**(free.bit_count()-center.bit_count())
        support = center + starts[:, None] - starts[None, :]
        assert support.min() >= 1 and support.max() < window
        assert np.all(support & ~free == 0)
        counts = np.bincount(support.ravel(), minlength=p)
        spectrum = np.fft.fft(counts / len(starts)**2)
        assert abs(np.sum(np.abs(spectrum))-p/len(starts)) < 1e-8
        if free.bit_count() == width//2:
            rows = [x for x in range(window) if x & free == 0]
            columns = [j for j in range(1, window) if j & ~free == 0]
            ranks.extend(indicator_rank(rows, columns, orbit) for orbit in orbits)
    print("s, masks, balanced matrices, GF2 rank range",
          s, window-1, len(ranks), min(ranks), max(ranks))


def negative_controls():
    rows, columns = range(0, 64, 8), range(1, 8)
    assert indicator_rank(rows, columns, set(range(1, 64))) == 1
    n, g, q = 145, 7, 5
    assert jacobi(g, n) == -1
    selected = set(range(q, n, q))
    assert {g*x % n for x in selected} == selected
    assert indicator_rank(rows, columns, selected) == q
    print("constant and composite periodic ranks", 1, q)


if __name__ == "__main__":
    triangle_controls()
    for s in (3, 4, 5):
        mask_controls(s)
    negative_controls()
