"""Exact control of the four-frequency obstruction in small dyadic grids."""

from collections import Counter
from itertools import combinations, permutations
from math import acos, asin, cos, exp, gcd, pi, sin

import numpy as np


def inversion_sign(indices):
    count = sum(i > j for i, j in combinations(indices, 2))
    return (-1)**count


def norm_gap(points):
    """Largest gap between log2 absolute norms of the three pairings."""
    values = []
    for i, j, k in ((1, 2, 3), (2, 1, 3), (3, 1, 2)):
        a = points[:, i]-points[:, 0]
        b = points[:, j]-points[:, k]
        values.append((a & -a)+(b & -b))
    return np.ptp(values, axis=0)


def minors():
    counts = Counter()
    signs = [(order, inversion_sign(order)) for order in permutations(range(4))]
    for m in (4, 8, 16, 32):
        points = np.array([(0, *rest) for rest in combinations(range(1, m), 3)])
        assert np.all(norm_gap(points) > 0)
        pairs = list(combinations(range(4), 2))
        gaps = np.stack([points[:, j]-points[:, i] for i, j in pairs], axis=1)
        half = m//2
        ids = np.arange(len(points))
        roots = np.exp(2j*pi*np.arange(half)/m)
        for ell in range(1, 2*m, 2):
            d = (ell-1)//2
            multipliers = np.array([0, d, d+1, ell])
            distinct = np.all((d*gaps % m != 0) & ((d+1)*gaps % m != 0), axis=1)
            coefficients = np.zeros((len(points), half), dtype=np.int16)
            for order, sign in signs:
                powers = (points @ multipliers[list(order)]) % m
                coefficients[ids, powers % half] += np.where(powers < half, sign, -sign)
            singular = ~np.any(coefficients, axis=1)
            assert not np.any(distinct & singular)
            rows = np.exp(2j*pi*points[:, :, None]*multipliers/m)
            assert np.max(abs(np.linalg.det(rows)-coefficients @ roots)) < 1e-10
            counts["distinct"] += int(distinct.sum())
            counts["collisions"] += int((~distinct).sum())
            counts["singular"] += int(singular.sum())
            counts["singular with distinct entries"] += int((distinct & singular).sum())
    print("Four-row shapes", dict(counts))


def overlap():
    counts = Counter()
    for n in (8, 16, 32, 64, 128):
        angle = np.arange(n)*pi/n
        for ell in range(3, n, 2):
            for step in range(1, n):
                b = -sin(step*pi/n)/sin(ell*step*pi/n)
                if abs(b) >= .8:
                    continue
                f = np.sin(angle)+b*np.sin(ell*angle)
                # The three prescribed zeros are stable to small phase perturbations.
                near = np.sin(angle+1e-14)+b*np.sin(ell*angle-1e-14)
                for signal in (f, near):
                    small = np.flatnonzero(abs(signal) < 1e-11)
                    assert set(small) == {0, step, n-step}
                    gaps = (small[:, None]-small[None, :]) % n
                    assert max(np.bincount(gaps.ravel())[1:]) <= 2
                    counts["exact" if signal is f else "perturbed"] += 1
    print("Three-point examples", counts)


def shifted_pairs():
    counts = Counter()
    for n in (32, 64, 128, 256):
        for p, j in combinations(range(3, n, 2), 2):
            a, b = (j+p)//2, (j-p)//2
            if 2*a == n:
                assert b % 2 == 1
                counts["half-grid"] += 1
                continue
            assert all(freq % n for freq in (a, b, 2*a, 2*b, 3*a, 3*b, a+b, a-b))
            hits = sum(freq % n == 0 for freq in (2*a+b, 2*a-b, a+2*b, a-2*b))
            assert hits <= 1
            counts["resonance" if hits else "ordinary"] += 1
    print("Pair frequencies", counts)


def physical():
    n = 1 << 23
    caps = {3: .1062, 5: .0637, 7: .0455, 9: .0354, 11: .0290, n//2: 1e-6}
    for j, cap in caps.items():
        assert 1/(2*n*sin(j*pi/(2*n)))+1/n < cap
    assert 2**.5/(n*sin(pi/n)) < .451
    assert .451+caps[3]+caps[n//2] < .581
    assert 4/9+caps[3]+caps[11] < .581
    assert .451+caps[5]+caps[7] < .581
    for j in (5, 7, 9):
        a, b = (j+3)//2, (j-3)//2
        divisor = gcd(a, b)
        first, second = a//divisor, b//divisor
        upper = 4/pi**2+8*pi**2/(90*(4*first**2-1)*(4*second**2-1))+j*pi/(4*n)
        print("Low pair", j, upper, upper+caps[3]+caps[j])
        assert upper+caps[3]+caps[j] < .581
    assert .581-.3179 < .265
    assert .334/2+.32/(.334*.318*n) < .17
    assert 4/(2*.318*n)+.32/4 < .17
    for step in range(1, 1025):
        theta = pi*step/2048
        radius = acos(.65*sin(theta))
        assert min(2*radius, radius+acos(.01)-pi/2+theta) > 1.5
    assert 2*asin(.65) < pi-1.5
    assert (1.5/pi-1/n)*.73-(.637+9/n)/2-865/n > .006
    assert .32/.319 > 1 and exp(-1) < .8
    assert exp(-16)*n < .95
    assert 2*(n-1) < 4097*4096
    assert 265**50*2**13 < 318**50
    for k in range(23, 27):
        stride = 1 << (26-k)
        assert 2*(n//stride)+64 < (13 << k)//50
    assert n > 3180*2000*.694
    print("Physical projection, grid and norm margins passed")


def concentrated_rival():
    n = 1 << 23
    assert 100*(.34-100/(.318*n)) > 32
    assert .334*.006*.318*n > 32
    assert n*exp(-6/.319) < .06
    assert 106/(.005*n)+2*asin(.005)/pi+2/n < .0058
    assert (1/3+1/7)/pi+.0058+2/n < .1574
    assert 1574**100*2**101 < 3180**100
    assert (1.5/pi-1/n)*.73-(.637+9/n)/2-21201/n > .006
    for t, j in ((3, 5), (5, 3)):
        candidates = [(q, sign, (2*q*n+sign*j)//t)
                      for q in range(t) for sign in (-1, 1)
                      if (2*q*n+sign*j) % t == 0 and 0 < 2*q*n+sign*j < n*t]
        assert len(candidates) == 1
        q, sign, ell = candidates[0]
        assert q == (t-1)//2 and sign == 1 and ell % 2 == 1
        theta = ell*pi/(2*n)
        assert abs((pi/2-theta)-pi/(2*t)) < 1e-6
        assert cos(.66+1e-6) > .78 and cos(pi/(2*t)+.66) > .37
        assert pi/2 < .54*t-1e-5 < .66*t+1e-5 < 3*pi/2
        # Exact start gaps and minimum sweep, in units of pi/n.
        starts = sorted(ell*r % (2*n) for r in range(t))
        gap = max(y-x for x, y in zip(starts, starts[1:]+[starts[0]+2*n], strict=True))
        sweep = (n//t-1)*j
        assert (sweep-gap)*pi/n > .12
        assert .12*n/(j*pi)-2-600 > .006*n
    spectra = 0
    for m in (32, 64, 128, 256):
        for ell in range(3, m, 2):
            angles = np.arange(m)*ell*pi/m
            phase = (ell*1.23+pi/7) % (2*pi)
            signs = np.where(np.cos(angles-phase) > 0, 1, -1)
            center = np.angle(signs @ np.exp(1j*angles))
            assert abs(np.angle(np.exp(1j*(center-phase)))) <= pi/(2*m)+1e-12
            for t in (3, 5, 7, 9):
                direct = signs @ np.exp(1j*t*angles)
                expected = (-1)**((t-1)//2)*np.exp(1j*t*center)/sin(t*pi/(2*m))
                assert abs(direct-expected) < 1e-9
                spectra += 1
    print("Concentrated rival, direct harmonics", spectra)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable minor and overlap checks")
    minors()
    overlap()
    shifted_pairs()
    physical()
    concentrated_rival()
