"""Test the full 2-adic carry classification using finite group images and lifts."""

from itertools import product

import numpy as np

from dyadic import N_BITS


def polynomial_square(a, unit):
    m = len(a)
    result = [0]*m
    for i, j in product(range(m), repeat=2):
        wrap, t = divmod(i+j, m)
        result[t] += a[i]*a[j]*(2*unit if wrap else 1)
    return result


def valuation(values):
    m = len(values)
    return min((m*((x & -x).bit_length()-1)+i for i, x in enumerate(values) if x), default=10**6)


def approximation(m, d):
    w = [1]+[0]*(m-1)
    if d % 4 == 3:
        step = m//2
        while step:
            w[m-step] = 1
            step //= 2
    return w


def omega_checks():
    count = 0
    for m, d, unit in product((2, 4, 8, 16, 32, 64), (1, 3, 5, 7), (1, 3, 5, 7)):
        error = polynomial_square(approximation(m, d), unit)
        error[0] -= d
        assert valuation(error) >= 2*m-1
        if d % 4 == 3:
            assert valuation(error) == 2*m-1
        count += 1
    print("approximations", count)


def words(m, n):
    values = np.indices((4,)*m, dtype=np.int64).reshape(m, -1)
    residues = np.array([i*n % m for i in range(m)])[:, None]
    levels = np.where(values % 2, m+residues, np.where(values == 2, residues, -m))
    peak = levels.max(axis=0)
    return values, (peak <= 0) | ((peak % 2 == 0) & (2*levels[1::2].max(axis=0) < peak))


def images():
    comparisons = literal = 0
    for m in (2, 4, 8):
        pairs = [(2*m+1, 1)] if m == 8 else product(range(2*m+1, 3*m, 2), (1, 3))
        for n, k in pairs:
            values, prediction = words(m, n)
            assert prediction.sum() == (3*8**(m//2)+4)//7
            squared = np.zeros_like(values)
            for i, j in product(range(m), repeat=2):
                wrap, slot = divmod(i+j, m)
                offset = (i+j)*n//m-i*n//m-j*n//m
                squared[slot] += values[i]*values[j]*(2 >> offset)*(1 if wrap else k)
            # All gaps are >=2. Carries modulo four are the negatives of folded slots.
            shape = (4,)*m
            left = np.zeros(shape)
            left[tuple((-squared) % 4)] = 1
            for d in (1, 3, 5, 7):
                right = np.zeros(shape)
                right[tuple((d*squared) % 4)] = 1
                counts = np.fft.ifftn(np.fft.fftn(left)*np.fft.fftn(right))
                rounded = np.rint(counts.real)
                assert np.max(np.abs(counts-rounded)) < 1e-5
                assert np.array_equal(rounded.ravel() > 0, prediction)
                comparisons += values.shape[1]
                # Each square modulo four only depends on the digit parities.
                binary = squared[:, np.all(values <= 1, axis=0)]
                actual = np.zeros(shape, dtype=bool)
                for term in binary.T:
                    actual[tuple((d*binary-term[:, None]) % 4)] = True
                assert np.array_equal(actual.ravel(), prediction)
                literal += values.shape[1]
        print("degree, possible mod four, total", m, int(prediction.sum()), 4**m)
    print("image comparisons, literal checks", comparisons, literal)


def shift(a, j):
    """Multiply by pi^j for pi^m=2, keeping exact integer coefficients."""
    result = [0]*len(a)
    for i, value in enumerate(a):
        power, slot = divmod(i+j, len(a))
        result[slot] = value << power
    return result


def lifts():
    # For n=9, m=4, k=1 we have alpha=4*pi and u_i=pi^-i.
    m = 4
    values, accepted = words(m, 9)
    count = corrections = 0
    for row in values[:, accepted].T:
        h = list(map(int, row))
        levels = [m+i if v % 2 else i if v == 2 else -m for i, v in enumerate(h)]
        s = max(levels)
        if s <= 0:
            continue
        v = m-1-s//2
        initial = [0]*m
        for level in levels:
            if level >= s//2 and level % 2 == 0:
                initial[m-1-level//2] = 1
        # T=pi^(2m-2) V=(4*pi-1) sum H_j pi^(m-2-j).
        base = [h[2], h[1], h[0], h[3]//2]
        assert h[3] % 2 == 0
        target = [4*x-y for x, y in zip(shift(base, 1), base)]
        for d in (1, -5, 5, -1):
            w = approximation(m, d)
            x = initial[:]
            y = [0]*m
            for t in range(12*m+1):
                error = [a-d*b-c for a, b, c in zip(polynomial_square(x, 1),
                                                     polynomial_square(y, 1), target)]
                order = valuation(error)
                assert order >= m+v+t
                if t < 12*m and order == m+v+t:
                    y = [a+b for a, b in zip(y, shift([1, 0, 0, 0], t))]
                    x = [a+b for a, b in zip(x, shift(w, t))]
                    corrections += 1
            count += 1
    print("Hensel witnesses, corrections", count, corrections)


def target():
    m = 1 << 20
    assert N_BITS >= 2*m
    # One product of eight per two cells, with a leading constant 3/7.
    assert m >= 4 and 2*(3*8**2+4) < 7*8**2
    print("target degree, fraction smaller than 2^(-b)", m, m//2+1)


if __name__ == "__main__":
    omega_checks()
    images()
    lifts()
    target()
