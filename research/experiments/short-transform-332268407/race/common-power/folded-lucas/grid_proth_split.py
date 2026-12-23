"""Test predicting the mirror bit after splitting the binary index into two axes."""
from time import process_time

import numpy as np
from flint import fmpz

from proth_binary_interval import POWER
from proth_interval_mirror import Q


def phase_grid(n, stride, m, bits, seed=1):
    """Build the half orbit, including the target in the last cell."""
    rows = 1 << bits
    columns = 1 << (m-1-bits)
    assert n < 2**31 and 0 < seed < n
    lower = np.array([seed*pow(3, -stride*(i+1), n) % n for i in range(rows)])
    upper = np.array([pow(3, -stride*j*rows, n) for j in range(columns)])
    phase = lower[:, None]*upper[None, :] % n
    flat = phase.T.ravel()
    assert flat[-1] == seed*pow(3, -(stride << (m-1)), n) % n
    assert np.all(flat[1:]*pow(3, stride, n) % n == flat[:-1])
    return phase+seed-n


def energy(mask):
    """All singular energies, decreasing and normalized by total pixel energy."""
    values = mask.astype(float)
    singular = np.linalg.eigvalsh(values @ values.T)[::-1]
    assert np.isclose(singular.sum(), mask.sum()) and singular[-1] > -1e-8
    return np.cumsum(singular)/singular.sum()


def matrix_controls():
    m, stride, bits = 21, 55, 8
    for h in (11, 5):
        n = 1 + (h << m)
        prime = bool(fmpz(n).is_prime())
        assert prime == (h == 11)
        differences = phase_grid(n, stride, m, bits)
        assert (differences[-1, -1] == 0) == prime
        for q in (3, 27, 81):
            hits = differences % q == 0
            share = energy(hits)
            half_error = 1+int(np.searchsorted(share, .75))
            print("n, q, set cells, rank-16 energy share, rank for half RMS error",
                  n, q, hits.sum(), round(share[15], 6), half_error)
    # Same common h=55, with much smaller p, for a literal DFT check.
    p = (5 << 13)+1
    assert fmpz(p).is_prime()
    rows = 64
    phase = phase_grid(p, stride, 13, 6)+p-1
    symbols = np.arange(p)
    for q in (3, 9, 27):
        window = ((symbols+1-p) % q == 0).astype(float)
        centered = window-window.mean()
        fourier = np.fft.fft(centered)/p
        assert np.abs(fourier).sum() <= 2+np.log(p)
        bases = phase[:, 0]
        values = centered[(bases[:, None]*symbols) % p]
        gram = values @ values.T/p
        assert np.max(np.abs(gram).sum(axis=1)) <= np.abs(fourier).sum()**2+1e-10
        for i in (0, rows//2, rows-1):
            ratio = pow(int(bases[i]), -1, p)
            for j in range(rows):
                partner = (-int(bases[j])*ratio*symbols) % p
                assert abs(fourier @ fourier[partner]-gram[i, j]) < 1e-10
        sample = centered[phase]
        empirical = sample @ sample.T/sample.shape[1]
        print("DFT control p, q, max Gram difference", p, q, np.max(abs(empirical-gram)))


def bounds():
    """Use strict powers of two, without materializing the large index."""
    exponent = 13_911_800
    rank = 13_911_690
    assert Q == 3**28 < 2**45
    width = 332_192_842
    assert 2 + (width*694+999)//1000 < 2**28
    columns = POWER - 1 - exponent
    error = width//2 + 3*28 - columns
    assert error == -6_955_895
    assert rank+56-exponent == -54
    assert rank//2+error == -50 and rank % 2 == 0
    assert 2**-54+2**-50 < 3/(8*Q)
    print("Log2 rows, columns, tested rank, Gram error bound",
          exponent, columns, rank, error)


if __name__ == "__main__":
    start = process_time()
    matrix_controls()
    bounds()
    print("CPU s", process_time()-start)
