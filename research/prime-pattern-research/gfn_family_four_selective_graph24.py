"""Bound the live address count of all rectangles of the 40-bit public grid."""

from hashlib import sha256
from math import isqrt
from time import process_time

import numpy as np

import gfn_family_four_even_census_check as census
import gfn_family_four_prune as prune


def ceil_sqrt(value):
    return isqrt(value-1)+1 if value else 0


def public_graph():
    """Every address of a duplicate is available to the hypothetical scheduler."""
    live32 = prune.even.screen()
    x, y = (np.array(list(axis), dtype="<u8") for axis in prune.even.axes())
    keys = [k for k in census.progression() if k >= 256]
    hits = census.direct(x, y, keys)
    assert sha256(hits).hexdigest() == prune.REFERENCE[40][1]
    keep = np.ones(len(live32), dtype=bool)
    keep[census.positions(hits, x, y, live32)] = False
    live = live32[keep]
    del hits, keep, live32
    assert len(live) == 4_093_353 and sha256(live).hexdigest() == prune.REFERENCE[40][2]
    index = prune.addresses(x, y, live)
    multiplicities = np.bincount(index.ravel(), minlength=len(live)+1)[:-1]
    assert multiplicities.min() > 0 and np.count_nonzero(multiplicities == 1) == 3_371_394
    board = index < len(live)
    assert multiplicities.sum() == board.sum()
    i, j = np.nonzero(board[::131, ::103])
    assert np.array_equal(live[index[131*i, 103*j]], x[131*i]*y[103*j])
    print("Real address SHA-256", sha256(np.packbits(board)).hexdigest())
    return board, live


def coefficients(board):
    """Get integer coefficients A, B with at most A*t^2 + B*t occupied cells."""
    n = len(board)
    assert board.dtype == bool and board.shape == (n, n) and 1 <= n <= 2675
    row = board.sum(axis=1, dtype=np.int64)
    col = board.sum(axis=0, dtype=np.int64)
    total = int(row.sum())
    assert int(col.sum()) == total
    dispersion = max(n*int(deg @ deg)-total**2 for deg in (row, col))
    weighted = board @ col
    packed = np.packbits(np.pad(board, ((0, 0), (0, -n % 64))), axis=1).view(np.uint64)
    maximum = fourth = 0
    # Scale the centered Gram matrix by n^3 for exact integer operations.
    # At n <= 2675 each entry in the expansion is O(n^4).
    adjust = n*total*row - n*n*weighted
    constant = n*int(col @ col)-total**2
    for start in range(0, n, 16):
        chosen = slice(start, start+16)
        common = np.bitwise_count(packed[chosen, None, :] & packed[None, :, :]).sum(
            axis=2, dtype=np.int64)
        gram = n**3*common - n*n*row[chosen, None]*row[None, :]
        gram += adjust[chosen, None]+adjust[None, :]+constant
        # Inner product of two explicitly centered integer rows, at scale n^4.
        def centered(i):
            return n*n*board[i].astype(np.int64)-n*row[i]-n*col+total

        if n <= 12:
            vectors = np.stack([centered(i) for i in range(n)])
            assert np.array_equal(n*gram, vectors[chosen] @ vectors.T)
        else:
            for j in (start, (131*start+73) % n):
                assert n*gram[0, j] == centered(start) @ centered(j)
        absolute = np.abs(gram)
        maximum = max(maximum, int(absolute.sum(axis=1).max()))
        # Round absolute entries upward to hundredths before a second norm bound.
        upper = (100*absolute+n**3-1)//n**3
        assert upper.max() <= 100*n
        fourth += int((upper*upper).sum())
    row_bound = ceil_sqrt((maximum+n**3-1)//n**3)
    trace_bound = ceil_sqrt(ceil_sqrt((fourth+9999)//10000))
    norm = min(row_bound, trace_bound)
    linear = ceil_sqrt(dispersion)+norm*n
    quadratic = total-norm*n
    if n > 12:
        print("Addresses, dispersion squared, Gram row, trace scaled", total,
              dispersion, maximum, fourth)
        print("Norm bounds, quadratic and linear coefficients", row_bound, trace_bound,
              quadratic, linear)
        assert quadratic > 0
    return quadratic, linear


def checks():
    rng = np.random.default_rng(20261224133)
    count = 0
    for n in range(1, 8):
        masks = ((np.arange(1 << n)[:, None] >> np.arange(n)) & 1).astype(np.int64)
        sizes = masks.sum(axis=1)
        width = sizes[:, None]+sizes[None, :]
        for board in (np.eye(n, dtype=bool), np.ones((n, n), dtype=bool),
                      rng.random((n, n)) < .69, rng.random((n, n)) < .24):
            a, b = coefficients(board)
            actual = masks @ board @ masks.T
            limit = a*width**2+2*n*b*width
            assert (4*n*n*actual <= limit).all()
            count += actual.size
    print("Exhaustive rectangle checks", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the arithmetic checks")
    checks()
    address, _ = public_graph()
    started = process_time()
    coefficients(address)
    print("Gram calculation CPU", process_time()-started)
