"""Check a sixfold overlap count on the thin norm grid and its visible radius."""
from itertools import product
from math import gcd, isqrt
from time import process_time

import gmpy2
from flint import ctx, fmpz
import numpy as np


def rectangle(k):
    """One of the six rotations of every nonzero point, in pairs of rows."""
    row, col = np.indices((k//2, k))
    s = row+1
    length = np.where(col < s, s, np.where(2*s == k, k, k-s))
    a = np.where(col < s, col+1, col+1-s)
    return a, length-a


def check_label(q, b):
    k = 2*q*b
    n = 1+3*k*k
    assert n % 9 == 1 and n % 7 and not gmpy2.is_power(n)
    prime = int(fmpz(n).is_prime())
    zeta = (1+3*k+n)//2
    assert (zeta*zeta-zeta+1) % n == 0
    units = np.array([pow(zeta, j, n) for j in range(6)])
    a, c = rectangle(k)
    reps = (a+zeta*c) % n
    full = (reps.ravel()[:, None]*units) % n
    coverage = np.bincount(full.ravel(), minlength=n)
    assert coverage[0] == 0 and np.all(coverage[1:] == 1)

    blocked = np.gcd(np.arange(n), n) > 1
    marked = blocked.copy()
    norm = a*a+a*c+c*c
    radii = norm[blocked[reps]]
    first = next((p for p in range(2, isqrt(n)+1) if n % p == 0), None)
    assert (first is None) == bool(prime)
    if prime:
        assert not radii.size
    else:
        assert int(radii.min()) == first

    counts = []
    for weight in range(3):
        if weight:
            for u in units:
                marked |= np.roll(blocked, weight*int(u))
        selected = marked[reps]
        total = int(selected.sum())
        assert int(marked.sum()) == 1+6*total
        assert total % 3 == weight*prime % 3
        inner = (a+c+weight)**2 < (n if prime else first)
        planted = (c == 0) & (a <= weight)
        assert np.array_equal(selected[inner], planted[inner])
        counts.append(total)
    return prime, counts


def reduced():
    for q in (3, 9):
        bs = [b for b in range(1, 60) if gcd(b, 30) == 1
              and (n := 1+12*q*q*b*b) <= 300000 and n % 7]
        labels = [check_label(q, b) for b in bs]
        answers = [0, 0, 0]
        for weights in product(range(3), repeat=len(labels)):
            measured = sum(counts[w] for w, (_, counts) in zip(weights, labels))
            expected = sum(w*p for w, (p, _) in zip(weights, labels))
            assert measured % 3 == expected % 3
            answers[measured % 3] += 1
        print("Q, b, prime positions, answers", q, bs,
              [b for b, (p, _) in zip(bs, labels) if p], answers)
        print("Covered nonzero residues", sum(12*q*q*b*b for b in bs))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    reduced()
    side = isqrt(150_000_000)-2
    print("Full grid inner side and sites", side, side*(side+1)//2)
    print("CPU seconds", round(process_time()-start, 3))
