"""Interpolate the composite sequence and measure its initial coefficients at full size."""

from hashlib import sha256
from itertools import combinations
from math import gcd, log2, prod
from pathlib import Path
from sys import argv
from time import process_time

import numpy as np
from flint import ctx, fmpz

from proth_cm58wrappartition import (
    FIRST, HIGH as B, N as BEFORE, SIZE, census, mask as prior_mask, pairs,
    read_archive, store, verify,
)
from proth_cm58wrapwalsh import distances, scores_at_size
from proth_eta_window import multiply, rational_degree, section

HIGH = 2*B
ARCHIVE = Path(__file__).with_suffix(".bits")
N = 11_275_849
PAIR_HASH = "8906fdfbb7b8229c4a9348e5fcae9d34195854442dc068b98c7c26058bbcd9d3"
MASK_HASH = "d44616d0a08e722f2d57de1badfb446e65bc6439848506a7c7109011077a6459"


def coefficient(numerator, denominator, index):
    """Binary sections. Squaring the denominator doubles its exponents."""
    degree = denominator.bit_length()-1
    while index:
        product = multiply(numerator, denominator, 2*degree)
        numerator = section(product, 2, index % 2)
        index //= 2
    return numerator & 1


def extrapolate(labels, bound):
    """Use one binary gcd sequence, discarding each positive gcd after reading mod 3."""
    common = prod(labels)
    assert gcd(common, int(fmpz.primorial_ui(bound))) == 1
    assert all(gcd(a, b) == 1 for a, b in combinations(labels, 2))
    cap = 1+sum(2*(n-1) for n in labels)//bound
    assert 2*cap < min(labels)
    code = 0
    for j in range(1, 2*cap+1):
        if gcd(j, common) % 3 == 2:
            code |= 1 << j
    degree, num, den = rational_degree(code, 2*cap)
    assert degree <= cap and degree == den.bit_length()-1
    predictions = [coefficient(num, den, n) == 0 for n in labels]
    return predictions, 2*cap, degree


def controls():
    blocks = (
        [5, 7, 11], [7, 11, 13], [11, 13, 17, 19],
        [5, 7, 13], [11, 19], [41],
    )
    for multipliers in blocks:
        labels = [1+58*(s << 1)**2 for s in multipliers]
        start = process_time()
        found, length, degree = extrapolate(labels, 53)
        elapsed = process_time()-start
        reference = [bool(fmpz(n).is_prime()) for n in labels]
        assert found == reference
        print("s, samples, degree, prime s, CPU", multipliers, length, degree,
              [s for s, hit in zip(multipliers, found, strict=True) if hit], elapsed)


def partition(live, bound):
    """Certify that the requested prefix ends before each possible prime."""
    flags = np.frombuffer(live, dtype=np.uint8)
    cuts = [0, 1 << 16, 1 << 20, 1 << 23, 1 << 24, SIZE]
    for lo, hi in zip(cuts, cuts[1:]):
        total = 0
        for start in range(lo, hi, 1 << 19):
            indices = np.flatnonzero(flags[start:min(hi, start+(1 << 19))])
            s = FIRST+6*(start+indices.astype(np.uint64))
            k = 29*s*s
            total += (int((k >> 32).sum()) << 32) + int((k & 0xffffffff).sum())
        lower = 29*(FIRST+6*lo)**2
        assert 4*total+2*bound < lower*bound
        print("Interval, count, k sum, log2(prefix/2^M) upper, min k lower",
              lo, hi, int(flags[lo:hi].sum()), total, log2(4*total/bound+2), lower)


def holdout(indices, chosen, hist):
    labels = np.unique(indices)
    d = distances(labels, chosen)
    average = hist @ np.arange(len(hist))/BEFORE
    variance = hist @ (np.arange(len(hist))-average)**2 / BEFORE
    error = (variance*(BEFORE-len(labels))/((BEFORE-1)*len(labels)))**0.5
    print("Newly excluded agreement, prior agreement, standardized difference",
          1-d.mean()/26, 1-average/26, (average-d.mean())/error)
    print("Newly excluded by distance", np.bincount(d, minlength=27).tolist())


def extend(live, predictor=None):
    data = pairs(live, prefix=True)
    assert sha256(data.astype("<u4", copy=False)).hexdigest() == PAIR_HASH
    flags = np.frombuffer(live, dtype=np.uint8)
    verify(data, flags, prefix=True)
    nonzero = data[data[:, 0] % 3 == 2]
    print("Nonzero coefficients, first and last with witness", len(nonzero),
          nonzero[0].tolist(), nonzero[-1].tolist())
    if predictor is not None:
        holdout(data[:, 1], *predictor)
    flags[data[:, 1]] = 0
    assert int(flags.sum()) == N and sha256(live).hexdigest() == MASK_HASH
    print("Additional exclusions, total excluded, unresolved, SHA", BEFORE-N, SIZE-N, N, MASK_HASH)
    return live


def mask():
    return read_archive(ARCHIVE, MASK_HASH) or extend(prior_mask())


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    controls()
    basis, distribution = scores_at_size()
    live = prior_mask()
    partition(live, B)
    extend(live, (basis, distribution))
    partition(live, HIGH)
    census(live)
    if "--mask" in argv:
        store(live, ARCHIVE, MASK_HASH)
        assert mask() == live
