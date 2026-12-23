"""Bound key isolation after earlier verified strikes under the fixed-sign lift law."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from math import exp, log
from random import Random

from flint import arb, ctx, fmpz
import numpy as np

from gfn_aligned_octet_masks import FIRST_K, grid, private_cells, unpack


DRAWS = 256
CUTOFF = 30
LOWER = .14687


def survival_floor():
    observed, upper = 154527, 157600
    with ctx.workprec(128):
        exponent = upper-observed-observed*(arb(upper)/observed).log()
        assert exponent > 30
        mass = arb(51*upper*1024)/(1023*(1 << 22))
        bound = (-mass).exp()
        assert bound > arb(14687)/100000
        print("All-sign Chernoff exponent, mass ceiling, survival floor",
              float(exponent), float(mass), float(bound))


def small():
    # Condition on a common key. Each equation has its own last field.
    # The fourth equation using c+d closes the dependent rectangle.
    for k in (3, 4, 6, 8):
        counts = Counter()
        for a, b, c, d in product(range(k), repeat=4):
            row = ((a+b) % k, (b+c) % k, (a+d) % k)
            assert (c+d) % k == (row[1]+row[2]-row[0]) % k
            counts[row] += 1
        assert len(counts) == k**3 and set(counts.values()) == {k}
        assert counts[0, 0, 0] > 1
    print("Uniform triples and dependent fourth verified for 3, 4, 6 and 8")


def groups(axis):
    counts = Counter(p for _, fields in axis for p in fields)
    order = sorted(counts, key=lambda p: (-counts[p], p))
    rank = {p: i for i, p in enumerate(order)}
    last = [max(rank[p] for p in fields) for _, fields in axis]
    buckets = defaultdict(list)
    for i, j in enumerate(last):
        buckets[j].append(i)
    return last, list(buckets.values())


def signs(axis, negative):
    return [sum(negative[p] for p in fields) & 1 for _, fields in axis]


def pivots(key_signs, adjacent_signs, adjacency, buckets, parity):
    """OR the qualifying edges for each pivot, then count the pivots by bit slices."""
    width = len(key_signs)
    negative = sum(1 << i for i, sign in enumerate(key_signs) if sign)
    by_sign = [((1 << width)-1) ^ negative, negative]
    planes = [0]*len(buckets).bit_length()
    for bucket in buckets:
        present = 0
        for i in bucket:
            present |= adjacency[i] & by_sign[parity ^ adjacent_signs[i]]
        for j, plane in enumerate(planes):
            planes[j], present = plane ^ present, plane & present
        assert not present
    row_bytes = (width+7)//8
    raw = b"".join(v.to_bytes(row_bytes, "little") for v in planes)
    packed = np.frombuffer(raw, dtype=np.uint8).reshape(len(planes), row_bytes)
    bits = np.unpackbits(packed, axis=1, bitorder="little")
    assert not bits[:, width:].any() and len(planes) <= 7
    return (1 << np.arange(len(planes), dtype=np.uint8)) @ bits[:, :width]


def audit(q, k, key, keys, opposite, adjacency, last, rank):
    """Check one full incident list independently via multiplicativity of Euler powers."""
    main = pow(512*keys[key][0], (q-1)//2, q)
    target = q-1 if k & 1 else 1
    pivots_found = set()
    for i, (v, _) in enumerate(opposite):
        if not (adjacency[i] >> key & 1):
            continue
        if main*pow(v, (q-1)//2, q) % q == target:
            pivots_found.add(last[i])
    assert len(pivots_found) == rank


def study():
    survival_floor()
    small()
    left, right, live, _, _ = grid.population()
    rows = private_cells(left, right, live)
    mat = np.packbits(unpack(left, right, rows).T, axis=1, bitorder="little")
    columns = [int.from_bytes(row, "little") for row in mat]
    assert sum(row.bit_count() for row in columns) == 3_773_997
    sides = [(left, right, rows, *groups(right)), (right, left, columns, *groups(left))]
    histograms = [np.zeros(128, dtype=np.int64) for _ in sides]
    primes = {p for _, fields in left+right for p in fields}
    rng = Random(20261222049)
    ks = []
    proposals = failures = 0
    while len(ks) < DRAWS:
        k = rng.randrange(FIRST_K//2, FIRST_K)
        q = 1+(k << 22)
        proposals += 1
        if not fmpz(q).is_prime():
            continue
        negative = {p: pow(q, (p-1)//2, p) == p-1 for p in primes}
        a, b = signs(left, negative), signs(right, negative)
        worst = 128
        for index, (keys, opposite, adjacency, last, buckets) in enumerate(sides):
            own, other = (a, b) if index == 0 else (b, a)
            ranks = pivots(own, other, adjacency, buckets, k & 1)
            if len(ks) < 4:
                key = int(np.argmin(ranks))
                audit(q, k, key, keys, opposite, adjacency, last, ranks[key])
            histograms[index] += np.bincount(ranks, minlength=128)
            worst = min(worst, int(ranks.min()))
        failures += worst < CUTOFF
        ks.append(k)
    digest = sha256(b"".join(k.to_bytes(8, "little") for k in ks)).hexdigest()
    print("Proposals, primes, positions below threshold, digest", proposals, len(ks), failures, digest)
    visits = 0
    bound = 0
    for histogram, (keys, *_) in zip(histograms, sides, strict=True):
        assert histogram.sum() == len(keys)*DRAWS
        lo, hi = np.flatnonzero(histogram)[[0, -1]]
        mass = sum(int(v)*(1-LOWER)**i for i, v in enumerate(histogram))
        print("Axis, pivots min/max, mean, isolated fraction upper", len(keys), lo, hi,
              float(histogram@np.arange(128)/histogram.sum()), mass/histogram.sum())
        visits += len(keys)*DRAWS
        bound += mass
    print("Visits, expected skipped per position and fraction on panel",
          visits, bound/DRAWS, bound/visits)
    lo, hi = 0., 1.
    for _ in range(60):
        mid = (lo+hi)/2
        term = (1-mid)**DRAWS
        cdf = term
        for j in range(failures):
            term *= (DRAWS-j)*mid/((j+1)*(1-mid))
            cdf += term
        if cdf > .05:
            lo = mid
        else:
            hi = mid
    if failures == 0:
        assert abs(hi-(1-exp(log(.05)/DRAWS))) < 1e-12
    print("95% position exception limit, mean fraction ceiling and gates", hi,
          hi+(1-hi)*(1-LOWER)**CUTOFF, failures == 0, bound/visits < .001)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable mask checks")
    study()
