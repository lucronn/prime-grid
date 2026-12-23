"""Audit the viewer's fixed rising bands and the 37 to 38 bit holdout."""
from bisect import bisect_left
from collections import Counter
from hashlib import sha256
from math import ceil, exp, gcd, log, log1p, log2, prod
from time import process_time

import numpy as np
from flint import ctx

from grid_diagonal_holdout import STEP, WINNER, signed_offsets
from grid_order_new import BITS, M, SIDE, screen


NEW_BITS = 38
YEAR = 365 * 86_400
RATE = 320_000_000_000
# Independent sorted join using r^(6M) = -1 and r^(2M) != -1.
DIGESTS = {
    37: "df5c8393b3cef0b236eadf3ce5363944115d73429562233925bafdc15aefd63c",
    38: "faeaee38965c4382233f107a267e8b899a7fd9a3dfa7e543fbce1b941461cba5",
}


def residues():
    """Map r−1 to N−1, using both signs when testing the two viewer bands."""
    assert STEP == 2*3*43*127 and 14*M % 126 == 0
    offsets = np.full(STEP, -1, dtype=np.int64)
    for r in range(STEP):
        if gcd(r, STEP) == 1:
            w = pow(r, 2*M, STEP)
            assert pow(w, 7, STEP) == 1
            offsets[r-1] = (w*w-w) % STEP
    sizes = Counter(offsets[offsets >= 0])
    roots = [w for w in range(STEP) if pow(w, 7, STEP) == 1]
    assert set(sizes) == {(w*w-w) % STEP for w in roots}
    assert len(roots) == len(sizes) == 49 and set(sizes.values()) == {216}
    bands = {}
    for name, shift in (("source", 0), ("destination", WINNER)):
        band = {sign*(z+shift) % STEP for sign in (-1, 1) for z in signed_offsets()}
        assert band.isdisjoint(sizes)
        bands[name] = sorted(band)
    print("Candidate offsets, unit preimages per offset", len(sizes), set(sizes.values()))
    return offsets, bands


def occupancy(left, right, first, old, offsets, bands):
    assert all(gcd(x, STEP) == 1 for x in left+right)
    counts = np.zeros((3, STEP), dtype=np.int64)
    right_mod = np.array(right, dtype=np.int64) % STEP
    for u, row in zip(left, first, strict=True):
        base = (u*right_mod-1) % STEP
        active = row == 0
        counts[0] += np.bincount(base, minlength=STEP)
        counts[1] += np.bincount(base[active | (row > old)], minlength=STEP)
        counts[2] += np.bincount(base[active], minlength=STEP)
    assert tuple(counts.sum(axis=1)) == (SIDE**2, 7_160_480, 6_968_892)
    for name, indices in (("all", slice(None)), *bands.items()):
        raw, before, after = counts[:, indices].sum(axis=1)
        print("Base band, raw, old, new, retained %", name, raw, before, after, 100*after/before)
    minimum = []
    for bits, row in zip((0, BITS, NEW_BITS), counts, strict=True):
        occupied = row > 0
        assert np.all(offsets[occupied] >= 0)
        groups = np.zeros(STEP, dtype=np.int64)
        np.add.at(groups, offsets[occupied], row[occupied])
        sizes = groups[groups > 0]
        assert len(sizes) == 49 and sizes.sum() == row.sum()
        print("Bits, min and max per candidate offset", bits, sizes.min(), sizes.max())
        minimum.append(int(sizes.min()))
    return minimum[1:]


def price(u, v, bits, count, smallest):
    """Cost of a full chain if it writes one packed coordinate per scalar bit."""
    r = u*v
    s = (M+1)//2
    width = ceil(4*M*log2(r))
    packed = (width+7)//8
    producer = ceil((2*M-s)*log2(r))
    verifier = ceil((s-1)*log2(r)) + sum(k.bit_length() for k in (r, u, v))
    rate = exp(np.euler_gamma)*bits/width
    tests = ceil(-log(2)/log1p(-rate))
    print("Bits, width, bytes, generic mean, modeled tests, seconds per test, writes per test",
          bits, width, packed, count*rate, tests, YEAR/tests, YEAR*RATE//(tests*packed))
    for label, iterations in (("verify", verifier), ("both", verifier+producer)):
        seconds = packed*iterations/RATE
        draws = YEAR*RATE//(packed*iterations)
        # Uniform sampling within candidate offsets, even given the exact hit counts.
        chance = min(1, count*rate*draws/smallest)
        print(label, "iterations, hours, years for median, annual draws, residue chance ceiling %",
              iterations, seconds/3600, seconds*tests/YEAR, draws, 100*chance)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ctx.threads = 1
    start = process_time()
    offsets, bands = residues()
    left, right, primes, first = screen(NEW_BITS)
    old = bisect_left(primes, 1 << BITS)
    assert (old, len(primes)) == (832, 1674)
    print("New trial primes, uniform retention", len(primes)-old,
          prod(1-4*M/(q-1) for q in primes[old:]))
    minima = occupancy(left, right, first, old, offsets, bands)
    for bits, minimum in zip((BITS, NEW_BITS), minima, strict=True):
        live = (first == 0) | (first > bisect_left(primes, 1 << bits))
        assert sha256(live).hexdigest() == DIGESTS[bits]
        for i in (0, -1):
            price(left[i], right[i], bits, int(live.sum()), minimum)
    print("CPU seconds excluding compiler", process_time()-start)
