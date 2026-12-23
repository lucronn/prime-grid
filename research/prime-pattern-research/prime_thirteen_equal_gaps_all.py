"""Count all 169-cell windows by total primes and horizontal prime pairs six apart."""
from pathlib import Path
import sys

from flint import fmpz
import numpy as np

from prime_thirteen import GAP, RESIDUES, SIZE, START, prime_grid

# At most four odd starting sites per row can begin a pair inside the square.
# The even prime 2 cannot start one, since 8 is composite.
RADIX = 64
PLACEMENTS = SIZE-12*GAP-12


def horizontal(bits, length):
    # Differences of byte prefixes give exact counts below 256 even at wraps.
    prefixes = np.empty(len(bits)+1, dtype=np.uint8)
    prefixes[0] = 0
    np.cumsum(bits, dtype=np.uint8, out=prefixes[1:])
    return prefixes[length:] - prefixes[:-length]


def counts(raw, first, rows):
    grid = np.zeros((rows+13, GAP), dtype=np.uint8)
    packed = raw[first:first+len(grid)]
    grid[:len(packed), RESIDUES-1] = np.unpackbits(packed, axis=1, bitorder="little")
    if first == 0:
        grid[0, [1, 2, 4, 6, 10, 12]] = 1
    bits = grid.ravel()[:(rows+12)*GAP+12]
    pairs = horizontal(bits[6:] & bits[:-6], 7)
    totals = horizontal(bits, 13)
    packed_rows = (totals.astype(np.uint16)*RADIX+pairs).reshape(rows+12, GAP)
    accum = np.cumsum(packed_rows, dtype=np.uint16, axis=0)
    accum[13:] -= accum[:-13]
    return accum[12:].ravel()[:PLACEMENTS-first*GAP]


def witness(a):
    values = [[a+r*GAP+x for x in range(-6, 7)] for r in range(13)]
    marked = {v for row in values for v in row if fmpz(v).is_prime()}
    def pairs(gap):
        return sum(v+gap in marked for v in marked)
    return (len(marked), pairs(6), sum(a+r*GAP in marked for r in range(13)),
            pairs(2), pairs(GAP))


def compare_extremes(hits):
    qualifying = []
    for p,q,a in hits:
        total, six, center, twins, vertical = witness(a)
        assert (p,q) == (total,six)
        if q >= 13:
            qualifying.append((a, total, six, center, twins, vertical))
    joint = [hit for hit in qualifying if hit[1] >= 35]
    print("Joint, by central count", len(joint), sorted([r[3] for r in joint]))
    print("Latest joint starts", sorted(joint)[-5:])
    for name, rule in (("six + twins", lambda q,t,v: t >= 7),
                       ("six + vertical", lambda q,t,v: v >= 19),
                       ("all three", lambda q,t,v: t >= 7 and v >= 19),
                       ("exact", lambda q,t,v: (t,q,v) == (7,13,19))):
        matches = [r for r in qualifying if rule(r[2], r[4], r[5])]
        print(name, len(matches), matches[:8])


def main(replay):
    _, raw = prime_grid(1, SIZE)
    hist = np.zeros(170*RADIX, dtype=np.int64)
    height = (PLACEMENTS+GAP-1)//GAP
    maxima = [0, 0]
    locations = [set(), set()]
    hits = []
    for first in range(0, height, 96):
        records = counts(raw, first, min(96, height-first))
        hist += np.bincount(records, minlength=len(hist))
        for idx in np.flatnonzero((records >= 35*RADIX) | (records % RADIX >= 13)):
            hits.append((*divmod(int(records[idx]), RADIX), first*GAP+int(idx)+7))
        for i, metric in enumerate((records//RADIX, records % RADIX)):
            best = int(metric.max())
            if best > maxima[i]:
                locations[i].clear()
                maxima[i] = best
            if best == maxima[i]:
                for idx in np.flatnonzero(metric == best):
                    locations[i].add((*divmod(int(records[idx]), RADIX), first*GAP+int(idx)+7))
    assert hist.sum() == PLACEMENTS and witness(START) == (35, 13, 13, 7, 19)
    observed = ["C %d %d %d" % (*divmod(int(v), RADIX), hist[v]) for v in np.flatnonzero(hist)]
    observed.extend(f"T {p} {q} {a}" for p,q,a in hits)
    for p, q, a in sorted(locations[0] | locations[1]):
        proof = witness(a)
        assert proof[:2] == (p, q)
        print("Maximum at first center, primes, six, center, twins, vertical", a, *proof)
        observed.append(f"M {p} {q} {a}")
    assert sorted(observed) == sorted(Path(replay).read_text().splitlines())
    compare_extremes(hits)
    print("Full replay matched", PLACEMENTS, len(observed), "maxima", maxima, list(map(len, locations)))
    hist = hist.reshape(-1, RADIX)
    print("Primes >35, =35. Pairs >13, =13", hist[36:].sum(), hist[35].sum(),
          hist[:,14:].sum(), hist[:,13].sum())
    print("Joint at least 35 and 13", hist[35:,13:].sum())
    for p, q in zip(*np.nonzero(hist), strict=True):
        if p >= 35 and q >= 13:
            print(p, q, hist[p, q])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep verification enabled")
    main(sys.argv[1])
