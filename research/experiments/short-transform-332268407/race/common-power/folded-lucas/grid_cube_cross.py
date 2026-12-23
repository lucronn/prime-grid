"""Recover two Prime Grid curves from the same integer points and reuse their primes."""
from collections import Counter
from hashlib import sha256
from math import isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_run_theta import odd_pairs
from grid_sphere_order import layer_flags, mark_mirrors
from grid_sphere_tree import tree, viewer
from grid_strip_lift import (CUTOFF, FIRST, SECOND, TRIAL_MASK, UNRESOLVED_MASK, bands,
                             compile_native, extend, square_hits, valuation)
from grid_translate_family import B, COUNTS, E, J, R
from mersenne_grid_selection import LAST

RECORDS = Path(__file__).with_suffix(".tsv")
SAMPLES = (25, 27, 29)


def line_scan(e, scale, coordinate, u, other):
    """Count points on a whole line before clipping either axis to the viewer."""
    limit = isqrt((1 << e)//scale)
    indices = abs(coordinate)
    counts = np.bincount(indices, minlength=limit+1)
    primitive = np.zeros_like(counts, dtype=bool)
    single = counts[indices] == 1
    primitive[indices[single]] = np.gcd(u[single], other[single]) == 1
    labels = np.arange(1, limit+1, 2)
    if scale == 1:
        labels = labels[labels % 3 != 0]
    values = (1 << e)-scale*labels**2
    visible = values <= LAST
    expected = np.array([bool(fmpz(int(n)).is_prime()) for n in values])
    parity = np.array([odd_pairs(int(n)) for n in values])
    assert np.array_equal(expected, primitive[labels])
    assert np.array_equal(parity, counts[labels] % 2)
    assert np.array_equal(viewer(e, labels[visible], scale), expected[visible])
    visible_labels = labels[visible]
    print("e, scale, visible, odd, single, prime", e, scale, len(visible_labels),
          int(parity[visible].sum()), int((counts[visible_labels] == 1).sum()),
          int(expected[visible].sum()))
    return primitive[indices]


def scan(e):
    u, y, z = np.array(list(tree((e-3)//2)), dtype=np.int64).T
    assert np.all(4*u*u+3*y*y+z*z == 1 << e)
    assert np.all((z-y) % 16 == 4)
    assert np.all((z[::2]-y[::2]) == (z[1::2]-y[1::2]))
    assert np.all((z[1::2]-z[::2]) == (y[1::2]-y[::2]))
    assert np.all((z[1::2]-z[::2]) % 8 == 4)
    col = (1 << e)-z*z
    row = (1 << e)-3*y*y
    cp = line_scan(e, 1, z, u, y)
    rp = line_scan(e, 3, y, u, z)
    inside = (row <= LAST) & (col <= LAST)
    pairs = cp & rp & inside
    counts = np.bincount((cp*1+rp*2)[inside], minlength=4)
    print("Points, visible pairs, neither / column / row / both", len(u), int(inside.sum()), counts.tolist())
    print("Both-prime positions, independence reference", int(pairs.sum()),
          round(float(cp[inside].sum()*rp[inside].sum()/inside.sum()), 2))
    if e == 29:
        assert counts.tolist() == [5735, 1249, 888, 188]
    return y, z, col, row, cp, rp


def strikes(scans):
    """Each prime pixel on the first curve already gives both square roots."""
    occurrences = {}
    for e, (y, z, col, row, cp, rp) in scans.items():
        assert np.all(row[rp] % 8 == 5)
        for k in np.flatnonzero(cp & (col <= LAST) & (col > CUTOFF)):
            q, x = int(col[k]), abs(int(z[k]))
            assert q == (1 << e)-x*x and q % 24 == 7
            both = bool(rp[k] and row[k] <= LAST)
            record = (both, e, x)
            occurrences[q] = max(occurrences.get(q, record), record)
    assert len(occurrences) == 2451
    for q, (both, e, x) in sorted(occurrences.items()):
        center = -pow(2, -R, q)
        offset = x * pow(2, B-e//2, q) % q
        assert offset*offset % q == (1 << 55) % q
        roots = {(center-offset) % q, (center+offset) % q}
        # Independent reconstruction with the large exponent itself.
        w = pow(pow(2, E, q), (q+1)//4, q)
        assert roots == {((v-1)*pow(2, -R, q)) % q for v in (w, -w)}
        for root in sorted(roots):
            first = root-((J+root)//q)*q
            for j in range(first, J+1, q):
                if j % 12 in COUNTS:
                    assert valuation(q, j) == 1
                    yield j, q, e, x, int(both)
    print("Distinct visible column primes above the previous cutoff", len(occurrences))


def recover(native, candidates):
    """Check trial status against both packed reference hashes before updating."""
    strips = bands(native)
    squares = square_hits(strips)
    original = [sha256(), sha256()]
    current = [sha256(), sha256()]
    status = {}
    totals = np.zeros(3, np.int64)
    for a in sorted(COUNTS):
        first, before = layer_flags(a)
        mark_mirrors(first, before)
        layer = extend(native, strips, first, len(before), squares[a])
        assert np.array_equal(FIRST[layer], SECOND[layer])
        flags = np.maximum(before, FIRST[layer])
        del before, layer
        original[0].update(np.packbits(flags == 0, bitorder="little"))
        original[1].update(np.packbits(flags != 2, bitorder="little"))
        for j in candidates:
            if j % 12 == a:
                i = (j-first)//12
                assert 0 <= i < len(flags) and first+12*i == j
                status[j] = int(flags[i])
                flags[i] = 2
        totals += np.bincount(flags, minlength=3)
        current[0].update(np.packbits(flags == 0, bitorder="little"))
        current[1].update(np.packbits(flags != 2, bitorder="little"))
    assert [h.hexdigest() for h in original] == [TRIAL_MASK, UNRESOLVED_MASK]
    assert len(status) == len(candidates)
    counts = Counter(status.values())
    assert totals.tolist() == [15_797_851-counts[0], 1_104_522-counts[1],
                               109_639_315+counts[0]+counts[1]]
    print("Previous trial, square, already excluded", *(counts[i] for i in range(3)))
    print("Updated trial, square, forced, unresolved", *totals, totals[:2].sum())
    print("New trial and unresolved SHA-256", *(h.hexdigest() for h in current))
    return status


def apply(scans):
    hits = sorted(strikes(scans))
    labels = {h[0] for h in hits}
    assert len(hits) == len(labels) == 7073
    print("Divisor matches, distinct labels", len(hits), len(labels))
    with TemporaryDirectory() as folder:
        status = recover(compile_native(folder), labels)
    records = [(*h, status[h[0]]) for h in hits if status[h[0]] < 2]
    assert Counter(status.values()) == {0: 851, 1: 70, 2: 6152}
    assert len({q for _, q, *_ in records}) == 677
    counts = Counter((e, both, flag) for j, q, e, x, both, flag in records)
    print("New by exponent, both lit, previous status", sorted(counts.items()))
    print("First paired example with a new factor", next(r for r in records if r[4] and not r[-1]))
    data = "".join("\t".join(map(str, row))+"\n" for row in records).encode("ascii")
    assert data == RECORDS.read_bytes()
    print("New witnesses, SHA-256", len(records), sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    start = process_time()
    apply({e: scan(e) for e in SAMPLES})
    print("CPU seconds in Python process", round(process_time()-start, 3))
