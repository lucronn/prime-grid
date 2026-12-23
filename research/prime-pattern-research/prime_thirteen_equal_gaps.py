"""Verify the equal-difference system and compare two full enumerations."""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from subprocess import run
import sys

import numpy as np
from flint import fmpz, fmpz_mat

from prime_thirteen import START, GAP, SIZE, prime_grid
from prime_thirteen_ranks import expand


def equations():
    cells = [(i, x) for i in range(13) for x in range(-6, 7)
             if fmpz(START+i*GAP+x).is_prime()]
    assert len(cells) == 35
    print("Original rows", {x: [i+1 for i, h in cells if h == x]
                            for x in sorted({x for i, x in cells})})
    # One representative per positive difference suffices since reversing
    # an ordered pair negates its difference.
    by_gap = defaultdict(list)
    for j, k in combinations(range(len(cells)), 2):
        i1, x1 = cells[j]
        i2, x2 = cells[k]
        by_gap[(i2-i1)*GAP+x2-x1].append((j, k))
    eqs = []
    for pairs in by_gap.values():
        a, b = pairs[0]
        for c, d in pairs[1:]:
            row = [0]*len(cells)
            row[b] += 1
            row[a] -= 1
            row[d] -= 1
            row[c] += 1
            eqs.append(row)
    offset = {-6: (-1, 0), -2: (0, 1), 0: (0, 0), 4: (1, 1), 6: (1, 0)}
    basis = [(1, i, *offset[x]) for i, x in cells]
    matrix = fmpz_mat(eqs)
    columns = fmpz_mat(basis)
    assert matrix.rank() == 31 and columns.rank() == 4
    assert (matrix*columns).is_zero()
    # Rows for center 0 and 1, outer right 0 and inner left 0 recover
    # A, D, h and t with no denominators.
    pick = [(0, 0), (1, 0), (0, 6), (0, -2)]
    assert fmpz_mat([basis[cells.index(p)] for p in pick]).det() == 1
    counts = Counter(map(len, by_gap.values()))
    print("Gaps, repeated classes, equations, rank", len(by_gap), len(by_gap)-counts[1],
          len(eqs), matrix.rank(), counts)
    return np.array(basis, dtype=np.int64), list(by_gap.values())


def reduced_systems(basis, groups):
    center = {i for i, row in enumerate(basis) if not any(row[2:])}
    def rank(pairs, cutoff):
        rows = []
        for group in groups:
            if len(group) < cutoff:
                continue
            subset = [(a,b) for a,b in group if pairs(a,b)]
            if len(subset) < 2:
                continue
            a, b = subset[0]
            for c, d in subset[1:]:
                row = [0]*35
                for x, sign in ((a, -1), (b, 1), (c, 1), (d, -1)):
                    row[x] += sign
                rows.append(row)
        return fmpz_mat(rows).rank() if rows else 0

    print("Rank, comparisons only with at least one center endpoint on each gap",
          rank(lambda a,b: a in center or b in center, 2))
    print("Rank by minimum multiplicity",
          [rank(lambda a,b: True, m) for m in range(2, 21)])


def validate(basis, groups, full):
    original = basis @ [START, GAP, 6, -2]
    assert np.all(np.diff(original) > 0)
    widths, distances, increasing, decreasing = [], [], [], []
    fixed, shared = [], []
    faithful = 0
    unique_primes = set()
    pairs = np.array([p for group in groups for p in group])
    first = np.cumsum([0]+[len(g) for g in groups[:-1]])
    repeats = np.repeat(first, [len(g) for g in groups])
    for offset in range(0, len(full), 1024):
        values = full[offset:offset+1024] @ basis.T
        assert 1 <= values.min() and values.max() <= SIZE
        assert np.all(np.diff(np.sort(values, axis=1), axis=1) > 0)
        unique_primes.update(values.ravel().tolist())
        gaps = values[:,pairs[:,1]]-values[:,pairs[:,0]]
        assert np.array_equal(gaps, gaps[:,repeats])
        # All original signed differences remain distinct exactly when
        # representative differences have pairwise different absolute values.
        ordered = np.sort(abs(gaps[:,first]), axis=1)
        faithful += int(np.all(np.diff(ordered, axis=1) > 0, axis=1).sum())
        widths.extend(np.ptp(values, axis=1))
        distances.extend(np.max(abs(values-original), axis=1))
        increasing.extend((np.diff(values, axis=1) > 0).all(axis=1))
        decreasing.extend((np.diff(values, axis=1) < 0).all(axis=1))
        fixed.append(values == original)
        shared.append(np.array([(values == p).any(axis=1) for p in original]).T)
    assert all(fmpz(p).is_prime() for p in unique_primes)
    print("FLINT primes, exact gap equivalences", len(unique_primes), faithful)
    width, dist, inc, dec = map(np.array, (widths, distances, increasing, decreasing))
    fixed, shared = np.vstack(fixed), np.vstack(shared)
    base = (full[:,0] == START) & (full[:,1] == GAP)
    print("Same central line, ascending, descending", base.sum(), inc.sum(), dec.sum())
    print("Number of fixed labels", Counter(fixed.sum(axis=1).tolist()))
    print("Number shared anywhere", Counter(shared.sum(axis=1).tolist()))
    print("Usage by label", fixed.sum(axis=0).tolist())
    print("Usage anywhere", shared.sum(axis=0).tolist())
    print("Overlap in order", Counter(shared[inc].sum(axis=1).tolist()))
    print("Solutions fixing 23 labels", full[fixed.sum(axis=1) == 23].tolist())
    print("Smallest diameter", width.min(), int((width == width.min()).sum()))
    assert (dist == 0).sum() == 1 and width.min() == 12*GAP+12
    for key, take in (("all", dist > 0), ("central", base & (dist > 0)), ("ordered", inc & (dist > 0))):
        for name, metric in (("diameter", width), ("movement", dist)):
            best = metric[take].min()
            winners = full[take & (metric == best)]
            print(key, name, int(best), winners.tolist())


def main(binary, replay):
    basis, groups = equations()
    reduced_systems(basis, groups)
    if sys.byteorder != "little":
        raise RuntimeError("The packed row reader expects little-endian 64-bit words")
    _, raw = prime_grid(1, SIZE)
    lines = "".join(f"{a} {d}\n" for a,d in expand()).encode("ascii")
    result = run([binary], input=raw.tobytes()+lines, capture_output=True, check=True)
    records = sorted(result.stdout.splitlines())
    assert records == sorted(Path(replay).read_bytes().splitlines())
    assert len(records) == len(set(records))
    print("Identical unique records", len(records))
    full = np.array([list(map(int, r.split()[1:])) for r in records if r.startswith(b"F ")])
    outer = {tuple(map(int, r.split()[1:])) for r in records if r.startswith(b"O ")}
    extending = set(map(tuple, full[:,:3]))
    assert extending <= outer
    print("Frames, extendible, complete, oriented central lines",
          len(outer), len(extending), len(full), len(set(map(tuple, full[:,:2]))))
    validate(basis, groups, full)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 3:
        raise SystemExit("Pass the wheel executable and the independent replay with assertions enabled")
    main(*sys.argv[1:])
