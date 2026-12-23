"""Does the viewer's four-way cross predict survival at deeper, unseen cutoffs?"""

from math import isqrt, sqrt
from pathlib import Path
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np
from flint import ctx

from grid_census import LIMIT, MINIMUM, range_data
from grid_shift_transfer import LAST, LEFT, UP, WIDTH, overlap_flags
from grid_strip_holdout import small_primes

BLOCK = 1 << 23
STAGES = (16_381, 1 << 24, 1 << 26)


def read_block(stream, start):
    size = len(STAGES) * (BLOCK//8)
    packed = stream.read(size)
    assert len(packed) == size
    words = np.frombuffer(packed, dtype=np.uint64).astype("<u8", copy=False)
    masks = np.unpackbits(words.view(np.uint8), bitorder="little").reshape(len(STAGES), BLOCK)
    assert np.all(masks[2] <= masks[1]) and np.all(masks[1] <= masks[0])

    # Require all four neighbors to be on the same side of the center.
    positions = np.flatnonzero(masks[0])
    w = 2*(start+positions)+1
    x = (LAST-w) % WIDTH
    keep = (w > UP+isqrt(LAST)) & (w <= LAST-UP) & (x >= LEFT) & (x < WIDTH-LEFT)
    positions, w = positions[keep], w[keep]
    pattern, columns = overlap_flags(w)
    assert np.array_equal(x[keep], columns)
    rows = [np.bincount(pattern[mask[positions] != 0], minlength=16) for mask in masks]
    final = w[(pattern == 15) & (masks[-1, positions] != 0)]
    return np.array(rows), int(final[0]) if len(final) else None


def collect():
    source = Path(__file__).with_name("grid_record_gfn_sieve.cpp")
    with TemporaryDirectory() as directory:
        executable = str(Path(directory) / "sieve")
        run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
             "-Wpedantic", str(source), "-o", executable], check=True)
        blocks, examples = [], []
        with Popen(["rtk", "proxy", executable, "--viewer-masks"], stdout=PIPE) as proc:
            for start in range(0, 1 << 28, BLOCK):
                table, first = read_block(proc.stdout, start)
                blocks.append(table)
                if first is not None:
                    examples.append(first)
            assert proc.stdout.read(1) == b""
            assert proc.wait() == 0
    w = min(examples)
    y, x = divmod(LAST-w, WIDTH)
    print("First final cross (w, x, y), left, up, right, down",
          w, x, y, [w+d for d in (LEFT, UP, -LEFT, -UP)])
    return np.array(blocks)


def compare(name, groups):
    # Compare to random subsets of the same sizes in each stratum.
    n, k, a, observed = np.array(groups, dtype=float).T
    assert np.all(n > 1) and np.all(observed <= a) and np.all(observed <= k)
    hits = int(observed.sum())
    expected = (a*k/n).sum()
    variance = (a*k*(n-a)*(n-k)/(n*n*(n-1))).sum()
    print(name, "crosses, retained, matched, reference SDs",
          int(a.sum()), hits, expected, (hits-expected)/sqrt(variance))
    print("Population, retained, cross and all retention", int(n.sum()), int(k.sum()),
          hits/a.sum(), k.sum()/n.sum())


def census_membership():
    """A separate observational check on the saved unassigned Mersenne list."""
    listed, _, _, _ = range_data()
    assert len(listed) == 2_328_349
    base = list(small_primes(isqrt(LIMIT)))
    groups = []
    checked = 0
    for start in range(332_000_000, LIMIT, 10_000_000):
        stop = min(start+10_000_000, LIMIT)
        prime = np.ones(stop-start, dtype=bool)
        for p in base:
            prime[(-start) % p::p] = False
        exponents = start+np.flatnonzero(prime)
        exponents = exponents[exponents >= MINIMUM]
        left, right = listed.searchsorted([start, stop])
        members = listed[left:right]
        offsets = exponents.searchsorted(members)
        assert np.array_equal(exponents[offsets], members)
        checked += len(members)
        present = np.zeros(len(exponents), dtype=bool)
        present[offsets] = True
        pattern, x = overlap_flags(exponents)
        interior = (x >= LEFT) & (x < WIDTH-LEFT)
        cross = pattern == 15
        assert np.all(interior[cross])
        strata = ((exponents-start)//1_000_000)*24 + exponents % 24
        counts = np.array([np.bincount(strata[mask], minlength=240) for mask in
                           (interior, interior & present, cross, cross & present)]).T
        groups.extend(counts[counts[:, 0] > 0])
    assert checked == len(listed) and sum(row[3] for row in groups) == 7181
    compare("Unassigned census rows", groups)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = monotonic()
    table = collect()
    for cutoff, totals in zip(STAGES, table.sum(axis=0)):
        print("Cutoff, all interior, crosses, counts by flag", cutoff, totals.sum(),
              totals[15], totals.tolist())
    assert table[:, :, 15].sum(axis=0).tolist() == [34_314, 20_215, 18_605]
    for source, target in ((0, 1), (1, 2), (0, 2)):
        totals = table.sum(axis=2)
        groups = np.column_stack((totals[:, source], totals[:, target],
                                  table[:, source, 15], table[:, target, 15]))
        compare(f"{STAGES[source]} to {STAGES[target]}", groups)
    census_membership()
    print("Elapsed seconds", round(monotonic()-start, 3))
