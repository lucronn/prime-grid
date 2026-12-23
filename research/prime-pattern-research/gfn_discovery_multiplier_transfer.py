"""Test cross-power prime-yield ranking at fixed five-set splits and fixed screening depth."""

from argparse import ArgumentParser
from math import comb, log, sqrt
from time import process_time

from flint import fmpz
from gmpy2 import bincoef
import numpy as np

import gfn_discovery_parity_grid as grid
import gfn_discovery_yield42 as panel
from gfn_axis_separation import factor
from gfn_core_rank import certify


ORDER = (608, 634, 586, 578, 472, 622, 520, 532, 460, 536, 524, 574, 560, 638, 488,
         548, 484, 616, 464, 550, 458, 508, 614, 530, 494, 562, 554, 478, 542, 610,
         476, 506, 544, 482, 470, 566, 590, 584, 572, 580, 502, 466, 626, 538, 604,
         620, 518, 598, 490, 526, 512, 596, 602, 556, 496, 628, 632, 568, 592, 500, 514)
FROZEN = {
    4: (
        "8b41212ea7381d449759924efeef90bc1e792f1f3edeec1d91e9c6167a0da445",
        "26cf8725833a12228ce699b8a02626bacb4aca62e2b6024742ab1bb8b42a1017",
        "0c1f953cab437280a52a2e74818224a584e7cdde8eaf7d7a1a5fa4033b6ed213",
        "730e4e5860403033656c969cb62c390fe2a4cf021e06bb37a55cbe691b455b0a",
    ),
    8: (
        "07a5235482abb3b85e12d29b8be7715c956710b1b3205f4792385ec5e1872f6d",
        "7bebc0a7ec58a1f9090479117a2b8aacd91c2b77ab015aca5f60e417cc155fb2",
        "6840ba8013b65506be06573ab8895981fa59c846c67e93383e51637a30e06ff1",
        "853bf9fa42b1e855b85102defe095be5e8dec09519286e7bc776becb9a1ad86e",
    ),
}
POSITIVE = {
    4: (
        "9c0e559c3fb11fd498d61b22e2a87dca668d39d7acf28399122451f8999cacdd",
        "49966fc0af471e4a774d1cdf45e8015a1ebd2623451bcfed3347d6fbdc8a79fc",
    ),
    8: (
        "35d9fc37bb6bc541a54b1570793576b77d3b66e3482c70edb150040ae423591a",
        "37f39989414f86228f88785a791cf08bf117dcb3f40401b27980ba50502f15e6",
    ),
}


def tags_for_cells(columns, rows):
    rng = np.random.Generator(np.random.PCG64(panel.SEED))
    tags = rng.integers(0, 16, size=comb(len(grid.VARIABLE), 5), dtype=np.uint8)
    groups = np.full((grid.SIZE, grid.SIZE), 255, dtype=np.uint8)
    for row, mask, ranks in grid.family_ranks(columns, rows, grid.unpack(r.unique for r in rows)):
        groups[row, mask] = tags[ranks]
    assert (groups < 16).sum() == 5_801_814
    return groups


def training(columns, rows, groups):
    begin = process_time()
    left = np.array([log(key) for key, _ in columns])
    right = np.array([log(r.key) for r in rows])
    multipliers = np.array([r.d for r in rows])
    residual = np.zeros(1+max(multipliers))
    variance = np.zeros_like(residual)
    for degree, selected in ((2, groups < 2), (4, groups == 2)):
        assert panel.fingerprint(np.flatnonzero(selected)) == panel.FROZEN[degree][0]
        for bits, cells in panel.cut(columns, rows, degree, selected):
            assert panel.fingerprint(cells) == panel.FROZEN[degree][bits]
        assert bits == 14
        hits = panel.prove(columns, rows, degree, cells)
        i, j = divmod(cells, grid.SIZE)
        weights = 1/(left[j]+right[i])
        p = weights*(len(hits)/weights.sum())
        np.add.at(residual, multipliers[hits//grid.SIZE], 1)
        np.subtract.at(residual, multipliers[i], p)
        np.add.at(variance, multipliers[i], p*(1-p))
    active = np.flatnonzero(variance)
    assert len(active) == 61 and set(active) == set(multipliers)
    z = residual[active]/np.sqrt(variance[active])
    order = tuple(map(int, active[np.argsort(z)]))
    print("Training score range, smallest gap", z.min(), z.max(), np.diff(np.sort(z)).min())
    print("Order", order, "CPU seconds", process_time()-begin)
    return order


def deeper(columns, rows, degree, cells):
    """Compare powered keys for exactly the additional half bit."""
    left = [key for key, _ in columns]
    right = [row.key for row in rows]
    i, j = divmod(cells, grid.SIZE)
    keep = np.ones(len(cells), dtype=bool)
    for q in panel.PRIMES:
        if q > 23170:
            break
        if q < 16384 or q % (2*degree) != 1:
            continue
        a = np.array([pow(x, degree, q) for x in left], dtype=np.int64)
        b = np.array([pow(x, degree, q) for x in right], dtype=np.int64)
        keep &= (a[j]*b[i]) % q != q-1
    return cells[keep]


def predict(columns, rows, selected, degree, order):
    begin = process_time()
    bits, cells = list(panel.cut(columns, rows, degree, selected))[-1]
    assert bits == 14
    screened = process_time()
    rank = np.array([order.index(row.d) for row in rows])
    ties = (cells.astype(np.int64)*2654435761+20261222) % (1 << 32)
    sorted_positions = np.lexsort((ties, rank[cells//grid.SIZE]))
    r = len(cells)//20
    flags = np.sort(cells[sorted_positions[:r]])
    retained = np.sort(cells[sorted_positions[r:]])
    ranked = process_time()
    rng = np.random.Generator(np.random.PCG64(202612220600+degree))
    control = np.sort(rng.choice(retained, size=2*r, replace=False))
    start_direct = process_time()
    deep = deeper(columns, rows, degree, cells)
    elapsed = process_time()-start_direct
    digests = tuple(panel.fingerprint(s) for s in (cells, flags, control, deep))
    print("Power, raw, screened, flags, controls, deeper", degree, selected.sum(),
          len(cells), r, len(control), len(deep))
    print("Screen, rank, extra direct CPU seconds", screened-begin, ranked-screened, elapsed)
    print("Mask digests", degree, digests)
    assert digests == FROZEN[degree]
    # Approximate detection threshold for a difference of two rare proportions.
    positive_rate = panel.EULER*14/(degree*158.6)
    delta = (2.32635+.84162)*sqrt(1.5*(1-positive_rate)/(r*positive_rate))
    print("Expected flags positive, 80% detectable relative deficit, lift",
          r*positive_rate, delta, 1/(1-r/len(cells)*delta))
    return len(cells), flags, control, deep


def lower_count(n, successes, draws, x):
    """Number of size-draws subsets containing at most x successes."""
    lo = max(0, draws+successes-n)
    if x < lo:
        return 0
    if x >= min(draws, successes):
        return bincoef(n, draws)
    weight = bincoef(successes, lo)*bincoef(n-successes, draws-lo)
    total = weight
    for k in range(lo, x):
        weight = (weight*((successes-k)*(draws-k)))//((k+1)*(n-successes-draws+k+1))
        total += weight
    return total


def interval(n, draws, observed):
    total = bincoef(n, draws)

    def first_below(maximum, cutoff):
        lo, hi = -1, n+1
        while hi-lo > 1:
            m = (lo+hi)//2
            if 80*lower_count(n, m, draws, maximum) < cutoff:
                hi = m
            else:
                lo = m
        return hi

    # P(X >= observed) >= .0125 and P(X <= observed) >= .0125.
    low = first_below(observed-1, 79*total+1)
    high = first_below(observed, total)-1
    assert observed <= low <= high <= n-draws+observed
    return low, high


def analyze(n, deep, r, missed, observed):
    paid = n-r
    low, high = interval(paid, 2*r, observed)
    high = min(high, deep-missed)
    assert low <= high and observed > 0
    estimate = observed*paid/(2*r)
    tail = lower_count(3*r, observed+missed, r, missed)/bincoef(3*r, r)
    print("Paid quota, omitted, retained sample hits, estimated kept and interval, permutation tail",
          paid, missed, observed, estimate, (low, high), float(tail))
    for baseline in (n, max(paid, deep)):
        ratios = [baseline/paid*k/(k+missed) for k in (low, estimate, high)]
        print("Baseline, lift (low, estimate, high), expected misses at estimated total",
              baseline, ratios, (1-paid/baseline)*(estimate+missed))
    print("Estimated recall", estimate/(estimate+missed))
    return (n*estimate >= 1.01*paid*(estimate+missed) and n*low > paid*(low+missed)
            and tail < .01 and max(paid, deep)*estimate > paid*(estimate+missed))


def validate(columns, rows, degree, case):
    n, flags, control, deep = case
    row_parts = [tuple(factor(row.d).elements())+tuple(grid.VARIABLE[j] for j in row.pair)
                 for row in rows]
    col_parts = [tuple(grid.VARIABLE[j] for j in triple) for _, triple in columns]
    assert all(fmpz(q).is_prime() for pieces in row_parts+col_parts for q in pieces)
    counts = []
    start = process_time()
    for k, ids in enumerate((flags, control)):
        investigate = np.intersect1d(deep, ids, assume_unique=True)
        hits = []
        for cell in investigate.tolist():
            i, j = divmod(cell, grid.SIZE)
            base = rows[i].key*columns[j][0]
            if certify(base, degree, row_parts[i]+col_parts[j]) is not None:
                hits.append(cell)
        digest = panel.fingerprint(hits)
        print("Degree, arm, audited, proof inputs, positives and digest", degree, k, len(ids),
              len(investigate), len(hits), digest, flush=True)
        assert digest == POSITIVE[degree][k]
        counts.append(len(hits))
    print("Proof CPU seconds", process_time()-start)
    print("Pass", analyze(n, len(deep), len(flags), *counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable split and proof checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--train", action="store_true")
    cli.add_argument("--labels", action="store_true")
    args = cli.parse_args()
    columns = grid.axis()
    rows = grid.select(columns)
    groups = tags_for_cells(columns, rows)
    order = training(columns, rows, groups) if args.train else ORDER
    assert order == ORDER
    cases = {degree: predict(columns, rows, (groups == a) | (groups == a+1), degree, order)
             for degree, a in ((4, 3), (8, 5))}
    if args.labels:
        assert set(FROZEN) == set(cases) and order == ORDER
        for degree, case in cases.items():
            validate(columns, rows, degree, case)
