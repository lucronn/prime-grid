"""Check whether early trial divisors predict later failures on adjacent edges."""
from hashlib import sha256
from math import comb, sqrt
from pathlib import Path
from time import process_time

import numpy as np
from flint import ctx

from grid_eisenstein_monomial import B
from grid_eisenstein_slice import prime_range

FILE = Path(__file__).with_name("grid_eisenstein_150m.bin")
PREFIX_DIGEST = "39db3214aee6e6f3a5b8dd80e34e5f5c4610ad7c4538849a5cfb9a8a4ce2638b"
LIMITS = (75_000_000, 100_000_000, 125_000_000, 150_000_000)
BINS = 8
STRATA = comb(BINS+1, 2)
HIGH = 326


def first_failures(records):
    """Keep the first recorded q per coordinate, including across intervals."""
    a, b, q = records.T
    assert np.all((q > LIMITS[0]) & (q <= LIMITS[-1]) & (q % 3 == 1))
    assert np.all(q[1:] >= q[:-1])
    assert np.all((a < 2*B) & (b < 2*B) & ((a & b & 1) == 1))
    keys = (a.astype(np.uint64) << 32) | b
    coords, first = np.unique(keys, return_index=True)
    earliest = q[first]
    prior = coords[earliest <= 76_000_000].astype("<u8", copy=False)
    assert len(prior) == 15_436 and sha256(prior).hexdigest() == PREFIX_DIGEST
    a, b = coords >> 32, coords & 0xffffffff
    d = (a*a+3*b*b)//4
    assert np.all(d < B**2)
    print("Records, distinct coordinates, repeated exclusions",
          len(records), len(coords), len(records)-len(coords))
    for low, high in zip(LIMITS, LIMITS[1:]):
        rows = (q > low) & (q <= high)
        unique = (earliest > low) & (earliest <= high)
        print("Interval, records, first failures", low, high, rows.sum(), unique.sum())
    return d, np.searchsorted(LIMITS[1:-1], earliest)


def edges(n):
    """All pairs i < j, grouped by the larger endpoint j."""
    for j in range(1, n):
        yield j, slice(j*(j-1)//2, j*(j+1)//2)


def edge_counts(split, d, interval):
    """Join the unique norms to the triangular table of split-prime pairs."""
    norms, index = np.unique(d, return_inverse=True)
    counts = np.zeros((3, len(norms)+1), dtype=np.uint8)
    np.add.at(counts, (interval, index), 1)
    assert np.all(counts.sum(axis=0) <= 4)
    # A sentinel catches products above all observed norms and empty edges.
    norms = np.append(norms.astype(np.int64), B**2)
    table = np.empty((3, comb(len(split), 2)), dtype=np.uint8)
    for j, block in edges(len(split)):
        products = split[j]*split[:j]
        loc = np.searchsorted(norms, products)
        loc[norms[loc] != products] = len(norms)-1
        table[:, block] = counts[:, loc]
    assert table.sum() == len(d)
    return table


def aggregate(split, table):
    """Freeze the training scores. Each edge has four coordinates at entry."""
    n = len(split)
    degree = np.zeros(n, dtype=np.int64)
    for j, block in edges(n):
        failures = table[0, block]
        degree[:j] += failures
        degree[j] = failures.sum()
    assert degree.sum() == 2*table[0].sum()
    order = np.lexsort((split, -degree))
    high = np.zeros(n, dtype=bool)
    high[order[:HIGH]] = True
    print("Training degree min, cutoff, max", degree.min(), degree[order[HIGH-1]],
          degree.max())

    bins = np.arange(n)*BINS//n
    # Within each size stratum, 0 is a clean low-degree pair, 1 a clean
    # high-degree pair, and 2 an edge with one or more training failures.
    totals = np.zeros((2, STRATA, 3, 2), dtype=np.int64)
    moments = np.zeros((2, STRATA, 3), dtype=np.int64)
    for j, block in edges(n):
        train, test, repeat = table[:, block]
        strata = bins[j]*(bins[j]+1)//2 + bins[:j]
        groups = np.where(train > 0, 2, high[j] | high[:j])
        code = 3*strata+groups
        score = np.where(train > 0, 0, degree[j]+degree[:j])
        at_risk = 4-train
        for phase, failed in enumerate((test, repeat)):
            for metric, values in enumerate((at_risk, failed)):
                counts = np.bincount(code, weights=values, minlength=3*STRATA)
                totals[phase, :, :, metric] += counts.reshape(STRATA, 3).astype(np.int64)
            for metric, values in enumerate((score*at_risk, score*score*at_risk, score*failed)):
                sums = np.bincount(strata, weights=values, minlength=STRATA)
                moments[phase, :, metric] += sums.astype(np.int64)
            at_risk = at_risk-failed
    assert totals[0, :, :, 0].sum() == 4*table.shape[1]-table[0].sum()
    assert totals[1, :, :, 0].sum() == totals[0, :, :, 0].sum()-table[1].sum()
    assert np.array_equal(totals[:, :, :, 1].sum(axis=(1, 2)), table[1:].sum(axis=1))
    return totals, moments


def reference(population, first, second, observed):
    """Sum moments for uniform sampling without replacement within strata."""
    size, failed = population.T
    mean = first/np.maximum(size, 1)
    variance = second/np.maximum(size, 1)-mean**2
    expected = (failed*mean).sum()
    sd = sqrt((failed*(size-failed)/np.maximum(size-1, 1)*variance).sum())
    return expected, sd, (observed-expected)/sd


def binary(name, population, exposed):
    first, hits = exposed.T
    expected, sd, z = reference(population, first, first, hits.sum())
    print(name)
    for label, group in (("Exposed", exposed), ("Control", population-exposed)):
        size, failed = group.sum(axis=0)
        print(label, "at risk, failed, rate", size, failed, failed/size)
    print("Expected exposed failures, reference SD, residual in SD", expected, sd, z)


def report(totals, moments):
    for phase, name in enumerate(("Test", "Replication")):
        block = totals[phase]
        print(name, "total at risk and first failures", block.sum(axis=(0, 1)))
        binary("Sibling", block.sum(axis=1), block[:, 2])
        clean = block[:, :2].sum(axis=1)
        binary("Incident", clean, block[:, 1])
        first, second, hits = moments[phase].T
        expected, sd, z = reference(clean, first, second, hits.sum())
        n = clean[:, 1].sum()
        print("Degree sum on clean failed edges, observed mean, expected mean, SD, residual",
              hits.sum()/n, expected/n, sd/n, z)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the transfer replay")
    ctx.threads = 1
    start = process_time()
    assert FILE.stat().st_size % 12 == 0
    records = np.fromfile(FILE, dtype="<u4").reshape(-1, 3)
    print("Input SHA-256", sha256(records).hexdigest())
    d, interval = first_failures(records)
    split = np.array([p for p in prime_range(7, B) if p % 3 == 1], dtype=np.int64)
    assert len(split) == 3259
    table = edge_counts(split, d, interval)
    report(*aggregate(split, table))
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
