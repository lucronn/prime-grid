"""Check the original square either on a Mersenne number or around its exponent."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import gcd
from pathlib import Path
from time import process_time

from flint import fmpz
import numpy as np

from prime_thirteen_compatibility import CENTER, GRID, original
from prime_thirteen_coverage import (
    ARCHIVE, REPORTS, exact_upper_tail, quarter_law, read_snapshot, summarize, top_quarter,
)
from prime_thirteen_coverage_replay import MILLION, RANGES, records
from prime_thirteen_exponents import segment
from structure import primes_through


MARKS = sorted(original() - {0})
PIXEL_DIGEST = "9aec5c07aa5dc7275572076297538f0986e8be1e57291620a0e23d8928f589b1"
PERIOD = 27_720
POLICIES = ("uniform", "overlap", "column", "through32", "density")


def output_bound():
    """Compare a modular doubling table with direct powering at each unit."""
    primes = primes_through(43)[1:]
    assert len(MARKS) == 34 and len(GRID) == 169
    assert all(pow(2, PERIOD, q) == 1 for q in primes)
    allowed = np.ones((PERIOD, len(MARKS)), dtype=bool)
    for q in primes:
        value = 1
        cycle = []
        while not cycle or value != 1:
            cycle.append(value)
            value = 2 * value % q
        assert PERIOD % len(cycle) == 0
        offsets = np.array(MARKS)
        table = (np.array(cycle)[:, None] - 1 + offsets) % q != 0
        allowed &= np.tile(table, (PERIOD // len(cycle), 1))

    counts = {r: Counter() for r in (1, 3, 5, 7)}
    best = -1
    for p in range(PERIOD):
        if gcd(p, PERIOD) != 1:
            continue
        residues = [(pow(2, p, q) - 1, q) for q in primes]
        keep = [all((n + z) % q for n, q in residues) for z in MARKS]
        assert keep == allowed[p].tolist()
        score = sum(keep)
        counts[p % 8][score] += 1
        if score > best:
            best = score
            first = p
    for r, hist in counts.items():
        print("p mod 8, number of classes, survivors and counts", r, sum(hist.values()), sorted(hist.items()))
    print("Highest remaining, first residue, period", best, first, PERIOD)


def score(rows):
    """Use a segmented sieve around each block, including both end margins."""
    pad = max(GRID)
    scores = np.zeros((len(rows), 2), dtype=np.uint8)
    pos = 0
    for begin, end in RANGES:
        for m in range(begin // MILLION, end // MILLION):
            low, high = max(begin, m * MILLION), (m + 1) * MILLION
            start = low - pad
            flags = segment(start, high + pad)
            center = np.flatnonzero(flags[pad:-pad]) + pad
            stop = pos + len(center)
            assert np.array_equal(center + start, rows["p"][pos:stop])
            overlap, density = scores[pos:stop].T
            for z, (_, column) in GRID.items():
                # All centers are odd and even offsets cover all possible primes.
                if z == 0 or column % 2:
                    continue
                prime = flags[center + z]
                density += prime
                if z in MARKS:
                    overlap += prime
            pos = stop
    assert pos == len(rows)
    source = rows["p"].searchsorted(CENTER)
    assert rows["p"][source] == CENTER and scores[source].tolist() == [34, 34]
    return scores


def leaders(label, x, scores, selected):
    high = int(scores[selected].max())
    ties = x[(scores == high) & selected]
    first = int(ties[0])
    assert sum(int(fmpz(first + z).is_prime()) for z in MARKS) == high
    print(label, "highest overlap, strictly ahead in pool, tied in pool, tied in set, first",
          high, np.count_nonzero(scores > high), np.count_nonzero(scores == high), len(ties), first)


def compare(rows, scores, targets, historical):
    keep = ((rows["k"] == 0) | (rows["k"] > 16)) & (rows["p"] != CENTER)
    pool = rows[keep]
    x = pool["p"]
    overlap, density = scores[keep].T
    marked = np.zeros(len(x), dtype=bool)
    indices = x.searchsorted(targets)
    assert np.array_equal(x[indices], targets) and not pool["k"][indices].any()
    marked[indices] = True
    print("Historical" if historical else "Prize archive", "pool and targets", len(x), len(targets))
    leaders("All", x, overlap, np.ones_like(marked))
    leaders("Reports" if historical else "Available", x, overlap, marked)
    totals = []
    primary, conditional = [], []
    for m in range(int(x[0]) // MILLION, int(x[-1]) // MILLION + 1):
        a, b = x.searchsorted([m * MILLION, (m + 1) * MILLION])
        sums = np.zeros((len(POLICIES), 2))
        for r in (1, 3):
            ix = a + np.flatnonzero(x[a:b] % 4 == r)
            target = marked[ix]
            pixel = overlap[ix]
            line = pool["single"][ix]
            values = x[ix].astype(float)
            work = (values / MILLION) ** 2 * np.log2(values)
            choices = [np.full(len(ix), .25), top_quarter(pixel), top_quarter(line),
                       top_quarter((pool["k"][ix] == 0).astype(int)), top_quarter(density[ix])]
            for j, weights in enumerate(choices):
                sums[j, 0] += weights[target].sum()
                sums[j, 1] += weights @ work
            if historical and target.any():
                # Zero-report groups contribute zero hits under every placement.
                assert target.sum() == 1
                hit = int(np.flatnonzero(target)[0])
                primary.append(quarter_law(pixel, pixel[hit]))
                same = (x[ix] % 60 == x[ix[hit]] % 60) & (line == line[hit])
                conditional.append(quarter_law(pixel[same], pixel[hit]))
        totals.append(sums)
    hits = summarize(np.array(totals), 202612231901 if historical else 202612231902, POLICIES)
    assert hits[0] == len(targets) / 4
    if historical:
        assert len(primary) == len(conditional) == len(targets) == 20
        assert abs(float(sum(value for value, _ in primary)) - hits[1]) < 1e-10
        for label, laws in (("Overlap", primary), ("Fixed line and mod 60", conditional)):
            print(label, "expected hits over ties and exact tail",
                  float(sum(value for value, _ in laws)), float(exact_upper_tail(laws)))


def main():
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("stream", type=Path)
    parser.add_argument("pixels", type=Path, help="new output file of overlap,density byte pairs")
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    args = parser.parse_args()
    output_bound()
    rows = records(args.stream)
    start = process_time()
    scores = score(rows)
    assert sha256(scores).hexdigest() == PIXEL_DIGEST
    print("Score CPU seconds, sums, SHA-256", process_time() - start, scores.sum(axis=0),
          PIXEL_DIGEST)
    with args.pixels.open("xb") as output:
        scores.tofile(output)
    _, inventory = read_snapshot(args.archive)
    split = rows["p"].searchsorted(RANGES[1][0])
    history = np.array([p for p in REPORTS if RANGES[0][0] <= p < RANGES[0][1]])
    compare(rows[:split], scores[:split], history, True)
    compare(rows[split:], scores[split:], inventory, False)


if __name__ == "__main__":
    main()

