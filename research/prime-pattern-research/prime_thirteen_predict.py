"""Test the five-neighbor pattern on historical reports and count eligible exponents."""
from argparse import ArgumentParser
from collections import Counter
from contextlib import nullcontext
from fractions import Fraction
from hashlib import sha256
from math import comb
from pathlib import Path
from time import process_time

import numpy as np

import gfn_discovery_history as history
import mersenne
from prime_thirteen_steps import AXES, FIVE, FULL, STEP, lookup, prime, status, tables, windows
from structure import primes_through, progression_primes


SIZE = 32
QUOTA = 8
PRIMES = primes_through(31)
SITES = [r * STEP for r in range(-6, 7)] + [r * STEP + x for r, x in FIVE]
POSITIONS = [(r, sign) for r in range(-6, 7) for sign in (1, -1)]


def shifts(r, sign):
    return [sign * (z - r * STEP) for z in SITES if z != r * STEP]


def supply():
    pattern = tables(FULL)
    groups = {"any": [], "separated": [], "five": []}
    for start, d in windows():
        mid = start + 6*d
        line = [start + r*d for r in range(13)]
        assert all(prime(p) for p in line)
        groups["any"].append(line)
        if status(lookup(pattern, d // STEP)) == "disjoint":
            groups["separated"].append(line)
        if any(all(prime(mid + a*r*d + b*x) for r, x in FIVE) for a, b in AXES):
            groups["five"].append(line)
    print("First exponent, queue end", mersenne.FIRST, mersenne.LIMIT)
    for name, lines in groups.items():
        eligible = {p for line in lines for p in line if p >= mersenne.FIRST}
        middles = {line[6] for line in lines if line[6] >= mersenne.FIRST}
        short = [p for p in eligible if p <= mersenne.LIMIT]
        odds = [mersenne.screened_probability(p, 84) for p in eligible]
        print(name, "lines, eligible, middle, in queue, TF84 scenario, includes user",
              len(lines), len(eligible), len(middles), len(short), mersenne.chance(odds) if odds else 0.0,
              334424399 in eligible)
    # A large Mersenne prime would have to be 1 or 7 mod 30.
    assert {pow(2, p, 30) - 1 for p in (5, 7, 9, 11)} == {1, 7}
    for sign in (1, -1):
        ok = [c for c in range(30) if all((c + sign*z) % p for p in (2, 3, 5) for z in SITES)]
        assert ok == [sign * 13 % 30]
        assert { (ok[0] + sign*z) % 30 for z in SITES }.isdisjoint({1, 7})


def feasibility(n):
    possible = {}
    for r, sign in POSITIONS:
        mass = Fraction(1)
        for p in PRIMES:
            bases = [b for b in range(p) if (p != 2 or b == 0) and (p != 3 or b != 0)]
            eligible = [b for b in bases if all((pow(b, 1 << n, p) + 1 + z) % p
                                                for z in shifts(r, sign))]
            mass *= Fraction(len(eligible), len(bases))
        if mass:
            possible[r, sign] = mass
    assert all(r != 0 for r, _ in possible)
    print(n, "full-score positions", possible, "mass sum", float(sum(possible.values())))


def screen(bases, n, small):
    """Small modular powers only. At the two historical levels q² fits int64."""
    ok = np.ones(bases.shape, dtype=bool)
    for q in small:
        x = bases % q
        for _ in range(n):
            x = (x * x) % q
        ok &= x != q - 1
    return ok


def matched(n, low, high, shallow):
    odd_powers = set(history.exclusions(high // 2).tolist())
    anchors = [b for b in history.reports(n, low, high) if b % 3 and b // 2 not in odd_powers]
    assert len(anchors) == {16: 1903, 17: 630}[n]
    rng = np.random.default_rng(202612231300 + n)
    rows = [[b] for b in anchors]
    pending = list(range(len(rows)))
    while pending:
        batch = []
        for index in pending:
            b = anchors[index]
            block, v = history.stratum(b)
            increment = 1 << min(5, v + 1)
            first = block * history.BLOCK + (1 << v if v < 5 else 0)
            proposed = first + increment * rng.integers(history.BLOCK // increment, size=112)
            batch.append(proposed)
        values = np.asarray(batch, dtype=np.int64)
        ok = screen(values, n, shallow)
        ok &= values % 3 != 0
        for index, row, flags in zip(pending, values, ok, strict=True):
            accepted = rows[index]
            for b in row[flags].tolist():
                if b not in accepted and b // 2 not in odd_powers:
                    accepted.append(b)
                if len(accepted) == SIZE:
                    break
        pending = [k for k in pending if len(rows[k]) < SIZE]
    assert all(len(set(row)) == SIZE and len(set(map(history.stratum, row))) == 1 for row in rows)
    return np.asarray(rows, dtype=np.int64)


def scores(bases, n):
    # Column h of the table describes a choice of where the candidate sits.
    # A one-bit is an allowed neighbor for this prime.
    possible = np.full((bases.size, len(POSITIONS)), (1 << 17) - 1, dtype=np.uint32)
    for p in PRIMES:
        tab = np.zeros((p, len(POSITIONS)), dtype=np.uint32)
        for h, (r, sign) in enumerate(POSITIONS):
            delta = shifts(r, sign)
            for b in range(p):
                f = pow(b, 1 << n, p) + 1
                tab[b, h] = sum(1 << j for j, z in enumerate(delta) if (f + z) % p)
        possible &= tab[bases.ravel() % p]
    hits = np.bitwise_count(possible)
    assert hits[:, 12:14].max() < 17
    return hits.max(axis=1).reshape(bases.shape)


def upper_tail(size, hits):
    # A randomly assigned report label lands in the first eight slots with probability 1/4.
    return sum(comb(size, i) * 3**(size-i) for i in range(hits, size+1)) / 4**size


def block_interval(first, chosen, n):
    _, groups = np.unique(first // history.BLOCK, return_inverse=True)
    counts = np.bincount(groups)
    hits = np.bincount(groups, weights=chosen)
    rng = np.random.default_rng(202612231500 + n)
    ix = rng.integers(len(counts), size=(8191, len(counts)))
    lifts = 4 * hits[ix].sum(axis=1) / counts[ix].sum(axis=1)
    return len(counts), np.quantile(lifts, (.025, .975)).tolist()


def evaluate(n, low, high, output):
    start = process_time()
    qs = progression_primes(2 << n, (1 << 27) - 1)
    shallow = [q for q in qs if q < 1 << 24]
    assert len(qs) == {16: 120, 17: 60}[n]
    bases = matched(n, low, high, shallow)
    sampled = process_time()
    deeper = screen(bases, n, qs[len(shallow):])
    assert deeper[:, 0].all()
    sieved = process_time()
    score = scores(bases, n)
    rng = np.random.default_rng(202612231400 + n)
    permutation = rng.random(bases.shape)
    better = (score > score[:, :1]) | ((score == score[:, :1]) & (permutation < permutation[:, :1]))
    selected = better.sum(axis=1) < QUOTA
    deep_selected = (better & deeper).sum(axis=1) < QUOTA
    ranked = process_time()
    for keep, chosen in ((np.ones_like(deeper), selected), (deeper, deep_selected)):
        order = np.lexsort((permutation, -score.astype(np.int16), ~keep))
        assert np.array_equal((order[:, :QUOTA] == 0).any(axis=1), chosen)
    print("Sampling, extra screen, score+rank CPU", sampled-start, sieved-sampled, ranked-sieved)
    print("Rows, distinct, deep, ties to report", len(bases), len(np.unique(bases)), int(deeper.sum()),
          int((score[:, 1:] == score[:, :1]).sum()))
    print("Reports", sorted(Counter(score[:, 0].tolist()).items()))
    print("Peers", sorted(Counter(score[:, 1:].ravel().tolist()).items()))
    hit = int(selected.sum())
    expected = float(np.minimum(1, QUOTA/deeper.sum(axis=1)).sum())
    print("Ranking hits, lost, random mean, lift, upper tail, blocks and CI", hit, len(bases)-hit,
          len(bases)/4, 4*hit/len(bases), upper_tail(len(bases), hit), block_interval(bases[:,0], selected, n))
    print("Deep ranking vs random", int(deep_selected.sum()), expected, deep_selected.sum()/expected)
    if output:
        for b, s, d in zip(bases.ravel(), score.ravel(), deeper.ravel(), strict=True):
            print(n, b, s, int(d), file=output)


def main():
    parser = ArgumentParser()
    parser.add_argument("--rows", type=Path, help="Save temporary input for prime_thirteen_predict_check.cpp")
    args = parser.parse_args()
    assert __debug__
    supply()
    for n in (16, 17, 21):
        feasibility(n)
    assert sha256(Path(history.__file__).with_suffix(".tsv").read_bytes()).hexdigest() == history.SNAPSHOT
    with args.rows.open("w") if args.rows else nullcontext() as output:
        for n, (low, high) in history.WINDOWS.items():
            evaluate(n, low, high, output)


if __name__ == "__main__":
    main()
