"""Freeze pairwise support rankings on disjoint PrimeGrid levels, then intersect."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path
from time import process_time as clock

from flint import ctx
import numpy as np

import gfn_discovery_history as history
from gfn_discovery_history_gaps import priority, rank_mask
from gfn_discovery_support import odd_features
from structure import primes_through


SMALL = primes_through(47)[1:]
PAIRS = tuple(combinations(range(len(SMALL)), 2))
WIDTH = history.BLOCK//4
LOW, HIGH = history.WINDOWS[17]
STAGES = ("priority", "score", "extension", "extension+score")
# One byte per B = 4i+2. Bits 0 and 1 are the screens, bits 2..5 the four lists.
FROZEN = "5be68c1a0029184d72db4f0619bfe288291670ac039a8568324818fded8a0c4e"


def prepare(n, times):
    """Prepare a dense mask on B/2, then compress to the odd B/2 positions."""
    start = clock()
    lo, hi = history.WINDOWS[n]
    first, last = lo//2, hi//2
    live = np.ones(last-first, dtype=np.uint8)
    live[-first%3::3] = 0
    excluded = history.exclusions(last)
    live[excluded[excluded >= first]-first] = 0
    times["eligibility"] += clock()-start
    start = clock()
    primes = []
    remaining = history.progression(n, 30 if n == 16 else 31)
    for q, roots in remaining:
        if q >= 1 << 30:
            break
        history.strike(live, first, [(q, roots)])
        primes.append(q)
    common = live[1::2].copy()
    times["through 30"] += clock()-start
    if n == 16:
        return common, primes
    start = clock()
    # Use the first root vector of the new band and continue the same generator.
    assert q >= 1 << 30
    history.strike(live, first, [(q, roots)])
    primes.append(q)
    for q, roots in remaining:
        history.strike(live, first, [(q, roots)])
        primes.append(q)
    common += 2*live[1::2]
    times["31 extension"] += clock()-start
    return common, primes


def positives(n, moduli):
    lo, hi = history.WINDOWS[n]
    reports = history.reports(n, lo, hi)
    for q in moduli:
        assert all(pow(b, 1 << n, q) != q-1 for b in reports)
    excluded = set(history.exclusions(hi//2).tolist())
    return np.array([b for b in reports if b%4 == 2 and b%3 and b//2 not in excluded],
                    dtype=np.int64)


def lookup():
    values = np.arange(47**2, dtype=np.int64)
    return [codes[:r*r].astype(np.uint8) for r, codes in
            zip(SMALL, odd_features(values), strict=True)]


def cells(bases, tables):
    codes = [table[bases%len(table)] for table in tables]
    for a, b in PAIRS:
        yield 9*codes[a]+codes[b]


def fit(tables):
    times = Counter()
    eligible, primes = prepare(16, times)
    start = clock()
    lo, hi = history.WINDOWS[16]
    reports = positives(16, primes)
    assert np.all(eligible[(reports-lo)//4] == 1)
    times["report checks"] = clock()-start
    start = clock()
    size, hits = int(eligible.sum()), len(reports)
    counts = np.zeros((len(PAIRS), 81), dtype=np.int64)
    for block in range(lo, hi, history.BLOCK):
        i = (block-lo)//4
        bases = block+2+4*np.flatnonzero(eligible[i:i+WIDTH])
        for row, index in zip(counts, cells(bases, tables), strict=True):
            row += np.bincount(index, minlength=81)
    assert np.all(counts.sum(axis=1) == size)
    model = []
    for row, index in zip(counts, cells(reports, tables), strict=True):
        yes = np.bincount(index, minlength=81)
        assert np.all(yes <= row) and yes.sum() == hits
        # Convert counts to Python integers before the 30-bit shift.
        model.append([((size*h+128*hits) << 30)//(size*(m+128))
                      for h, m in zip(yes.tolist(), row.tolist(), strict=True)])
    weights = np.asarray(model, dtype="<i8")
    times["fit"] = clock()-start
    print("Train bases, reports, primes, table SHA-256", size, hits, len(primes),
          sha256(weights).hexdigest())
    print("Train CPU", dict(times))
    return weights


def first(keys, count):
    take = keys <= np.partition(keys, count-1)[count-1]
    assert int(take.sum()) == count
    return take


def freeze(path):
    tables = lookup()
    model = fit(tables)
    times = Counter()
    masks, primes = prepare(17, times)
    totals = Counter()
    for block in range(LOW, HIGH, history.BLOCK):
        start = clock()
        offset = (block-LOW)//4
        raw = masks[offset:offset+WIDTH]
        indices = np.flatnonzero(raw)
        bases = block+2+4*indices
        deep = raw[indices] == 3
        quota = len(bases)-len(bases)//5
        assert int(deep.sum()) >= quota
        totals.update(common=len(bases), deep=int(deep.sum()), quota=quota)
        times["unpack"] += clock()-start
        start = clock()
        keys = priority(bases, 17)
        times["keys"] += clock()-start
        start = clock()
        scores = np.zeros(len(indices), dtype=np.int64)
        for row, index in zip(model, cells(bases, tables), strict=True):
            scores += row[index]
        times["predict"] += clock()-start
        for stage, allowed in enumerate((indices, indices[deep])):
            use = slice(None) if stage == 0 else deep
            start = clock()
            uniform = first(keys[use], quota)
            raw[allowed[uniform]] |= 4 << (2*stage)
            times[STAGES[2*stage]] += clock()-start
            start = clock()
            selected = rank_mask(scores[use], keys[use], quota)
            raw[allowed[selected]] |= 8 << (2*stage)
            times[STAGES[2*stage+1]] += clock()-start
    print("Transfer pool, progression primes", dict(totals), len(primes))
    print("Transfer CPU", dict(times))
    with path.open("xb") as f:
        masks.tofile(f)
    print("Frozen SHA-256", sha256(masks).hexdigest())


def intersection(path):
    masks = np.memmap(path, dtype=np.uint8, mode="r")
    assert len(masks) == (HIGH-LOW)//4 and sha256(masks).hexdigest() == FROZEN
    divisors = primes_through(isqrt(1 << 31))
    moduli = [q for q in range(1+(2 << 17), 1 << 31, 2 << 17)
              if all(q%p for p in divisors if p*p <= q)]
    assert len(moduli) == 811
    reports = positives(17, moduli)
    rows = []
    for block in range(LOW, HIGH, history.BLOCK):
        begin = (block-LOW)//4
        cells = masks[begin:begin+WIDTH]
        selected = reports[(reports >= block) & (reports < block+history.BLOCK)]
        tags = cells[(selected-block)//4]
        assert np.all((tags & 3) == 3)
        size = np.count_nonzero(cells & 1)
        live = np.count_nonzero(cells & 2)
        cap = size-size//5
        assert size >= live >= cap
        assert not np.any((cells & 48 != 0) & (cells & 2 == 0))
        assert not np.any((cells != 0) & (cells & 1 == 0))
        kept = []
        for j in range(4):
            bit = 4 << j
            assert np.count_nonzero(cells & bit) == cap
            kept.append(np.count_nonzero(tags & bit))
        overlap = np.count_nonzero((cells & 10) == 10)
        rows.append((block//history.BLOCK, size, live, cap, len(tags), *kept, overlap))
    assert len(rows) == 48 and sum(row[4] for row in rows) == len(reports)
    return rows


def evaluate(path, replay):
    ctx.prec = 128
    rows = intersection(path)
    summary = "".join(" ".join(map(str, row))+"\n" for row in rows)
    print("Block digest", sha256(summary.encode()).hexdigest())
    if replay is not None:
        assert summary == replay.read_text()
        print("Independent C++ replay matches all rows")
    totals = np.sum(rows, axis=0)
    print("S, D, K, positives, four counts, overlap", *totals[1:])
    rng = np.random.default_rng(20261224170)
    draws = rng.integers(len(rows), size=(16383, len(rows)))
    observed = []
    passed = []
    for j, name in enumerate(STAGES):
        trials = [(r[1+j//2], r[3], r[4]) for r in rows]
        hits = np.array([r[5+j] for r in rows])
        found = int(hits.sum())
        expected, p = history.shuffle(trials, found)
        by_block = np.array([h*k/s for s, k, h in trials])
        assert abs(expected-by_block.sum()) < 1e-10
        lift = found/expected
        sampled = hits[draws].sum(axis=1)/by_block[draws].sum(axis=1)
        lo, hi = np.quantile(sampled, [.025, .975])
        print(name, "kept, missed, recall, expected, lift, interval, p",
              found, totals[4]-found, found/totals[4], expected, lift, lo, hi, p)
        observed.append((hits, by_block))
        passed.append(lift >= 1.10 and p < .025 and lo > 1)
    selected, _ = observed[1]
    direct, deep_mean = observed[2]
    marginal = selected-direct
    print("Rank minus direct, paired 95% block interval in reports", marginal.sum(),
          *np.quantile(marginal[draws].sum(axis=1), [.025, .975]))
    conditional = [(r[2], r[9], r[4]) for r in rows]
    print("Expected kept and p after conditioning on exact 31-bit survival",
          *history.shuffle(conditional, int(selected.sum())))
    print("Pass", bool(passed[1] and passed[3] and selected.sum() > deep_mean.sum()))


def main():
    if not __debug__:
        raise RuntimeError("Enable the sieve, coverage and list checks")
    assert sha256(Path(history.__file__).with_suffix(".tsv").read_bytes()).hexdigest() == history.SNAPSHOT
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("freeze", "evaluate"))
    parser.add_argument("masks", type=Path)
    parser.add_argument("--replay", type=Path, help="independent checker output")
    args = parser.parse_args()
    if args.mode == "freeze":
        freeze(args.masks)
    else:
        evaluate(args.masks, args.replay)


if __name__ == "__main__":
    main()
