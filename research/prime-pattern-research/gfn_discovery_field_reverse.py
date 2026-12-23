"""Independently reconstruct the field-score selections and reverse-axis census."""

from argparse import ArgumentParser
from collections import defaultdict
from contextlib import redirect_stdout
from hashlib import sha256
from itertools import chain
from math import fsum, prod
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import monotonic, process_time

from flint import fmpz
import numpy as np

import gfn_discovery_parity_grid as grid
from gfn_discovery_parity_inventory import MASKS, STEP, direct, raw_hits
from gfn_discovery_parity_siblings import REVERSE_MASK


FROZEN = {
    40: (189_249, "1aa2a4c0e22edad7c8c8e95eb78a7a1a96c0fef7db7a170a1f5c3e28f521e6f3"),
    41: (184_596, "334bd66e687f525afe44e1f658f01423c1c42f6814b1c9e257f43fd9126c4e1e"),
}


def digest(mask):
    return sha256(np.packbits(mask, axis=1, bitorder="little")).hexdigest()


def rebuild(columns, rows):
    """Use the original join only through the two published cuts."""
    masks = {32: grid.unpack(grid.screen(columns, rows))}
    primes = grid.progression_primes(STEP, 1 << 41)
    for start, stop, expected in ((32, 40, MASKS[40]), (40, 41, REVERSE_MASK)):
        active = masks[start].copy()
        moduli = [q for q in primes if 1 << start < q < 1 << stop]
        stream = raw_hits(columns, rows, moduli, band41=stop==41)
        pos = 0
        for _ in moduli:
            end = pos+1+int(stream[pos])
            active.flat[stream[pos+1:end]] = False
            pos = end
        assert pos == len(stream) and digest(active) == expected
        masks[stop] = active
    return masks


def forecast(columns, rows, masks):
    pairs = np.array([row.pair for row in rows])
    triples = np.array([t for _, t in columns])
    groups = defaultdict(list)
    for i, row in enumerate(rows):
        groups[row.d].append(i)

    def frequencies(mask):
        counts = np.zeros(len(grid.VARIABLE), dtype=np.int64)
        for axis, factors in ((1, pairs), (0, triples)):
            np.add.at(counts, factors, mask.sum(axis=axis)[:, None])
        assert counts.sum() == 5*mask.sum()
        return counts

    initial = frequencies(masks[32])
    assert np.all(initial > 0)
    flags = {}
    for bits in (40, 41):
        start = process_time()
        mask = masks[bits]
        loss = ((initial-frequencies(mask)) << 32)//initial
        pair_scores = loss[pairs].sum(axis=1)
        triple_scores = loss[triples].sum(axis=1)
        high = np.zeros(mask.shape, dtype=bool)
        for indices in groups.values():
            ii, j = np.nonzero(mask[indices])
            i = np.asarray(indices)[ii]
            n = len(i)//20
            if not n:
                continue
            score = pair_scores[i]+triple_scores[j]
            cut = np.partition(score, -n)[-n]
            chosen = score > cut
            tied = np.flatnonzero(score == cut)
            key = ((i[tied]*grid.SIZE+j[tied])*2654435761+20261222) & 0xffffffff
            chosen[tied[key.argsort()[:n-int(chosen.sum())]]] = True
            assert chosen.sum() == n
            high[i[chosen], j[chosen]] = True
        assert not np.any(high & ~mask)
        assert (int(high.sum()), digest(high)) == FROZEN[bits]
        flags[bits] = high
        print("Cut, survivors, flagged, SHA256, scoring CPU s", bits, mask.sum(),
              high.sum(), digest(high), round(process_time()-start, 5))
    return groups, flags


def compare(groups, before, high, after):
    assert not np.any(after & ~before)
    removed = before & ~after
    hits = int((removed & high).sum())
    expected = []
    for d in sorted(groups):
        ix = groups[d]
        size = int(before[ix].sum())
        assert high[ix].sum() == size//20
        expected.append(int(removed[ix].sum())*(size//20)/size)
    matched = fsum(expected)
    print("Removed, survivors, H, E, H/E, survivor SHA256", int(removed.sum()),
          int(after.sum()), hits, matched, hits/matched, digest(after))


def reverse(columns, rows, live):
    factors = list(grid.VARIABLE)+sorted({r.d for r in rows})
    assert len(factors) == 119
    indices = [(*r.pair, factors.index(r.d)) for r in rows]
    indices.extend(t for _, t in columns)
    keys = chain((r.key for r in rows), (value for value, _ in columns))
    for triple, key in zip(indices, keys, strict=True):
        assert prod(factors[k] for k in triple) == key

    primes = [q for q in range((1 << 41)+1, 1 << 42, STEP) if fmpz(q).is_prime()]
    assert primes == [q for q in grid.progression_primes(STEP, 1 << 42) if q > 1 << 41]
    payload = " ".join(map(str, chain(factors, chain.from_iterable(indices), primes)))
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"reverse"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             Path(__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=20)
        start = monotonic()
        result = run([binary], input=payload.encode(), stdout=PIPE, check=True, timeout=90)
        print("Reverse join wall s", round(monotonic()-start, 5))
    stream = np.frombuffer(result.stdout, dtype="<u4")
    sample = {0, len(primes)//2, len(primes)-1}
    remaining = live.copy()
    pos = strikes = audited = 0
    for rank, q in enumerate(primes):
        end = pos+1+int(stream[pos])
        hits = stream[pos+1:end]
        assert end <= len(stream)
        if rank in sample:
            assert sorted(hits.tolist()) == direct(columns, rows, q)
            audited += len(hits)
        strikes += int(live.flat[hits].sum())
        remaining.flat[hits] = False
        pos = end
    assert pos == len(stream)
    print("Primes, raw, live strikes, three sample joins", len(primes),
          len(stream)-len(primes), strikes, audited)
    return remaining


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--band42", action="store_true")
    args = cli.parse_args()
    columns = grid.axis()
    rows = grid.select(columns)
    with redirect_stdout(None):
        masks = rebuild(columns, rows)
    groups, flags = forecast(columns, rows, masks)
    compare(groups, masks[40], flags[40], masks[41])
    if args.band42:
        remaining = reverse(columns, rows, masks[41])
        compare(groups, masks[41], flags[41], remaining)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable audit assertions")
    main()
