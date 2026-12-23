"""Rebuild newly assigned bases by integer equality and check optional sieve cuts."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import chain
from math import prod
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from typing import NamedTuple

import numpy as np
from flint import fmpz

import gfn_discovery_parity_grid as grid


class Key(NamedTuple):
    pair: tuple[int, int]
    d: int
    key: int


def cells(row, columns):
    a, b = row.pair
    limit = min(grid.HIGH, grid.T//(5450*row.d))
    for j, (y, triple) in enumerate(columns):
        base = row.key*y
        if grid.LOW <= base <= limit and a not in triple and b not in triple:
            yield j, base


def geometry(columns, rows, replacements):
    old = defaultdict(list)
    assigned = defaultdict(list)
    keys = []
    for i, row in enumerate(rows):
        old[row.d].append(row)
        e = replacements[row.d]
        a, b = row.pair
        keys.append(Key(row.pair, e, e*grid.VARIABLE[a]*grid.VARIABLE[b]))
        assigned[e].append(i)
    live = np.zeros((grid.SIZE, grid.SIZE), dtype=bool)
    original = remapped = overlap = 0
    # At fixed e, equality of full integer bases decides equality of five-sets.
    # Each group visits the original greedy row order, even if e differs from d.
    for e in sorted(old.keys() | assigned.keys()):
        prior = {base for row in old[e] for _, base in cells(row, columns)}
        original += len(prior)
        seen = set()
        for i in assigned[e]:
            for j, base in cells(keys[i], columns):
                if base in seen:
                    continue
                seen.add(base)
                if base in prior:
                    overlap += 1
                else:
                    live[i, j] = True
        remapped += len(seen)
    assert (original, remapped, overlap) == (5_801_814, 4_736_222, 2_257_323)
    assert live.sum() == remapped-overlap == 2_478_899
    print("Original, assigned, overlap", original, remapped, overlap)
    return keys, live


def report(label, live):
    digest = sha256(np.packbits(live, axis=1, bitorder="little")).hexdigest()
    print(label, "count, SHA256", int(live.sum()), digest)


def direct(q, keys, columns):
    buckets = defaultdict(list)
    for j, (y, _) in enumerate(columns):
        if y % q:
            buckets[pow(y, grid.N, q)].append(j)
    hits = []
    for i, row in enumerate(keys):
        if row.key % q:
            target = -pow(row.key, -grid.N, q) % q
            hits.extend(i*grid.SIZE+j for j in buckets.get(target, ()))
    return hits


def reverse_input(keys, columns):
    factors = [*grid.VARIABLE, *sorted({r.d for r in keys})]
    assert len(factors) == 119
    indices = [(*r.pair, factors.index(r.d)) for r in keys]
    indices.extend(t for _, t in columns)
    values = chain((r.key for r in keys), (y for y, _ in columns))
    for triple, value in zip(indices, values, strict=True):
        assert prod(factors[k] for k in triple) == value
    return " ".join(map(str, chain(factors, chain.from_iterable(indices))))


def compile_reverse(folder):
    # Above 2^32 every field is a unit and the original triple-product bound holds.
    source = Path(__file__).with_name("gfn_discovery_field_reverse.cpp").read_text()
    guard = "Word prior = Word(1)<<41;"
    assert source.count(guard) == 1
    cpp = folder/"reverse.cpp"
    cpp.write_text(source.replace(guard, "Word prior = Word(1)<<32;"))
    binary = folder/"reverse"
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         cpp, "-o", binary], check=True, timeout=60)
    return binary


def reverse_band(binary, header, primes, keys, columns, live):
    payload = header+" "+" ".join(map(str, primes))
    result = run([binary], input=payload.encode(), stdout=PIPE, check=True, timeout=180)
    stream = np.frombuffer(result.stdout, dtype="<u4")
    sample = {0, len(primes)//2, len(primes)-1}
    pos = audited = 0
    for rank, q in enumerate(primes):
        end = pos+1+int(stream[pos])
        assert end <= len(stream)
        hits = stream[pos+1:end]
        if rank in sample:
            assert sorted(hits.tolist()) == direct(q, keys, columns)
            audited += len(hits)
        live.flat[hits] = False
        pos = end
    assert pos == len(stream)
    print("Primes, raw strikes, three direct joins", len(primes), pos-len(primes), audited)


def census(keys, columns, live, through):
    step = 2*grid.N
    primes = grid.progression_primes(step, 1 << through)
    assert primes == [q for q in range(step+1, 1 << through, step) if fmpz(q).is_prime()]
    small = [q for q in primes if q < 1 << 32]
    assert len(small) == 96
    for q in small:
        live.flat[direct(q, keys, columns)] = False
    report(32, live)
    if through == 32:
        return
    with TemporaryDirectory() as folder:
        binary = compile_reverse(Path(folder))
        header = reverse_input(keys, columns)
        for start, stop in ((32, 40), (40, 41), (41, 42)):
            if stop > through:
                break
            band = [q for q in primes if 1 << start < q < 1 << stop]
            reverse_band(binary, header, band, keys, columns, live)
            report(stop, live)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("replacements", help="61 comma-separated values in increasing original d order")
    parser.add_argument("--through", type=int, choices=(32, 40, 41, 42), help="optional sieve depth")
    args = parser.parse_args()
    try:
        values = [int(s) for s in args.replacements.split(",")]
    except ValueError:
        parser.error("Each replacement must be an integer")
    if len(values) != 61 or len(set(values)) != 61 or any(e <= 0 or e % 2 or not e % 3 for e in values):
        parser.error("Expected 61 distinct positive even values coprime to 3")
    columns = grid.axis()
    rows = grid.select(columns)
    table = dict(zip(sorted({r.d for r in rows}), values, strict=True))
    keys, live = geometry(columns, rows, table)
    report("Fresh", live)
    if args.through:
        census(keys, columns, live, args.through)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable census checks")
    main()
