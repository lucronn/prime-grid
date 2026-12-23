"""Measure isolated-base selection and deeper screening in two public GFN panels."""

from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from math import comb, log, log2
from pathlib import Path
from time import process_time as clock

import numpy as np

import gfn_discovery_history as history


DEPTHS = (27, 29, 30)
RADIUS = 8
REPS = 8191
GROUPS = "2e71d5a62e72a4305ba4df4b7d115fe37695ce332828e1188b979ed1659f8c06"


def masks(level, low, high, raw):
    """One compact strike bitmap per band. Only the first is used to measure gaps."""
    first = low//2
    size = (high-low)//2
    assert size%8 == 0
    flags = np.zeros((len(DEPTHS), size//8), dtype=np.uint8)
    excluded = history.exclusions(high//2)
    old = excluded[(excluded >= first) & (excluded < first+size)]-first
    np.bitwise_or.at(flags[0], old//8, np.uint8(1) << (old%8).astype(np.uint8))
    reports = [b for b in raw if b%3 and not flags[0, (b//2-first)//8] & (1 << ((b//2-first)%8))]
    band = 0
    primes = Counter()
    times = Counter()
    start = clock()
    for q, roots in history.progression(level, DEPTHS[-1]):
        while q >= 1 << DEPTHS[band]:
            band += 1
        depth = DEPTHS[band]
        primes[depth] += 1
        residues = (roots-first%q)%q
        for i in range(0, size, q):
            if size-i < q:
                residues = residues[residues < size-i]
            positions = residues+i
            np.bitwise_or.at(flags[band], positions//8,
                             np.uint8(1) << (positions%8).astype(np.uint8))
        times[depth] += clock()-start
        start = clock()
        assert all(pow(b, 1 << level, q) != q-1 for b in raw)
        times["direct"] += clock()-start
        start = clock()
    print("Primes by band", sorted(primes.items()), "CPU", dict(times))
    return flags, np.asarray(reports, dtype=np.int64)


def priority(bases, level):
    x = bases.astype(np.uint64)+(20261222600+level)
    x = (x ^ (x >> 30))*np.uint64(0xbf58476d1ce4e5b9)
    x = (x ^ (x >> 27))*np.uint64(0x94d049bb133111eb)
    return x ^ (x >> 31)


def spans(bases):
    distance = np.roll(bases, -RADIUS)-np.roll(bases, RADIUS)
    distance[:RADIUS] += history.BLOCK
    distance[-RADIUS:] += history.BLOCK
    assert np.all(distance > 0)
    return distance


def rank_mask(gaps, keys, slots):
    if slots >= len(keys):
        return np.ones(len(keys), dtype=bool)
    cutoff = np.partition(gaps, len(keys)-slots)[len(keys)-slots]
    selected = gaps > cutoff
    tied = gaps == cutoff
    remaining = slots-int(selected.sum())
    upper = np.partition(keys[tied], remaining-1)[remaining-1]
    selected |= tied & (keys <= upper)
    assert selected.sum() == slots
    return selected


@dataclass(frozen=True)
class Group:
    block: int
    size: int
    quota: int
    live: int
    hits: int
    uniform: int
    scored: int


def evaluate(level, low, high, flags, reports, digest, ranks):
    results = {d: [] for d in DEPTHS}
    times = Counter()
    for block in range(low//history.BLOCK, high//history.BLOCK):
        start = clock()
        base = block*history.BLOCK
        address = (base-low)//16
        bits = flags[:, address:address+history.BLOCK//16]
        common, middle, last = np.unpackbits(bits, axis=1, bitorder="little")
        common[-(base//2)%3::3] = 1
        indices = np.flatnonzero(common == 0)
        values = base+2*indices
        old = middle[indices] == 0
        final = old & (last[indices] == 0)
        rate = history.EULER*27/((1 << level)*log2(base+history.BLOCK//2))
        groups = int(len(values)*rate/log(2)+.5)
        c = len(values)//groups
        slots = c-c//10
        times["reconstruct"] += clock()-start
        start = clock()
        keys = priority(values, level)
        times["priority"] += clock()-start
        start = clock()
        gaps = spans(values)
        times["gaps"] += clock()-start
        # Finish all choices within this block before intersecting with reported bases.
        chosen = {}
        for depth, survivors in zip(DEPTHS, (np.ones(len(values), dtype=bool), old, final),
                                    strict=True):
            start = clock()
            eligible = survivors[:groups*c].reshape(groups, c)
            live = eligible.sum(axis=1)
            available = np.where(survivors[:groups*c], keys[:groups*c],
                                 np.iinfo(np.uint64).max).reshape(groups, c)
            upper = np.partition(available, slots-1, axis=1)[:, slots-1]
            uniform = eligible & (available <= upper[:, None])
            assert np.array_equal(uniform.sum(axis=1), np.minimum(live, slots))
            times[f"priority {depth}"] += clock()-start
            scored = None
            if depth != 30:
                start = clock()
                scored = np.zeros_like(eligible)
                for i in range(groups):
                    chunk = slice(i*c, (i+1)*c)
                    mask = eligible[i]
                    scored[i, mask] = rank_mask(gaps[chunk][mask], keys[chunk][mask], slots)
                times[f"rank {depth}"] += clock()-start
            chosen[depth] = live, uniform, scored
        start = clock()
        observed = reports[(reports >= base) & (reports < base+history.BLOCK)]
        pos = np.searchsorted(values, observed)
        assert np.array_equal(values[pos], observed) and final[pos].all()
        for b, i in zip(observed, pos, strict=True):
            ranks.update(f"rank {level} {b} {i}\n".encode())
        assert np.all(pos < groups*c)
        index = pos//c
        hits = np.bincount(index, minlength=groups)
        for i in range(groups):
            cols = pos[index == i]%c
            for d in DEPTHS:
                live, uniform, scored = chosen[d]
                u = int(uniform[i, cols].sum())
                r = -1 if scored is None else int(scored[i, cols].sum())
                rec = Group(block, c, slots, int(live[i]), int(hits[i]), u, r)
                results[d].append(rec)
                digest.update(f"{level} {block} {i} {c} {d} {live[i]} {hits[i]} {u} {r}\n".encode())
        times["report lookup"] += clock()-start
    print("Policies CPU", {name: round(t, 5) for name, t in times.items()})
    return results


def compare(level, depth, records):
    total = sum(r.size for r in records)
    cap = sum(r.quota for r in records)
    live = sum(r.live for r in records)
    spent = sum(min(r.quota, r.live) for r in records)
    hits = sum(r.hits for r in records)
    single = sum(r.hits == 1 for r in records)
    multiple = sum(r.hits > 1 for r in records)
    print("Level, depth, full, quota, live, spent, idle, exact saving %",
          level, depth, total, cap, live, spent, cap-spent, 100*(total-live)/total)
    print("Reports, singleton and multiple groups", hits, single, multiple)
    if depth == 30:
        assert live <= cap
        print("Pooled unused, excess above local caps, groups occupied",
              cap-live, live-spent, single+multiple)
    expected_hits = expected_occupied = 0
    differences = Counter()
    law = np.ones(1)
    for r in records:
        sample = min(r.live, r.quota)
        expected_hits += r.hits*sample/r.live
        miss = comb(r.live-sample, r.hits)/comb(r.live, r.hits)
        expected_occupied += 1-miss
        differences[r.block] += int(r.scored > 0)-(1-miss)
        if r.hits:
            law = np.convolve(law, (miss, 1-miss))
    assert abs(law.sum()-1) < 1e-10
    assert abs(law @ np.arange(len(law))-expected_occupied) < 1e-8
    print("Uniform expected reports and occupied", expected_hits, expected_occupied)
    for name in ("uniform", "scored"):
        if name == "scored" and depth == 30:
            continue
        kept = [getattr(r, name) for r in records]
        total_kept = sum(kept)
        lost_single = sum(r.hits == 1 and not k for r, k in zip(records, kept, strict=True))
        lost_multi = sum(r.hits > 1 and not k for r, k in zip(records, kept, strict=True))
        occupied = single+multiple-lost_single-lost_multi
        print(name, "retained, missed, recall, lift, occupied, singleton lost, multi lost, upper p",
              total_kept, hits-total_kept, total_kept/hits, total_kept/expected_hits, occupied,
              lost_single, lost_multi, law[occupied:].sum())
    if depth != 30:
        blocks = sorted(differences)
        delta = np.array([differences[b] for b in blocks])
        sizes = Counter(r.block for r in records)
        count = np.array([sizes[b] for b in blocks])
        rng = np.random.default_rng(20261222700+10*level+depth)
        draws = rng.integers(len(blocks), size=(REPS, len(blocks)))
        sample = delta[draws].sum(axis=1)/count[draws].sum(axis=1)
        print("Gap gain and 95% block interval in points",
              100*delta.sum()/count.sum(), *np.quantile(100*sample, [.025, .975]))


def main():
    assert sha256(Path(history.__file__).with_suffix(".tsv").read_bytes()).hexdigest() == history.SNAPSHOT
    digest, ranks = sha256(), sha256()
    for n, (lo, hi) in history.WINDOWS.items():
        raw = history.reports(n, lo, hi)
        flags, positives = masks(n, lo, hi, raw)
        outcomes = evaluate(n, lo, hi, flags, positives, digest, ranks)
        del flags
        for d in DEPTHS:
            compare(n, d, outcomes[d])
    assert ranks.hexdigest() == history.RANKS
    assert digest.hexdigest() == GROUPS
    print("Groups", digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable data and selection checks")
    main()
