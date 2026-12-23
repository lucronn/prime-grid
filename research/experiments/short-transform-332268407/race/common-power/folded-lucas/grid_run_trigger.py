"""Read isolated inverse coefficients adaptively, using the first observed trigger."""
from functools import lru_cache
from time import process_time

import numpy as np
from flint import ctx

from grid_run_locator import (BLOCK, BLOCKS, OFFSETS, WINDOW, PERIOD, SCAN,
                              impulse, mixing, mixed, clean_labels, probability)
from proth_interval_budget import TEST, YEAR

BEFORE = 7
AFTER = 16
FOLLOW = 24
PREFIX = slice(BEFORE+1, BEFORE+9)
WIDTH = BEFORE+AFTER+1
MAX_READS = (BLOCKS-AFTER)//2 + 64 + FOLLOW


def delays(planes):
    """Delay to the first positive sample, or WINDOW if undetected."""
    out = np.full((PERIOD, BLOCK), WINDOW, np.uint8)
    for q in range(PERIOD):
        for d in range(WINDOW):
            mask = SCAN[(q+d) % PERIOD]
            if mask:
                hit = (mixed(planes, q+d, d) & mask) != 0
                out[q, hit & (out[q] == WINDOW)] = d
    return out


def profiles(planes, delay, phase):
    """Hypotheses for a trigger at this phase, including virtual starts before block 0."""
    groups = [np.flatnonzero(delay[(phase-d) % PERIOD] == d) for d in range(WINDOW)]
    starts = np.r_[0, np.cumsum([len(group) for group in groups])]
    values = np.zeros((starts[-1], WIDTH), np.uint8)
    for delta in range(-BEFORE, AFTER+1):
        shifts = mixing(PERIOD)[(phase+delta) % PERIOD]
        for d, residues in enumerate(groups):
            age = d+delta
            if age < 0 or not len(residues):
                continue
            value = planes[age, residues]
            for i in shifts:
                if i > age:
                    break
                value ^= planes[age-i, residues]
            values[starts[d]:starts[d+1], delta+BEFORE] = value
    assert np.all(values[:, BEFORE] & SCAN[phase])
    offsets = np.concatenate([group-d*BLOCK for d, group in enumerate(groups)])
    return values, offsets


def prefix(values):
    return values[:, PREFIX].copy().view("<u8").ravel()


def certified(values):
    """Sufficient conditions for unique decoding with at most FOLLOW further reads."""
    full = values.view(f"V{WIDTH}").ravel()
    _, index, counts = np.unique(full, return_index=True, return_counts=True)
    unique = np.zeros(len(values), bool)
    unique[index[counts == 1]] = True
    keys = prefix(values)
    order = np.argsort(keys)
    sorted_keys = keys[order]
    start = np.r_[0, np.flatnonzero(sorted_keys[1:] != sorted_keys[:-1])+1]
    sizes = np.diff(np.r_[start, len(order)])
    sorted_values = values[order]
    changed = (np.bitwise_or.reduceat(sorted_values, start, axis=0)
               ^ np.bitwise_and.reduceat(sorted_values, start, axis=0))
    bits = np.bitwise_count(changed).sum(axis=1)
    cheap = (sizes <= FOLLOW+1) | (bits <= FOLLOW)
    unique[order] &= np.repeat(cheap, sizes)
    return unique


def resolve(read, p, table):
    """Return a proposal. Reading outside the left edge gives a known zero."""
    values, offsets = table

    def sample(delta, i):
        if p+delta < 0:
            return 0
        return read((p+delta+1)*BLOCK-1-OFFSETS[i])

    key = sum(sample(1+i//8, i % 8) << i for i in range(64))
    candidates = np.flatnonzero(prefix(values) == key)
    for _ in range(FOLLOW):
        if len(candidates) <= 1:
            break
        pool = values[candidates]
        varying = np.bitwise_or.reduce(pool, axis=0) ^ np.bitwise_and.reduce(pool, axis=0)
        columns = np.flatnonzero(varying)
        if not len(columns):
            break
        c = int(columns[0])
        i = (int(varying[c]) & -int(varying[c])).bit_length()-1
        answer = sample(c-BEFORE, i)
        candidates = candidates[((pool[:, c] >> i) & 1) == answer]
    if len(candidates) != 1:
        return None
    t = p*BLOCK + int(offsets[candidates[0]])
    return t if t >= 0 else None


def locate(read, table_for_phase):
    """Read X_j by index j and compute a table once, only if there is a trigger."""
    for p in range(0, BLOCKS-AFTER, 2):
        i = SCAN[p % PERIOD].bit_length()-1
        if read((p+1)*BLOCK-1-OFFSETS[i]):
            return resolve(read, p, table_for_phase(p % PERIOD))
    return None


def plant(planes, table, p, t):
    q, r = divmod(t, BLOCK)

    @lru_cache(None)
    def read(j):
        current, residue = divmod(j, BLOCK)
        bit = OFFSETS.index(BLOCK-1-residue)
        if current < q:
            return 0
        assert current <= p+AFTER
        value = mixed(planes[:, r:r+1], current, current-q)
        return (int(value[0]) >> bit) & 1

    def table_for_phase(phase):
        assert phase == p % PERIOD
        return table

    assert locate(read, table_for_phase) == t
    assert read.cache_info().currsize <= MAX_READS
    return read.cache_info().currsize


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    planes = impulse(BLOCK, WINDOW+AFTER, OFFSETS)
    delay = delays(planes)
    assert np.array_equal(delay, np.tile(delay[:8], (PERIOD//8, 1)))
    clean = clean_labels()
    counts = np.zeros(BLOCKS-AFTER, np.int64)
    detected = keyed = tested = 0
    costs = []
    for phase in range(0, PERIOD, 2):
        table = profiles(planes, delay, phase)
        values, offsets = table
        success = certified(values)
        entries = offsets[success]
        keyed += len(entries)
        detected += len(values)
        for p in range(phase, BLOCKS-AFTER, PERIOD):
            labels = p*BLOCK+entries
            counts[p] = int(clean[labels[labels >= 0]].sum())
        last = phase + ((BLOCKS-AFTER-1-phase)//PERIOD)*PERIOD
        for p in [phase, last]:
            labels = p*BLOCK + entries
            labels = labels[labels >= 0]
            for t in [labels[0], labels[-1], labels[len(labels)//2]]:
                costs.append(plant(planes, table, p, int(t)))
                tested += 1
    assert detected == int((delay < WINDOW).sum())
    assert (detected, keyed, int(counts.sum())) == (4098376, 4085767, 5540776)
    assert locate(lambda j: 0, None) is None

    def close_pair(j):
        p, u = divmod(j, BLOCK)
        bit = OFFSETS.index(BLOCK-1-u)
        pair = mixed(planes[:, [9, 19]], p, p)
        return int(pair[0] ^ pair[1]) >> bit & 1

    assert locate(close_pair, lambda phase: profiles(planes, delay, phase)) is None
    print("Supplied close pair 9 and 19, no proposal")
    print("All phase-residue pairs, detected, certified, fraction", delay.size, detected,
          keyed, keyed/delay.size)
    print("Actual clean starts, plant checks, max observed queries", int(counts.sum()),
          tested, max(costs))
    print("Worst-case queries, seconds available per bit",
          MAX_READS, (YEAR-1000-TEST-564000)/MAX_READS)
    print("CPU s before model", round(process_time()-start, 3))
    return counts


if __name__ == "__main__":
    probability(run(), AFTER)
