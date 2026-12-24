"""Sieve one million shifts of the 41-site wheel and compare exact event streams."""

from argparse import ArgumentParser
from base64 import b64encode
from hashlib import sha256
import json
from math import isqrt, prod
from pathlib import Path
from resource import RLIMIT_CPU, getrlimit, setrlimit
from time import process_time

import gmpy2 as g
import numpy as np

from prime_thirteen_magic_wheel import (
    BASE, GAP, POWER, Q, SEEDS, SMALL, divisor, primes_through, wheel_parts,
)

BOUND = 153_380_000
HOLDOUT = 140_000_000
COUNT = 1_000_000
SITES = [n for n in SEEDS if divisor(n) is None]
SCALE = 1 << 32
BATCH = 32768


def primes_between(low, high):
    """Inclusive right endpoint. Both endpoints exceed the square root of high."""
    flags = np.ones(high - low, dtype=bool)
    for p in primes_through(isqrt(high)):
        flags[(-low - 1) % p::p] = False
    return np.flatnonzero(flags) + low + 1


def product_levels(values):
    levels = [values]
    while len(levels[-1]) > 1:
        current = levels[-1]
        levels.append([prod(current[i:i+2]) for i in range(0, len(current), 2)])
    return levels


def reduce_down(value, levels):
    reduced = [value % levels[-1][0]]
    for level in reversed(levels[:-1]):
        reduced = [reduced[i//2] % modulus for i, modulus in enumerate(level)]
    return reduced


def residues(value, levels, primes):
    parts = reduce_down(value, levels)
    return np.fromiter((part % p for i, part in enumerate(parts)
                        for p in primes[32*i:32*i+32]), dtype=np.int64, count=len(primes))


def prepare():
    multiplier, tail = wheel_parts()
    modulus = 10**8 * g.primorial(SMALL)
    offset = pow(g.mpz(BASE), GAP, modulus)
    batches = []
    trees = []
    for low, high in ((Q, HOLDOUT), (HOLDOUT, BOUND)):
        band = primes_between(low, high)
        for i in range(0, len(band), BATCH):
            batch = band[i:i+BATCH]
            raw = batch.tolist()
            leaves = [g.mpz(prod(raw[j:j+32])) for j in range(0, len(raw), 32)]
            batches.append(batch)
            trees.append(product_levels(leaves))
    # Only the 166-million-bit common tail needs the upper part of the tree.
    top = product_levels([tree[-1][0] for tree in trees])
    reduced = reduce_down(tail, top)
    constants = g.mpz(multiplier), modulus, offset
    return batches, trees, reduced, constants


def coefficients(primes, tree, tail, constants):
    raw = primes.tolist()
    r_tail, v, m, r = (residues(value, tree, raw) for value in (tail, *constants))
    # An extra divisor of v forces N = 1 throughout its column.
    valid = v != 0
    p, r_tail, v, m, r = (arr[valid] for arr in (primes, r_tail, v, m, r))
    factor = np.ones_like(p)
    for bit in bin(POWER)[2:]:
        factor = factor * factor % p
        if bit == "1":
            factor = factor * BASE % p
    factor = (factor * r_tail % p) * v % p
    assert GAP == 2**12
    slope = np.full_like(p, BASE)
    for _ in range(12):
        slope = slope * slope % p
    # All products are below 2^63. Compute both coefficients with one inverse.
    stride = factor * m % p
    reciprocal = np.fromiter((g.invert(x, y) for x, y in zip(stride.tolist(), p.tolist(),
                             strict=True)), dtype=np.int64, count=len(p))
    assert np.all(stride * reciprocal % p == 1)
    intercept = (factor * r % p - 1) * reciprocal % p
    gradient = (-factor * slope % p) * reciprocal % p
    return p, intercept, gradient


def direct(p, intercept, gradient):
    """One exact reduction for each site at each new prime."""
    events = []
    for n in SITES:
        k = (intercept + gradient * n) % p
        hits = np.flatnonzero((k > 0) & (k <= COUNT))
        events.append((p[hits], n, k[hits]))
    return events


def shortcuts(p, intercept, gradient):
    """Work on a 32-bit circle, then resolve every possible hit exactly."""
    first = SITES[0]
    origin = (intercept + first * gradient) % p
    start = ((origin * SCALE + p - 1) // p).astype(np.uint32)
    step = ((gradient * SCALE + p - 1) // p).astype(np.uint32)
    limit = (COUNT * SCALE // p).astype(np.uint32)
    events = []
    for n in SITES:
        delta = n - first
        phase = start + step * np.uint32(delta)
        possible = np.flatnonzero(phase <= limit + np.uint32(delta + 1))
        prime = p[possible]
        k = (intercept[possible] + gradient[possible] * n) % prime
        hits = (k > 0) & (k <= COUNT)
        events.append((prime[hits], n, k[hits]))
    return events


def pack(events):
    out = np.empty((sum(len(p) for p, _, _ in events), 3), dtype="<u4")
    offset = 0
    for primes, n, shifts in events:
        stop = offset + len(primes)
        out[offset:stop, 0] = primes
        out[offset:stop, 1] = n
        out[offset:stop, 2] = shifts
        offset = stop
    return out


def check_boundaries():
    assert len(SITES) == 41 and max(SITES) < Q
    assert COUNT * SCALE // Q + max(SITES) - min(SITES) + 1 < SCALE
    assert BOUND * SCALE < 2**63
    # Force k just inside and outside both endpoints, including wrapped phases.
    p = np.full(6*4*len(SITES), Q+9, dtype=np.int64)
    n = np.repeat(SITES, 24)
    k = np.tile([0, 1, 2, COUNT-1, COUNT, COUNT+1], 4*len(SITES))
    step = np.tile(np.repeat([1, 97001, (Q+9)//2, Q+8], 6), len(SITES))
    offset = (k - n * step) % p
    a = pack(direct(p, offset, step))
    b = pack(shortcuts(p, offset, step))
    assert np.array_equal(a, b)
    print("Boundary cases", len(p), "matched events", len(a))


def export(events, ranks):
    """Make all one million boards available on demand, even in the offline viewer."""
    jumps = np.diff(events[:, 2].astype(np.int64), prepend=0)
    assert jumps.min() == 0 and jumps.max() < 256 and (BOUND-Q+1)*64 <= 2**32
    records = np.empty(len(events), dtype=[("jump", "u1"), ("hit", "<u4")])
    records["jump"] = jumps
    records["hit"] = (events[:, 0]-Q)*64 + ranks
    path = Path(__file__).with_name("prime_thirteen_magic_scan_data.js")
    payload = b'window.magicScanBase64 = "' + b64encode(records) + b'";\n'
    path.write_bytes(payload)
    print("Viewer data bytes, SHA256", len(payload), sha256(payload).hexdigest())


def summarize(chunks, viewer):
    events = np.concatenate(chunks)
    events = events[np.lexsort((events[:, 2], events[:, 1], events[:, 0]))]
    print("All events", len(events), sha256(events).hexdigest())
    # Sorted by p, so the first hit at each (k, seed) is its least divisor.
    code = (events[:, 2]-1)*len(SITES) + np.searchsorted(SITES, events[:, 1])
    unique, indices = np.unique(code, return_index=True)
    least = events[np.sort(indices)]
    print("Least events", len(least), sha256(least).hexdigest())
    losses = np.bincount(unique // len(SITES), minlength=COUNT)
    hist = np.bincount(losses)
    assert len(losses) == COUNT and sum(losses.tolist()) == len(least)
    groups = []
    for count, size in enumerate(hist):
        if not size:
            groups.append([0, None, []])
            continue
        k = int(np.argmax(losses == count)) + 1
        hits = least[least[:, 2] == k, :2].tolist()
        assert len(hits) == count
        groups.append([int(size), k, hits])
    print("Histogram", hist.tolist())
    data = dict(bound=BOUND, eliminated=len(least), groups=groups)
    print("Viewer", json.dumps(data, separators=(",", ":")))
    total = COUNT * len(SITES)
    original = 4_828_022
    quota = (original*(total-len(least)) + total-1) // total
    print("Survivors, original, new, saved", total-len(least), original, quota, original-quota)
    if viewer:
        assert sha256(least).hexdigest() == "86b305b65a9888ce4e7791fa5192d2a47bc7d649084d24b986595092ad8c5b09"
        export(events[indices], unique % len(SITES))


def main():
    setrlimit(RLIMIT_CPU, (120, getrlimit(RLIMIT_CPU)[1]))
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--viewer", action="store_true", help="write the verified viewer dataset")
    args = parser.parse_args()
    check_boundaries()
    started = process_time()
    batches, trees, reduced, constants = prepare()
    prep = process_time() - started
    print("Primes, batches, preparation", sum(map(len, batches)), len(batches), prep)
    costs = np.zeros((2, 2, 2))  # band, order, method
    shared = 0.0
    inactive = 0
    chunks = []
    for i, (primes, tree, tail) in enumerate(zip(batches, trees, reduced, strict=True)):
        started = process_time()
        inputs = coefficients(primes, tree, tail, constants)
        inactive += len(primes) - len(inputs[0])
        shared += process_time() - started
        results = {}
        for index in (i % 2, 1 - i % 2):
            started = process_time()
            results[index] = pack((direct, shortcuts)[index](*inputs))
            costs[int(primes[0] > HOLDOUT), i % 2, index] += process_time() - started
        assert np.array_equal(results[0], results[1])
        chunks.append(results[0])
        if (i+1) % 16 == 0:
            print("Through", primes[-1], "coefficient CPU", round(shared, 3))
    started = process_time()
    summarize(chunks, args.viewer)
    selection = process_time() - started
    print("Inactive primes, coefficients, selection", inactive, shared, selection)
    print("Kernel CPU by band, order, method", costs.tolist())
    kernels = costs.sum(axis=(0, 1))
    totals = prep + shared + kernels + selection
    print("Kernel CPU, total per arm, total speed ratio", kernels, totals, totals[0]/totals[1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
