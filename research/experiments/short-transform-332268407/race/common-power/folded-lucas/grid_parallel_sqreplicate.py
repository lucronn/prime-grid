"""Fresh Prime Grid interval, matched control scans, and independent divisor checks."""
from collections import Counter
from decimal import Decimal, localcontext
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from resource import getrusage, RUSAGE_CHILDREN
from struct import pack
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx

from grid_companion_powers import LAST as PIXEL_END, viewer_sieve
from grid_parallel_sqperiod import repeat_hits
from grid_parallel_sqprimitive import HEIGHT, LAST
from grid_parallel_sqprune import TOP, order_mark, sparse_scan
from grid_parallel_sqselect import SURVIVING, select, survivor_flags as frozen
from grid_parallel_sqsplits import strips

BIN = 1_000_000
REPEATS = 20
FILE = Path(__file__).with_suffix(".u32le")
SURVIVORS = 6_805_915
DIGEST = "3427ba5cbd59e1509b87bc62940ad10e0916b6e8c0b3deee81b96029116720cc"
MASK_DIGEST = "2f15fe05e7f759cdf9d22f03fbdc9a508763255064a8606138a769f3007c773f"


def survivor_flags():
    """One byte per position, open if one, indexed by r minus one."""
    data = FILE.read_bytes()
    if sha256(data).hexdigest() != DIGEST:
        raise ValueError("Unexpected replication records")
    flags = frozen()
    flags[np.frombuffer(data, dtype="<u4")[::2]-1] = 0
    if sha256(np.packbits(flags, bitorder="little")).hexdigest() != MASK_DIGEST:
        raise ValueError("Unexpected combined survivor mask")
    return flags


def cpu():
    children = getrusage(RUSAGE_CHILDREN)
    return process_time() + children.ru_utime + children.ru_stime


def controls(selected):
    """Sample equally many viewer primes in each million-wide band, before scanning."""
    start = TOP + 1
    size = (PIXEL_END-start)//12+1
    last = start+12*(size-1)
    data = viewer_sieve(PIXEL_END, f"""
        process.stdout.write(primeProgression({last}, {size}, 12).reverse());
    """)
    pixels = np.frombuffer(data, dtype=np.uint8)
    assert len(pixels) == size
    assert all((p-start)%12 == 0 and pixels[(p-start)//12] for p in selected)
    random = np.random.default_rng(83048203)
    ordinary = [set() for _ in range(REPEATS)]
    marked = set()
    for band, count in sorted(Counter(p//BIN for p in selected).items()):
        lo = max(0, (band*BIN-start+11)//12)
        hi = ((band+1)*BIN-start+11)//12
        pool = start + 12*(lo+np.flatnonzero(pixels[lo:hi]))
        batches = random.choice(pool, size=(REPEATS, count), replace=False)
        for sample, batch in zip(ordinary, batches):
            sample.update(batch.tolist())
        # The additional control also meets the same order and prior-class filters.
        compatible = pool[((pool-1)%96 == 0) & ((pool-1)%1024 != 0) & ((pool-1)%729 != 0)]
        random.shuffle(compatible)
        for p in compatible.tolist():
            if order_mark(p, 2, 5):
                marked.add(p)
                count -= 1
                if count == 0:
                    break
        assert count == 0
    assert all(len(batch) == len(selected) for batch in ordinary+[marked])
    return ordinary, marked


def scan(primes, flags, lower=TOP, upper=PIXEL_END):
    with TemporaryDirectory() as tmp:
        hits = sparse_scan(Path(tmp), sorted(primes), flags, lower, upper)
    assert len(set(hits)) == len(hits)
    # Independent of the scan's unsigned 64-bit slope and modular formula.
    with localcontext() as ctx:
        ctx.prec = 75
        beta = (Decimal(3).ln()/Decimal(2).ln()-1)/2
        scale = 10**60
        slope = int(beta*scale)
    for r, p in hits:
        assert p in primes and 1 <= r <= LAST and flags[r-1]
        k = r*slope//scale
        assert k == r*(slope+1)//scale
        v = HEIGHT-r-2*k
        u = pow(3, r, p)*pow(2, v, p) % p
        assert (1+36*u**4)%p == 0
    return hits


def replicate():
    flags = frozen()
    assert np.count_nonzero(flags) == SURVIVING
    start = cpu()
    selected = select(flags, TOP, PIXEL_END)
    prep = cpu()-start
    start = cpu()
    ordinary, marked = controls(selected)
    print("Selector and control preparation CPU seconds", round(prep, 4), round(cpu()-start, 4))
    trials = set.union(*ordinary)
    assert len(trials) == REPEATS*len(selected)
    chosen = scan(selected, flags)
    baseline = scan(trials, flags)
    same_order = scan(marked, flags)
    frequencies = Counter(p for r, p in chosen)
    ranking = sorted(selected, key=lambda p: -selected[p][1])
    for length in (50, 500, 2000, len(selected)):
        forecast = sum(selected[p][1] for p in ranking[:length])
        print("Top, predicted, observed", length, round(forecast, 2),
              sum(frequencies[p] for p in ranking[:length]))
    best, peak = frequencies.most_common(1)[0]
    original = sorted(repeat_hits(best, tuple(strips())))
    assert [r for r in original if flags[r-1]] == [r for r, p in chosen if p == best]
    print("Best p, open hits, period, original hits, first, gaps",
          best, peak, selected[best][0], len(original), original[0],
          Counter(b-a for a, b in pairwise(original)))
    by_prime = Counter(p for r, p in baseline)
    totals = [sum(by_prime[p] for p in batch) for batch in ordinary]
    print("Matched incidence counts", totals)
    print("Mean, observed/mean", sum(totals)/REPEATS, len(chosen)*REPEATS/sum(totals))
    records = {}
    for name, hits in [("Chosen", chosen), ("Ordinary", baseline), ("Order", same_order)]:
        before = len(records)
        for r, p in hits:
            records.setdefault(r, p)
        print(name, "incidences, distinct positions, incremental", len(hits),
              len({r for r, p in hits}), len(records)-before)
    flags[np.array(list(records))-1] = 0
    data = b"".join(pack("<II", r, p) for r, p in sorted(records.items()))
    mask_hash = sha256(np.packbits(flags, bitorder="little")).hexdigest()
    print("Removed, open, data and mask SHA-256", len(records),
          np.count_nonzero(flags), sha256(data).hexdigest(), mask_hash)
    assert np.count_nonzero(flags) == SURVIVORS and mask_hash == MASK_DIGEST
    assert sha256(data).hexdigest() == DIGEST
    return data


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.prec = 144
    ctx.threads = 1
    result = replicate()
    if not FILE.exists():
        with FILE.open("xb") as stream:
            stream.write(result)
    assert FILE.read_bytes() == result
    assert np.count_nonzero(survivor_flags()) == SURVIVORS
