"""Check spacing on trial primes omitted by the order-of-five condition."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
from struct import pack

import numpy as np
from flint import ctx

from grid_companion_powers import LAST as PIXEL_END, viewer_sieve
from grid_parallel_sqprune import BOUND, TOP, survivor_flags as before_first
from grid_parallel_sqreplicate import scan, survivor_flags as frozen
from grid_parallel_sqrotate import progression, schedule
from grid_parallel_sqselect import select, survivor_flags as before_second
from grid_parallel_sqwalk import walk

FILE = Path(__file__).with_suffix(".u32le")
SURVIVORS = 6_796_368
DIGEST = "69f39f8d90eda10bad5a42517033db2b04aaf549845a288902730d09ce02aa02"
MASK_DIGEST = "4d5c1eb30c53144c0617c2c14233b92eb49a9e3d0e8cef96ba82d0fa568237cb"


def survivor_flags():
    """Return the combined mask with one open bit per r, unpacked to bytes."""
    data = FILE.read_bytes()
    if sha256(data).hexdigest() != DIGEST:
        raise ValueError("Unexpected complementary trial records")
    flags = frozen()
    flags[np.frombuffer(data, dtype="<u4")[::2]-1] = 0
    if sha256(np.packbits(flags, bitorder="little")).hexdigest() != MASK_DIGEST:
        raise ValueError("Unexpected combined mask")
    return flags


def trial(lower, upper, flags):
    selected = select(flags, lower, upper, with_mark=False)
    predicted = set()
    for p, (index, _) in selected.items():
        # Independent test. Remove binary powers down to exactly four in the exponent.
        exponent = p-1
        while exponent % 32 == 0:
            exponent //= 2
        assert pow(5, exponent, p) == 1
        line = progression(p)
        assert line.stride*line.period == index
        for r in walk(*schedule(line)):
            if flags[r-1]:
                predicted.add((r, p))
    reference = scan(selected, flags, lower, upper)
    assert predicted == set(reference)
    counts = Counter(p for r, p in reference)
    print("Interval, matches, distinct, top, ratio to baseline",
          lower, upper, len(reference), len({r for r, p in reference}), counts.most_common(1),
          len(reference)/(np.count_nonzero(flags)*sum(4/(p-1) for p in selected)))
    return reference


def replay():
    early = trial(BOUND, TOP, before_first())
    late = trial(TOP, PIXEL_END, before_second())
    size = (PIXEL_END-1)//12+1
    pixels = viewer_sieve(PIXEL_END, f"""
        process.stdout.write(primeProgression({1+12*(size-1)}, {size}, 12).reverse());
    """)
    flags = frozen()
    records = []
    for r, p in sorted(early+late):
        assert p % 12 == 1 and pixels[p//12]
        if flags[r-1]:
            records.append((r, p))
            flags[r-1] = 0
    data = b"".join(pack("<II", r, p) for r, p in records)
    mask = sha256(np.packbits(flags, bitorder="little")).hexdigest()
    print("New records, open, data and mask SHA-256", len(records),
          np.count_nonzero(flags), sha256(data).hexdigest(), mask)
    print("Example and earlier interval count", records[0], sum(p <= TOP for r, p in records))
    assert mask == MASK_DIGEST and sha256(data).hexdigest() == DIGEST
    assert np.count_nonzero(flags) == SURVIVORS
    return data


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.threads = 1
    ctx.prec = 144
    result = replay()
    if not FILE.exists():
        with FILE.open("xb") as stream:
            stream.write(result)
    assert result == FILE.read_bytes()
    assert np.count_nonzero(survivor_flags()) == SURVIVORS
