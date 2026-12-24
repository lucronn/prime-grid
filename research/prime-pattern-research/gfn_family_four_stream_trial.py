"""Replay the 16 archived device windows with both host progression sieves."""

from hashlib import sha256
from math import exp, fsum, log1p
from pathlib import Path
from sys import byteorder
from tempfile import TemporaryDirectory

import numpy as np

from gfn_discovery_grid_reference import fold
import gfn_family_four_stream as stream
from gfn_family_four_stream_check import _strike_table, survivors

TRIAL = Path(__file__).with_name("gfn_family_four_trio.txt")
DIGEST = "1fd9d5d92bb599b1084ff29529f7db0d509229c28d4c42bc20f11810fb90a593"
LENGTH = 1 << 22
BLOCKS = LENGTH//stream.WIDTH
CUTOFFS = (13, 22)


def receipts():
    raw = TRIAL.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    by_start = {}
    visits = {}
    for line in raw.decode().splitlines():
        if not line.startswith("TRIAL "):
            continue
        fields = line.split()
        bits, start, size, arm, masked, passed = map(int, fields[1:7])
        if size != LENGTH or arm == 0 or start == stream.WARM:
            continue
        item = bits, masked, passed, int(fields[9], 16)
        assert by_start.setdefault(start, item) == item
        visits.setdefault(start, []).append(arm)
    assert len(by_start) == 16 and all(sorted(v) == [1, 1, 2, 2] for v in visits.values())
    return by_start


def replay(binary, plan, start):
    # Compare a single contiguous mask, the 16-block CPU batches and
    # independent Python slice sieving across the entire archived range.
    tasks = [(start, BLOCKS, b, stream.MASK_ONLY) for b in CUTOFFS]
    step = stream.BLOCKS*stream.WIDTH
    tasks.extend((t, stream.BLOCKS, b, stream.AUDIT)
                 for t in range(start, start+LENGTH, step) for b in CUTOFFS)
    records = list(stream.invoke(binary, plan, tasks))
    counts = []
    for i, b in enumerate(CUTOFFS):
        whole = records[i].mask
        parts = records[2+i::2]
        flags = survivors(start, BLOCKS, b)
        assert np.packbits(flags, bitorder="little").tobytes() == whole
        assert b"".join(row.mask for row in parts) == whole
        counts.append(flags.count(1))
        assert sum(row.kept for row in parts) == counts[-1]
    # invoke already checked that the two ordered lists agree byte for byte.
    data = b"".join(row.positions for row in records[3::2])
    return counts, data


def main():
    if not __debug__ or byteorder != "little":
        raise RuntimeError("Use a little-endian host with checks enabled")
    trial = receipts()
    primes, _ = _strike_table(22)
    ratio = exp(fsum(log1p(-1/p) for p in primes if p >= 1 << 13))
    print("Added primes, full-period expected reduction %", sum(p >= 1 << 13 for p in primes),
          100*(1-ratio))
    totals = np.zeros(3, dtype=np.int64)
    digest = sha256()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        plan, _, _ = stream.build(folder)
        source = Path(stream.__file__).with_suffix(".cpp").read_text()
        binary = stream.roots.compile_host(folder, "trial", source, sanitize=False)
        for width, t, _ in stream.panel(8):
            counts, data = replay(binary, plan, t)
            positions = np.frombuffer(data, dtype="<u8")
            assert (width, counts[0], len(positions), fold(positions)) == trial.pop(t)
            assert counts[0] > counts[1] >= len(positions)
            totals += (counts[0], counts[1], len(positions))
            digest.update(data)
            print("Width, old, new, passed, reduction %", width, *counts, len(positions),
                  100*(1-counts[1]/counts[0]))
    old, new, passed = totals
    assert not trial and old == 8_354_985 and passed == 2_440_735
    print("Positions, old, new, passed, saved, %, digest", LENGTH*16, *totals,
          old-new, 100*(1-new/old), digest.hexdigest())


if __name__ == "__main__":
    main()
