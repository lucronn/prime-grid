"""Replay sector ownership for streamed forward columns in the archived B run."""

from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from random import Random
from re import findall
from struct import pack

from gfn_family_packet import PRIMES, decode_lane, encode_lane
from mersenne_guarded_replay import RACE


ATTEMPT = "7d96d05952734a24b3580122d42ff0ba"
RUN = Path("cuda-gfn-family-column-middle-confirm") / ATTEMPT / "source"
SOURCE = Path(__file__).resolve().parents[1] / "experiments" / "short-transform-332268407" / "race" / RUN
if not SOURCE.is_dir():
    SOURCE = RACE / RUN
DIGESTS = {
    "gfn_family_column.inc": "02cb287f7e5040398be7777960796cd57fef19d6a520d50f3df33a1ba38465e2",
    "gfn_family_column_link.cu": "4989f42a08b9f58e3f2f3bafcb0b38cc36810f3a9681e5a32499f0323de155d7",
    "gfn_skipped_dispatch.cuh": "f906427f4490fe4b6f6a4b4b3d996c78d6792d05a70a645814da84da86647deb",
    "gfn_skipped_pair_transform.cuh": "ce5d0f7605e107134b519f53387c47a4e8a54bad9f371b21a75ffa0bd1005119",
    "gfn_reuse_transform.cuh": "a58c65ce93af2b0ed9bd65bd0f102caf5539a290a67db56652f4399b40ea5346",
    "gfn_both_segment.cuh": "16d9e8108473a4677e373afbd96f710e54da997f41eabd6c7911a657c4adde95",
}


def dispatch():
    for name, digest in DIGESTS.items():
        assert sha256((SOURCE / name).read_bytes()).hexdigest() == digest
    table = (SOURCE / "gfn_family_column.inc").read_text()
    blocks = [list(map(int, row.split(","))) for row in findall(r"\{([^{}]+)\}", table)]
    assert len(blocks) == 40 and all(len(block) == 143 for block in blocks)
    image = b"".join(pack("<143I36x", *block) for block in blocks)
    assert sha256(image).hexdigest() == "add347b9ffb9317adbeddcc07f7905ef01284a13689814da9d65f10819e6a197"

    owners = {}
    strips = defaultdict(list)
    for block, jobs in enumerate(blocks):
        for epoch, word in enumerate(jobs[:142]):
            if word & 3 != 1:
                continue
            plane, offset = divmod((word & 0x00ffe008)*2, 16384)
            tile, field = divmod(plane, 11)
            assert offset in (0, 16) and field == (word >> 4) & 15
            assert tile < 128 and (field, tile, offset) not in owners
            owners[field, tile, offset] = block, epoch
            strips[block, field].append(2*tile+offset//16)
    assert len(owners) == 2816
    spread = Counter()
    for field in range(11):
        for tile in range(128):
            a, b = (owners[field, tile, offset] for offset in (0, 16))
            assert a[1] == b[1] and a[0] != b[0]
        for base in range(0, 128, 2):
            writers = {owners[field, t, o][0] for t in (base, base+1) for o in (0, 16)}
            spread[len(writers)] += 1
    assert spread == {2: 546, 4: 158}
    print("Aligned quartets by block count", dict(spread))
    # Worst field-width case: pack the first five (variable) fields.
    # Skip the incomplete trailing quartet of each block and field.
    peak = Counter()
    for block in range(40):
        events = []
        for field in range(5):
            jobs = strips.get((block, field), ())
            for index in range(len(jobs)//4*4):
                tile, half = divmod(jobs[index], 2)
                _, epoch = owners[field, tile, 16*half]
                events.append((epoch, field, 12-4*(index % 4)))
        pending = [0]*5
        for _, field, residual in sorted(events):
            pending[field] = residual
            peak[block] = max(peak[block], 512*sum(pending))
        assert not any(pending)
    assert Counter(peak.values()) == {6144: 18}
    print("Peak retained bytes by active block, five narrow", dict(Counter(peak.values())))
    return strips


def ports():
    # Factor out the aligned field and tile planes on stores and the row
    # offset on loads. Both add multiples of 32 words to every address.
    stores = set()
    for warp in range(16):
        for reg in range(16):
            words = {(32*reg+2*warp+lane//16)*32+lane%16 for lane in range(32)}
            sectors = {x//8 for x in words}
            assert len(sectors) == 4 and stores.isdisjoint(sectors)
            stores.update(sectors)
    assert len(stores)*2816 == 2_883_584

    # Fixed field. Each column job sends exactly 8 words to each of two
    # reader warps, independently of the row's forward or inverse mask.
    rows = [(x >> 1) ^ (511 if x & 1 else 0) for x in range(512)]
    assert sorted(rows) == list(range(512))
    masks = {4*((512+(p % 32)*16+p//32) & 3) for p in rows}
    assert masks == {0, 4, 8, 12}
    for mask in masks:
        owner = {}
        for warp in range(8):
            for reg in range(16):
                sectors = Counter()
                for lane in range(32):
                    t = 32*warp+lane
                    u = (t & 215) | ((t & 8) << 2) | ((t & 32) >> 2)
                    tile = 8*(reg ^ mask)+u//32
                    sectors[tile, u%32//8] += 1
                assert len(sectors) == 4 and set(sectors.values()) == {8}
                for (tile, sector) in sectors:
                    key = 2*tile+sector//2, sector%2
                    assert key not in owner
                    owner[key] = warp
        assert len(owner)*512*11 == 2_883_584
        assert all(owner[h, k] == 2*((h//4) % 4)+k for h in range(256) for k in range(2))
    print("Stores and loads", len(stores)*2816, len(owner)*512*11)
    return owner


def stream():
    # Stage zero uses one mixed sector at the second output sector of
    # row A, leaving the fourth one free. Other stages use their own slots.
    rng = Random(2026122313)
    trials = 0
    for q in PRIMES:
        if q >= 1 << 30:
            continue
        expected = [[rng.randrange(q) for _ in range(64)] for _ in range(2)]
        work = {}
        pending = [b"", b""]
        for stage in range(4):
            parts = []
            for row in range(2):
                chunk = expected[row][16*stage:16*stage+16]
                data = pending[row] + encode_lane(chunk, q)
                slot = 4*stage+2*row
                work[slot] = data[:32]
                if stage:
                    work[slot+1] = data[32:64]
                else:
                    parts.append(data[32:48])
                pending[row] = data[64 if stage else 48:]
                assert len(pending[row]) == 12-4*stage
            if stage == 0:
                work[1] = b"".join(parts)
        assert len(work) == 15 and all(len(part) == 32 for part in work.values())

        def read(row):
            payload = work[2*row]+work[1][16*row:16*row+16]
            for stage in range(1, 4):
                slot = 4*stage+2*row
                payload += work[slot]+work[slot+1]
            return payload

        for row in range(2):
            data = read(row)
            values = [x for i in range(0, 240, 60) for x in decode_lane(data[i:i+60], q)]
            assert values == expected[row]
        # Simulate an overwrite of A's second output sector before B loads.
        # The pattern tags changed bytes without assuming an arithmetic result.
        before = read(1)
        work[1] = bytes(b ^ 1 for b in work[1])
        assert read(1) != before
        trials += 1
    assert trials == 55 and 512*12 <= 65536-54240
    print("Stream round trips and overwrite witnesses", trials, "peak scratch", 512*12)


def reads(strips, owner):
    # The two 8-word halves of each 60-byte job each use 30 bytes.
    # Map the logical byte stream of one row to its eight visible sectors.
    sector = [0]*32+[1]*16+[k for k in range(2, 8) for _ in range(32)]
    assert len(sector) == 240
    counts = Counter()
    narrow = 0
    for (_, field), jobs in strips.items():
        for j in range(0, len(jobs)-3, 4):
            narrow += field < 5
            readers = set()
            for byte, index in enumerate(sector):
                stage, parity = divmod(byte//30, 2)
                readers.add((owner[jobs[j+stage], parity], index))
            counts[15+2*len(readers)] += 1
    assert counts == {45: 684} and narrow == 312
    print("Same-block nonoverlapping quartets by literal cost", dict(counts),
          "of which variable", narrow)
    # The general deficient-pair test covers arbitrary regroupings too.
    for width in (8, 16, 24, 32):
        assert all(q**(3*width) >= 1 << (256*(3*(width//8)-1)) for q in PRIMES)
    assert len(PRIMES) == 64
    print("Widths protected across all 64 fields", (8, 16, 24, 32))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the sector and ownership checks")
    stream()
    reads(dispatch(), ports())
