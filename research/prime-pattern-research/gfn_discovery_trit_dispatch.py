"""Build and audit the 17-field ternary schedule without a device or candidate data."""

from collections import Counter
from hashlib import sha256
from math import ceil, log2
from struct import iter_unpack, pack, pack_into, unpack_from


FIELDS, ROWS, TILES = 17, 512, 128
PLANE = ROWS * 32
PITCH = TILES * 32
BLOCKS, GROUP = 40, 16
EPOCHS, STRIDE = 218, 224
FORWARD, INVERSE = 1, 2
IDLE = 255
SHARED_RECORDS = GROUP * 33
ROOT_START = 32768 + 24 * SHARED_RECORDS
ROOT_BYTES = 70 * 8 + 238 * 16


def slots(displacement):
    return [(b % FIELDS, (b + displacement) % FIELDS) for b in range(BLOCKS)]


def plan():
    # Invert the second half of the last tile first to supply all row seeds.
    columns = [(tile, field, half) for tile in range(TILES)
               for half in range(2) for field in range(FIELDS)]
    inverse = columns[-FIELDS:] + columns[:-FIELDS]
    shape = [(40, 0)] * 3 + [(20, 20)] * 211 + [(12, 28), (0, 40), (0, 40), (0, 24)]
    i = f = t = 0
    for ni, nf in shape:
        ready = min(len(columns), FIELDS + 2 * FIELDS * (t + 1))
        carry = IDLE
        if t < TILES and i >= ready:
            carry = t
            t += 1
        jobs = [(INVERSE, *j) for j in inverse[i:i + ni]]
        jobs += [(FORWARD, *j) for j in columns[f:f + nf]]
        yield jobs, carry
        i += ni
        f += nf
    assert i == f == len(columns) and t == TILES


def match(jobs, choices):
    """Maximum bipartite matching between jobs and the 40 lower roles."""
    assigned = [None] * BLOCKS

    def augment(job, seen):
        for b, banks in enumerate(choices):
            if b in seen or job[2] not in banks:
                continue
            seen.add(b)
            if assigned[b] is None or augment(assigned[b], seen):
                assigned[b] = job
                return True
        return False

    for job in jobs:
        if not augment(job, set()):
            return None
    return assigned


def table(epochs):
    failures = {}
    for delta in range(1, FIELDS):
        choices = slots(delta)
        failures[delta] = [e for e, (jobs, _) in enumerate(epochs)
                           if match(jobs, choices) is None]
    assert [d for d in failures if not failures[d]] == [7, 10]
    assert failures[3] == failures[14] == [214]
    # Independent Hall obstructions at the transition to forward-only work.
    for delta, fields in ((3, {2, 5, 8, 10, 11, 13, 14, 16}), (14, {6, 9, 12})):
        demand = sum(job[2] in fields for job in epochs[214][0])
        supply = sum(bool(fields.intersection(pair)) for pair in slots(delta))
        assert demand == supply + 1
    print("Unmatchable epochs by displacement", [len(v) for v in failures.values()])
    choices = slots(7)
    blocks = [[] for _ in choices]
    for jobs, carry in epochs:
        assigned = match(jobs, choices)
        assert assigned is not None
        for b, job in enumerate(assigned):
            word = (carry if b >= 8 else IDLE) << 24
            if job is not None:
                action, tile, field, half = job
                selector = choices[b].index(field)
                word |= ((tile * FIELDS + field) << 12) | (field << 4)
                word |= (selector << 3) | (half << 2) | action
            blocks[b].append(word)
    image = bytearray()
    for row, (first, second) in zip(blocks, choices, strict=True):
        assert len(row) == EPOCHS
        image += pack("<219I20x", *row, first | (second << 5))
    return bytes(image)


def decode(image):
    """Read the staged bank tags and recover fields from work addresses."""
    assert len(image) == 4 * BLOCKS * STRIDE
    rows = []
    for b, words in enumerate(iter_unpack("<224I", image)):
        tag = words[EPOCHS]
        banks = (tag & 31, tag >> 5)
        assert banks == (b % 17, (b + 7) % 17), "root tag"
        assert not any(words[EPOCHS + 1:]), "padding"
        row = []
        for word in words[:EPOCHS]:
            action = word & 3
            assert action != 3 and not word & 0xe00, "reserved bits"
            job = None
            if action:
                offset = (word & 0x00fff004) << 2
                plane, start = divmod(offset, PLANE)
                tile, field = divmod(plane, FIELDS)
                assert offset + 32 * (ROWS - 1) + 15 < TILES * FIELDS * PLANE, "range"
                assert start in (0, 16) and field == (word >> 4) & 31, "physical field"
                assert field == banks[(word >> 3) & 1], "wrong bank"
                job = (action, tile, field, start // 16)
            else:
                assert not word & 0xffffff, "idle"
            row.append((job, word >> 24))
        rows.append(row)
    return list(zip(*rows, strict=True))


def dependencies(rows):
    times = {}
    carries = [[] for _ in range(32)]
    for e, row in enumerate(rows):
        for b, (job, tile) in enumerate(row):
            if job is not None:
                assert job not in times, "repeated job"
                times[job] = e
            if tile != IDLE:
                assert b >= 8 and tile == len(carries[b - 8]), "carry order"
                carries[b - 8].append(e)
    assert all(len(group) == TILES for group in carries), "missing carry"
    assert len(times) == 4 * TILES * FIELDS
    gaps = Counter()
    for tile, group_times in enumerate(zip(*carries, strict=True)):
        first = min(group_times)
        last = max(group_times)
        positions = [(tile, field, half) for field in range(FIELDS) for half in (0, 1)]
        left = max(times[INVERSE, *pos] for pos in positions)
        right = min(times[FORWARD, *pos] for pos in positions)
        assert left < first and last < right, "ordering"
        gaps[first - left, right - last] += 1
    for row in range(ROWS):
        seed = carries[row // GROUP][0]
        overwritten = carries[((row - 1) % ROWS) // GROUP][-1]
        for q in range(FIELDS):
            assert times[INVERSE, TILES - 1, q, 1] < seed < overwritten, "seed race"
    return carries, gaps


def addresses():
    # A half-column has the same footprint before and after the lane transpose.
    outer, inner = set(), set()
    for lane in range(512):
        permuted = lane ^ (272 * (((lane >> 4) ^ (lane >> 8)) & 1))
        for d in range(16):
            base = 1024 * d + lane % 16
            inner.add(base + 32 * (lane // 16))
            outer.add(base + 32 * (permuted // 16))
    assert outer == inner and len(inner) == PLANE // 2
    owners = {32 * (GROUP * g + warp) + lane
              for g in range(32) for warp in range(GROUP) for lane in range(32)}
    assert inner | {x + 16 for x in inner} == owners == set(range(PLANE))
    # Tile-major field planes partition the work array by the quotient alone.
    bases = {(t * FIELDS + q) * PLANE for q in range(FIELDS) for t in range(TILES)}
    assert bases == set(range(0, FIELDS * ROWS * PITCH, PLANE))
    print("Words per in-place pass", len(bases) * len(owners))


def shared():
    # Vector arrays are separate so that an aligned 128-byte service group
    # never addresses different words on one shared-memory bank.
    parts = ((32768, 16), (32768 + 16 * SHARED_RECORDS, 8))
    touched = set()
    for start, width in parts:
        assert start % width == 0
        for record in range(SHARED_RECORDS):
            addr = start + width * record
            touched.update(range(addr, addr + width, 4))
    assert touched == set(range(32768, ROOT_START, 4))
    assert ROOT_START + 2 * ROOT_BYTES == 54176
    groups = 0
    requests = [[warp * 33 for warp in range(GROUP)]]
    for warp in range(GROUP):
        for flip in (0, 1):
            base = [33 * warp + (i ^ (31 * flip)) for i in range(32)]
            for shift in (flip, 1 - flip):
                requests.append([slot + shift for slot in base])
    for request in requests:
        for start, width in parts:
            lanes = 128 // width
            for pos in range(0, len(request), lanes):
                words = [(start + slot * width + i) // 4
                         for slot in request[pos:pos + lanes] for i in range(0, width, 4)]
                assert len(words) == len({w % 32 for w in words}) == 32
                groups += 1
    print("Shared service groups and footprint", groups, ROOT_START + 2 * ROOT_BYTES)


def seam(carries, fault=None):
    """Send a unique symbolic record for (p0,p1,p2,p3,p4,h) at every digit."""
    length = ROWS * PITCH
    seeds = set()
    for group, sequence in enumerate(carries):
        records = [None] * SHARED_RECORDS
        for warp in range(GROUP):
            row = GROUP * group + warp
            local = (32 * row - (2 if fault == "distance" else 1)) % PLANE
            draw = (PITCH * row - 1) % length
            for q in range(FIELDS):
                address = ((TILES - 1) * FIELDS + q) * PLANE + local
                plane, lane = divmod(address, PLANE)
                tile, field = divmod(plane, FIELDS)
                decoded = (lane // 32) * PITCH + 32 * tile + lane % 32
                assert decoded == draw and field == q and lane % 32 == 31, "seed address"
                seeds.add(address)
            # 1-based label gives an observable sign at both ends, even at zero.
            records[33 * warp] = -(draw + 1) if row == 0 and fault != "sign" else draw + 1
        # The 512-thread upper barrier publishes all sixteen seeds here.
        for tile, epoch in enumerate(sequence):
            flip = (epoch if fault == "epoch" else tile) & 1
            for warp in range(GROUP):
                start = (GROUP * group + warp) * PITCH + 32 * tile
                origin = (32 if fault == "stride" else 33) * warp
                for lane in range(32):
                    slot = origin + (lane ^ (31 * flip))
                    records[slot + 1 - flip] = start + lane + 1
                # A warp synchronization separates the writes and reads.
                for lane in range(32):
                    slot = origin + (lane ^ (31 * flip))
                    expected = start + lane or -length
                    assert records[slot + flip] == expected, "predecessor"
    assert len(seeds) == ROWS * FIELDS
    print("Seeds, seed field addresses, predecessor records", ROWS, len(seeds), length)


def reject(reason, action, *args):
    try:
        action(*args)
    except AssertionError as error:
        assert str(error) == reason, (reason, str(error))
        return
    raise AssertionError(f"accepted corruption: {reason}")


def controls(image, rows, carries):
    for index, mask, reason in ((0, 8, "wrong bank"), (0, 4096, "physical field"),
                                (EPOCHS, 1, "root tag"), (EPOCHS + 1, 1, "padding")):
        damaged = bytearray(image)
        word, = unpack_from("<I", image, index * 4)
        pack_into("<I", damaged, index * 4, word ^ mask)
        reject(reason, decode, damaged)
    trial = [list(row) for row in rows]
    first = carries[0][0]
    job, _ = trial[first][8]
    trial[first][8] = (job, 1)
    reject("carry order", dependencies, trial)
    trial = [list(row) for row in rows]
    # Advance just one group to the epoch of its last inverse producer.
    trial[first][8] = (job, IDLE)
    trial[first - 1][8] = (trial[first - 1][8][0], 0)
    reject("ordering", dependencies, trial)
    # Exchange two inverse halves of tile 127. Ordinary I/C/F order still holds.
    trial = [list(row) for row in rows]
    positions = [(e, b) for e, row in enumerate(rows) for b, (job, _) in enumerate(row)
                 if job and job[:3] == (INVERSE, TILES - 1, 0)]
    assert len(positions) == 2
    for e, b in positions:
        job, carry = trial[e][b]
        trial[e][b] = ((*job[:3], 1 - job[3]), carry)
    reject("seed race", dependencies, trial)
    for fault in ("distance", "sign", "epoch", "stride"):
        reason = "seed address" if fault == "distance" else "predecessor"
        reject(reason, seam, carries, fault)
    print("Rejected eleven address, ordering and predecessor corruptions")


def budget():
    # Recover an internal S boundary from gfn_family_column_forty.py, replacing
    # the old K middle by B. Charge the cube the same instruction paths per field.
    pipeline, remainder = divmod(233341003838 - 1584 * 45056 * 1327 - 82636468, 1583)
    assert remainder == 0 and pipeline == 87525014
    binary = pipeline + 45056 * 1286
    middle = FIELDS * 4096
    transforms = middle * (641 + 591 + 1286)
    setup = 1280 * 16 + 80 * (10 * 11 + 10 * 4 + 9 * 3 + 8 * 8 + 2 * 9)
    loops = 1280 * (10 * EPOCHS - 5)
    grid = (EPOCHS - 1) * BLOCKS * (16 * 32 + 34)
    room = log2(3) * binary - transforms - setup - loops - grid
    active = ROWS * TILES
    print("Binary, cube transforms, overhead, remaining visits/active carry warp",
          binary, transforms, setup + loops + grid, round(room / active, 6))
    for carry in (600, 650, 700):
        print("Carry and extra visits/middle warp", carry, round((room - active * carry) / middle, 6))
    print("Middle waves at 3, 2 blocks/SM",
          [(q, ceil(q * 512 / 120), ceil(q * 512 / 80)) for q in (11, 17)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    jobs = list(plan())
    assert len(jobs) == ceil(4 * FIELDS * TILES / BLOCKS) == EPOCHS
    data = table(jobs)
    assert sha256(data).hexdigest() == "e072db761fa446d7cb57701da59baf4612bb61e945fa807186af540fc5c1c1c2"
    print("Bytes and table SHA-256", len(data), sha256(data).hexdigest())
    schedule = decode(data)
    for row, (expected, tile) in zip(schedule, jobs, strict=True):
        assert Counter(j for j, _ in row if j) == Counter(expected)
        assert [t for _, t in row] == [IDLE] * 8 + [tile] * 32
    sequences, margins = dependencies(schedule)
    print("Carry endpoints, strict epoch gaps", sequences[0][0], sequences[0][-1], margins)
    addresses()
    shared()
    seam(sequences)
    controls(data, schedule, sequences)
    budget()
