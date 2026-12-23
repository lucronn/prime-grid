"""Reassign K column jobs within each epoch and audit two persistent root slots."""

from collections import Counter
from hashlib import sha256
from struct import iter_unpack, pack

import gfn_discovery_parity_kernel as parity
from gfn_discovery_shift_order import half_field, rejected, schedule, words
from gfn_discovery_split_lanes import TWIN_OFFSET, check_source, root_sectors


LOW = 0xffffff
SELECT = 4  # Spare in K. Strip before passing a word to its strict host verifier.
SLOTS = (
    [(0, 10)] * 2 + [(1,)] * 2
    + [(r, 9 if r < 5 else 10) for r in range(2, 9)] * 2
    + [(0, 9)] * 2 + [(1, 10)] * 2
    + [(r, 0 if r < 6 else 1) for r in range(2, 9)] * 2
    + [(0, 9)] * 2 + [(0, 10)] * 2
)


def assign(row):
    """Match half-fields to blocks of the original direction by augmenting paths."""
    placed = [0] * len(row)

    def place(job, seen):
        field = (job >> 4) & 15
        for block, slots in enumerate(SLOTS):
            if block in seen or field not in slots or row[block] & 3 != job & 3:
                continue
            seen.add(block)
            if not placed[block] or place(placed[block], seen):
                placed[block] = job
                return True
        return False

    for word in row:
        if word & 3:
            assert place(word & LOW, set()), "no matching"
    result = []
    for block, job in enumerate(placed):
        slot = SLOTS[block].index((job >> 4) & 15) if job else 0
        result.append((row[block] & ~LOW) | job | (slot << 2))
    return result


def audit_epoch(original, remapped):
    assert len(original) == len(remapped) == 40
    clean = [word & ~SELECT for word in remapped]
    for block, (before, after) in enumerate(zip(original, clean, strict=True)):
        assert before >> 24 == after >> 24, "carry byte"
        assert before & 3 == after & 3, "action"
        packet = half_field(after)
        index = (remapped[block] >> 2) & 1
        if packet is None:
            assert index == 0, "idle slot"
        else:
            assert index < len(SLOTS[block]), "missing bank"
            assert SLOTS[block][index] == packet // 2 % 11, "wrong bank"
    assert sorted(w & LOW for w in original) == sorted(w & LOW for w in clean), "jobs"
    return clean


def restore(image):
    assert len(image) == 24320
    columns = []
    for block, words_by_epoch in enumerate(iter_unpack("<152I", image)):
        tag = words_by_epoch[142]
        fields = tuple(f for f in (tag & 15, tag >> 4) if f != 15)
        assert fields == SLOTS[block] and tag & 15 != 15, "slot tag"
        assert not any(words_by_epoch[143:]), "padding"
        columns.append(words_by_epoch[:142])
    return [list(row) for row in zip(*columns, strict=True)]


def dispatch():
    original = words(parity.kernel.table())
    assert len(original) == 142
    remapped = [assign(row) for row in original]
    clean = [audit_epoch(old, new) for old, new in zip(original, remapped, strict=True)]
    assert schedule(original) == schedule(clean)
    fields = [{(w >> 4) & 15 for w in block if w & 3} for block in zip(*clean, strict=True)]
    assert fields == list(map(set, SLOTS))
    jobs = Counter(w & 3 for row in clean for w in row)
    assert jobs == {0: 48, 1: 2816, 2: 2816}
    counts = [Counter((w >> 4) & 15 for w in row if w & 3) for row in original]
    assert sum(counts, Counter()) == Counter({f: 512 for f in range(11)})
    assert sum(max(c[f] for c in counts) for f in range(11)) == 68
    print("Roles", jobs, "fields per block", Counter(map(len, fields)))
    print("Jobs moved", sum(a != b for x, y in zip(original, clean) for a, b in zip(x, y)))

    # Store both four-bit field ids in word 142 of the existing 152-word stride.
    image = bytearray()
    for block, slots in enumerate(SLOTS):
        tag = slots[0] | ((slots[1] if len(slots) == 2 else 15) << 4)
        image.extend(pack("<152I", *(row[block] for row in remapped), tag, *([0] * 9)))
    assert restore(image) == remapped
    print("Packed table with selectors and tags", sha256(image).hexdigest())

    errors = Counter()
    damaged = image.copy()
    damaged[142 * 4] ^= 1
    rejected(lambda: restore(damaged), "slot tag")
    errors["slot tag"] += 1
    for old, new in zip(original, remapped, strict=True):
        for block, word in enumerate(new):
            bad = new.copy()
            bad[block] ^= SELECT
            reason = "wrong bank" if len(SLOTS[block]) == 2 else "missing bank"
            reason = reason if word & 3 else "idle slot"
            rejected(lambda: audit_epoch(old, bad), reason)
            errors[reason] += 1
    for mask, reason in ((1 << 24, "carry byte"), (1, "action"), (16, "wrong root"), (8, "jobs")):
        bad = remapped[0].copy()
        bad[0] ^= mask
        rejected(lambda: audit_epoch(original[0], bad), reason)
        errors[reason] += 1
    print("Rejected", sum(errors.values()), dict(errors))
    return jobs[1] + jobs[2]


# A compact bank retains K's first 70 Roots and first 238 RootTwins verbatim.
SINGLE = 70 * 8
TWINS = 238 * 16
STRIDE = SINGLE + TWINS
START = 8192 * 4 + 33 * 16 * (16 + 8) + 16 * 4


def bank_check(addresses, size):
    """Check each 128-byte service group with repeated-word broadcast."""
    lanes = 128 // size
    for start in range(0, len(addresses), lanes):
        group = addresses[start:start + lanes]
        touched = {a // 4 + k for a in group for k in range(size // 4)}
        assert len({w % 32 for w in touched}) == len(touched), "bank conflict"


def stage(base):
    copied = {}
    requests = sectors = 0
    for src, dst, extent in ((0, base, SINGLE), (TWIN_OFFSET, base + SINGLE, TWINS)):
        for start in range(0, extent, 32 * 16):
            offsets = range(start, min(start + 32 * 16, extent), 16)
            bank_check([dst + i for i in offsets], 16)
            requests += 1
            sectors += len({(src + i) // 32 for i in offsets})
            for i in offsets:
                for k in range(0, 16, 4):
                    copied[src + i + k] = dst + i + k
    assert (requests, sectors) == (10, 137)
    assert set(copied.values()) == set(range(base, base + STRIDE, 4))
    return copied


def check_reads(copied, inverse):
    """Count a common 16-byte header and a separate request for every plane."""
    used = set()
    amounts = Counter()

    def read(addresses, size):
        assert len(addresses) == 32 and len({a // 32 for a in addresses}) == 1
        for address in set(addresses):
            assert address % size == 0
            for k in range(0, size, 4):
                assert copied[address + k] == copied[address] + k
                used.add(address + k)
        bank_check([copied[a] for a in addresses], size)
        amounts[size] += 1

    for warp in range(16):
        lanes = range(32 * warp, 32 * warp + 32)
        read([0] * 32, 16)
        for n in (2, 32):
            prior = (n - 2) // 15
            rows = [(lane >> 4) % n for lane in lanes]
            mirror = [n - 1 - r for r in rows]
            read([8 * (2 + 2 * prior + inverse * n + r) for r in rows], 8)
            planes = [(inverse, rows), (2 + inverse, rows), (2 + inverse, mirror),
                      (4 + inverse, rows), (4 + inverse, mirror), (6, rows), (6, mirror)]
            for plane, group in planes:
                read([TWIN_OFFSET + 16 * (7 * prior + plane * n + r) for r in group], 16)
            assert root_sectors([r * (512 // n) for r in rows], 512 // n, inverse) == 7
    assert amounts == {16: 240, 8: 32}
    return used


def resources(jobs):
    check_source(None)
    assert "shared_bytes==65536" in parity.dispatch()
    assert "sizeof(CarryStorage)==12736" in parity.dispatch()
    assert "S column[8192]" in parity.ring()
    assert START == 45504 and START + 2 * STRIDE == 54240
    for slot in range(2):
        copied = stage(START + slot * STRIDE)
        assert check_reads(copied, False) | check_reads(copied, True) == set(copied)
    rejected(lambda: bank_check([0, 128], 16), "bank conflict")
    banks = sum(map(len, SLOTS))
    print("Bytes per bank, occupied and free per block", STRIDE, START + 2*STRIDE, 65536-START-2*STRIDE)
    print("Preload banks, warp loads and stores each, sectors, bytes", banks, banks*10,
          banks*137, banks*STRIDE)
    print("Direct sectors under grouped reads, shared logical bytes", jobs*16*17, jobs*512*256)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    resources(dispatch())
