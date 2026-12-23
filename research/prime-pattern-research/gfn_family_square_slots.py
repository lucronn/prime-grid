"""Reassign a whole half-field schedule with an optimal number of bank copies.

The original schedule puts two fields under extra inverse pressure and
two under extra forward pressure. Use regular roles 2, 3 and 4 for the
three corrected fields. A job may move between blocks in one epoch only.
"""

from collections import Counter
from hashlib import sha256
from pathlib import Path
from struct import iter_unpack, pack
from sys import argv

from gfn_discovery_shift_order import half_field, schedule, words
from gfn_family_column import TABLE
from gfn_family_square_dispatch_check import ORIGINAL


# Schedule role -> physical field. Reordering jobs never reorders the arithmetic.
FIELD = (3, 4, 0, 1, 2, 5, 6, 7, 8, 9, 10)
# Two copies of each dedicated role, then flexible regular and heavy roles.
ROLES = ([(i,) for i in (2, 3, 4, 0) for _ in range(2)]
         + [(i,) for i in (1, 10) for _ in range(2)]
         + [(i,j) for i,j in ((2,0), (3,9), (4,10)) for _ in range(2)]
         + [(i,j) for i in range(5,9) for j in (0,1,9,10)]
         + [(i,j) for i,j in ((0,9), (1,9), (1,10)) for _ in range(2)])


def slots(balance_waits):
    choices = ROLES.copy()
    if balance_waits:
        # Two idle blocks can swap their inverse tasks with the two
        # forward tasks on the carry-active blocks at epochs 12, 23, ...
        for block in (6,7,10,11):
            assert choices[block] in ((0,), (10,))
            choices[block] = (0,10)
    return tuple(tuple(FIELD[r] for r in pair) for pair in choices)


def replace_field(word):
    """Move the job's field label and the field within the same physical tile."""
    if not word & 3:
        return word
    old = (word >> 4) & 15
    new = FIELD[old]
    return word + ((new-old) << 4) + ((new-old) << 13)


def match(row, banks, balance_waits):
    jobs = [replace_field(word) & 0xffffff for word in row if word & 3]
    # With inverses present the six corrected inverse tasks get first
    # choice of idle-carry blocks. When there are only two regular inverses,
    # they share these eight blocks with six corrected forwards.
    ordinary_inverse = sum((word & 3) == 2 and (word >> 4 & 15) >= 3 for word in jobs)
    forwards = sum(word & 3 == 1 for word in jobs)
    assigned = [0]*40

    def place(job, seen):
        field = job >> 4 & 15
        inverse = job & 3 == 2
        priority = (inverse and field < 3) or (ordinary_inverse <= 2 and (inverse or field < 3))
        if balance_waits and not inverse and forwards == 2:
            priority = True
        for block, choices in enumerate(banks):
            if block in seen or field not in choices:
                continue
            if priority and row[block] >> 24 != 255:
                continue
            seen.add(block)
            if not assigned[block] or place(assigned[block], seen):
                assigned[block] = job
                return True
        return False

    for job in jobs:
        assert place(job,set()), "assignment failed"
    for i, job in enumerate(assigned):
        slot = banks[i].index(job >> 4 & 15) if job else 0
        assigned[i] = (row[i] & 0xff000000) | job | (slot << 2)
    return assigned


def generate(epochs, balance_waits=False):
    banks = slots(balance_waits)
    assert sorted(FIELD) == list(range(11)) and len(banks) == 40
    mapped = [match(row,banks,balance_waits) for row in epochs]
    tags = [pair[0] + 16*(pair[1] if len(pair) == 2 else 15) for pair in banks]
    blocks = list(zip(*mapped, tags, strict=True))
    return b"".join(pack("<143I36x", *block) for block in blocks)


def check(epochs, image, balance_waits=False):
    """Decode the physical locator first. Recreate the expected roles separately."""
    assert len(image) == 24_320
    blocks = list(iter_unpack("<152I", image))
    actual, peak = Counter(), Counter()
    for block in blocks:
        assert not any(block[143:]), "padding"
        slots = [block[142]%16, block[142]//16]
        assert slots[0] < 11 and (slots[1] < 11 or slots[1] == 15)
        used = set()
        for word in block[:142]:
            slot = word >> 2 & 1
            job = half_field(word & ~4)
            if job is None:
                assert slot == 0, "idle"
            else:
                field = (job//2)%11
                assert slots[slot] == field, "misdirected bank"
                used.add(field)
        assert sorted(used) == sorted(i for i in slots if i < 11)
        actual.update(used)
    decoded = list(zip(*(b[:142] for b in blocks), strict=True))
    clean = []
    for old, new in zip(epochs, decoded, strict=True):
        demand = Counter()
        expected = Counter()
        for word in old:
            job = half_field(word)
            if job is None:
                continue
            tile, pos = divmod(job, 22)
            field = FIELD[pos//2]
            expected[word & 3, tile, field, pos%2] += 1
            demand[field] += 1
        observed = Counter()
        for a, b in zip(old,new,strict=True):
            assert a >> 24 == b >> 24, "carry moved"
            job = half_field(b & ~4)
            if job is not None:
                tile, pos = divmod(job,22)
                observed[b & 3, tile, pos//2, pos%2] += 1
        assert observed == expected, "half-field jobs"
        peak |= demand
        clean.append([w & ~4 for w in new])
    assert schedule(epochs) == schedule(clean)
    assert sum(peak.values()) == 68
    if balance_waits:
        peak.update({FIELD[0]:2, FIELD[10]:2})
    assert peak == actual
    return decoded


def audit(root, balance_waits=False):
    contents = (root/"base"/TABLE).read_text()
    epochs = words(contents)
    original = b"".join(pack("<142I40x", *col) for col in zip(*epochs,strict=True))
    assert sha256(original).hexdigest() == ORIGINAL
    image = generate(epochs,balance_waits)
    decoded = check(epochs,image,balance_waits)
    for offset, bit, msg in [(0,2,"misdirected bank"), (0,3,"half-field jobs"),
                             (0,24,"carry moved"), (143,1,"padding")]:
        damaged = bytearray(image)
        damaged[4*offset+bit//8] ^= 1 << (bit%8)
        try:
            check(epochs,damaged,balance_waits)
        except AssertionError as error:
            assert str(error) == msg, (msg, error)
        else:
            raise AssertionError("missed " + msg)
    print("Rotated schedule, number of banks, negative controls", sha256(image).hexdigest(),
          sum(map(len,slots(balance_waits))), 4)
    return decoded


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    audit(Path(argv[1]))
    audit(Path(argv[1]),True)
