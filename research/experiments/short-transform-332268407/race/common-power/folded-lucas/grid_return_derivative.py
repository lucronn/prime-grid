"""Check adjacent binomial moments and inspect the high-valuation labels."""

from collections import Counter, defaultdict
from hashlib import sha256
from math import isqrt
from pathlib import Path
from time import process_time

from flint import fmpz

from grid_return_rows import ADDITIONAL
from grid_return_supply import M, make_grid
from proth_interval_fastcarry import literal


EXCLUSIONS = (
    (4573, 6696, 81013), (675, 3737, 86371), (50, 3613, 87337),
    (627, 7554, 88667), (715, 3962, 92669), (622, 7156, 103913),
    (87, 6058, 105407), (1038, 1139, 106747), (442, 6712, 106921),
    (5311, 5921, 128413), (1964, 7185, 135241), (5263, 7949, 168029),
    (2805, 851, 172981), (3241, 5965, 175757), (659, 527, 189347),
    (1824, 4362, 200231), (5899, 5931, 200891), (5390, 6473, 203627),
    (4996, 3687, 236729), (1178, 2190, 243011),
)


def small():
    # Two literal rational products bracket both a sign match and a miss.
    precision = 2
    c, j, index = 10, 6, 3**9
    shift, period = 3**(c-j), 3**c-1
    tested = 0
    for n, scale, b in ((5, 256, 169), (7, 128, 41)):
        q = n*scale
        assert 3**j < q < 2 * 3**j and b % n == n-1 and b % scale == 3**c % scale
        sign = int(pow(3, c, n) == n-1)
        for offset in (-2, -1, 0, 1, 2, 3, 9, 26):
            before = literal(b, q, index + offset, precision)
            after = literal(b*period - shift*q, q*period, index + offset, precision)
            expected = 0 if offset < 0 else sign*literal(b, q, offset, precision)
            assert (after-before) % 9 == expected
            tested += 1
    print("Paired literal checks", tested)


def high_valuations():
    rows, cols = make_grid()
    mask = Path(__file__).with_name("grid_return_rows.bits").read_bytes()
    assert len(mask) == 1024 * len(rows)
    assert sha256(mask).hexdigest() == "0f9521209c497842bdce1503bc2274722155c32dce13b0026ac8f8a24b184d6b"
    assert int.from_bytes(mask, "little").bit_count() == 11_459_326
    modulus = 3**11
    lookup = defaultdict(list)
    for j, b in enumerate(cols):
        lookup[b % modulus].append(j)
    shift = -pow(2, M+1, modulus)
    all_labels = Counter()
    surviving = {}
    for i, a in enumerate(rows):
        for j in lookup[pow(shift*a, -1, modulus)]:
            d = a*cols[j]
            valuation = 11
            while (1 + d*pow(2, M+1, 3**(valuation+1))) % 3**(valuation+1) == 0:
                valuation += 1
            all_labels[valuation] += 1
            if mask[1024*i + j//8] & (1 << (j % 8)):
                surviving[i, j, valuation] = d
    for i, j, q in ((1543, 7597, 7703), (471, 7153, 8669),
                    (3541, 3899, 9833), (2567, 1606, 46601)):
        assert (rows[i]*cols[j]*pow(2, M, q)+1) % q == 0
        assert not mask[1024*i + j//8] & (1 << (j % 8))
    assert sum(all_labels.values()) == 855
    assert len(surviving) == 187
    print("All and retained by valuation", all_labels, Counter(z[2] for z in surviving))
    return surviving


def deeper_screen(surviving):
    limit = 2**18
    flags = bytearray(b"\1") * limit
    for p in range(2, isqrt(limit)+1):
        if flags[p]:
            flags[p*p:limit:p] = bytes((limit - p*p + p - 1)//p)
    remaining = surviving.copy()
    found = {}
    for q in range(65_537, limit, 2):
        if not flags[q]:
            continue
        target = -pow(2, -M, q) % q
        for position in [pos for pos, d in remaining.items() if d % q == target]:
            d = remaining.pop(position)
            assert fmpz(q).is_prime()
            assert (1 + d*pow(2, M, q)) % q == 0
            found[position] = q
            print(*position, q)
    assert len(found) == 20 and (4201, 7464, 15) in remaining
    assert tuple((i, j, q) for (i, j, _), q in found.items()) == EXCLUSIONS
    return found


def ordered_overlap(surviving):
    controls = [*ADDITIONAL, 1_331_864_399]
    assert len(controls) == 30
    overlaps = []
    for q in controls:
        target = -pow(2, -M, q) % q
        overlaps.extend(pos for pos, d in surviving.items() if d % q == target)
    print("Ordered controls overlapping the high valuations", overlaps)
    assert not overlaps
    return overlaps


if __name__ == "__main__":
    start = process_time()
    small()
    candidates = high_valuations()
    extra = deeper_screen(candidates)
    ordered = ordered_overlap(candidates)
    print("Extra exclusions after removing overlap", len(extra.keys() - set(ordered)))
    print("CPU seconds", process_time() - start)
