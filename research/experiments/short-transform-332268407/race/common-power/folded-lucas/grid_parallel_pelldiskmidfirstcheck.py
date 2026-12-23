"""Ordinary and odd-valuation trial counts for the first two midpoint rows.

An odd valuation excludes the mark only with the required nonsquare evidence.
This replay counts the valuations independently of that separate check.
"""

from hashlib import sha256
from math import isqrt
from pathlib import Path
from time import process_time

import numpy as np

from grid_parallel_identities import FILES

Q = 332_192_808
LIMIT = 71_582_789
SIZE = 1 << 21
START = 56
BASES = (4 * START - 1, 4 * START + 1)
J = (134_201_400, 134_135_864)


def supports():
    """Multiply sparse triangular series as binary integers, with XOR instead of carries."""
    clip = (1 << SIZE) - 1
    rows = []
    for j in J:
        exponent = ((1 << 27) - j) // 8
        value = 1
        for b in reversed(range(exponent.bit_length())):
            if not (exponent >> b) & 1:
                continue
            result = 0
            i = 0
            while (shift := (i * (i + 1) // 2) << b) < SIZE:
                result ^= value << shift
                i += 1
            value = result & clip
        bits = np.frombuffer(value.to_bytes(SIZE // 8, "little"), dtype=np.uint8)
        support = np.zeros(SIZE, np.uint8)
        last, rem = divmod(j - START, 64)
        assert rem == 0 and last < SIZE
        support[last::-1] = np.unpackbits(bits, bitorder="little", count=last + 1)
        rows.append(support)
    left, right = rows
    assert left.sum() == 1_048_713 and right.sum() == 1_047_521
    assert (left | right).sum() == 1_572_853
    return {
        "first": left,
        "second": right,
        "intersection": left & right,
        "union": left | right,
        "first only": left & (1 - right),
        "second only": right & (1 - left),
        "full group": np.ones(SIZE, np.uint8),
    }


def primes():
    odd = np.ones((LIMIT + 1) // 2, np.bool_)
    odd[0] = False
    for p in range(3, isqrt(LIMIT) + 1, 2):
        if odd[p // 2]:
            odd[p * p // 2 :: p] = False
    result = 2 * np.flatnonzero(odd).astype(np.uint64) + 1
    assert len(result) == 4_205_682
    return result


def exclude_odd(possible, base, p, first, even):
    """Toggle membership in the nested p, p², ... progressions for this prime."""
    power = p
    level = 1
    odd = None
    while True:
        modulus = power * p
        unit = pow(256, -1, modulus)
        index = -(pow(2, -Q, modulus) + base) * unit % modulus
        if index >= SIZE:
            break
        assert index % p == first
        assert (1 + (base + 256 * index) * pow(2, Q, modulus)) % modulus == 0
        if odd is None:
            odd = np.ones(len(possible[first::p]), np.bool_)
        odd[(index - first) // p :: power] ^= True
        level += 1
        power = modulus
    if odd is None:
        possible[first::p] = 0
    else:
        possible[first::p][odd] = 0
        if p > 65_536 and level % 2 == 0:
            # Here p² exceeds the interval, so only one position can lift.
            pos = first + p * int(np.flatnonzero(~odd).item())
            even.add((base, p, pos, level))


def odd_at_single_hit(base, p, pos, even):
    """When p exceeds the interval, test the only position directly by powering."""
    k = base + 256 * pos
    modulus = p * p
    level = 1
    while True:
        residue = (1 + k * pow(2, Q, modulus)) % modulus
        assert residue % (modulus // p) == 0
        if residue:
            break
        level += 1
        modulus *= p
    if level % 2 == 0:
        even.add((base, p, pos, level))
        return False
    return True


def sieve(sides, parity, moduli, even):
    """Solve each stride-256 index directly in its own signed progression."""
    inverse = np.array(
        [(-pow(p, -1, 256)) % 256 if p % 2 else 0 for p in range(256)], np.uint64
    )
    assert not Q % 8 and np.all(moduli & 1)
    exponent = Q // 8 + 1
    for start in range(0, len(moduli), 1 << 16):
        p = moduli[start : start + (1 << 16)]
        unit = (1 + p * inverse[p % 256]) >> 8
        assert np.all((256 * unit) % p == 1)
        # After dividing N by 2^(Q+8), j + base/256 + (1/256)^(Q/8+1) vanishes.
        if p[-1] < (1 << 32):
            residue = unit.copy()
            for bit in bin(exponent)[3:]:
                residue = (residue * residue) % p
                if bit == "1":
                    residue = (residue * unit) % p
        else:
            residue = np.array(
                [
                    pow(v, exponent, m)
                    for v, m in zip(unit.tolist(), p.tolist(), strict=True)
                ],
                np.uint64,
            )
        for side, possible, base in zip(sides, parity, BASES, strict=True):
            first = (p - (residue + base * unit) % p) % p
            small = int(np.searchsorted(p, SIZE))
            for pos, step in zip(
                first[:small].tolist(), p[:small].tolist(), strict=True
            ):
                side[pos::step] = 0
                exclude_odd(possible, base, step, pos, even)
            positions = first[small:]
            hits = positions < SIZE
            indices = positions[hits]
            side[indices] = 0
            pairs = zip(p[small:][hits].tolist(), indices.tolist(), strict=True)
            odd = np.fromiter(
                (odd_at_single_hit(base, m, pos, even) for m, pos in pairs),
                np.bool_,
                len(indices),
            )
            possible[indices[odd]] = 0


def report(sides, masks):
    minus, plus = sides
    print("Support, pairs, minus, plus, total, both survive, either survives")
    for name, mask in masks.items():
        a = int(np.count_nonzero(minus & mask))
        b = int(np.count_nonzero(plus & mask))
        both = int(np.count_nonzero(minus & plus & mask))
        print(name, int(mask.sum()), a, b, a + b, both, a + b - both)
    packed = np.packbits(np.column_stack(sides), bitorder="little")
    digest = sha256(packed).hexdigest()
    print("Group digest", digest)
    return digest


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    masks = supports()
    sides = np.ones((2, SIZE), np.uint8)
    parity = sides.copy()
    even = set()
    sieve(sides, parity, primes(), even)
    print("Odd-valuation screen through T")
    assert np.all(sides <= parity)
    checksum = report(parity, masks)
    assert (
        checksum == "d34fb9ea41733903190948d649e8300ab1d36a216e244c6ad8f066e30e00837b"
    )
    print("Ordinary screen through T")
    checksum = report(sides, masks)
    assert (
        checksum == "d535e373ffb5db3746431ca54b2c5a721322d8d582cc44c14ca9248597309871"
    )
    for file, digest in FILES.items():
        raw = Path(file).read_bytes()
        assert sha256(raw).hexdigest() == digest
        if file.endswith("u32le"):
            entries = np.frombuffer(raw, "<u4")[1::2].astype(np.uint64)
        else:
            entries = np.frombuffer(raw, "<u8") >> 26
        before = sides.sum()
        sieve(sides, parity, np.unique(entries[entries > LIMIT]), even)
        print("New ordinary exclusions", file, int(before - sides.sum()))
    print("Ordinary screen including archives")
    checksum = report(sides, masks)
    assert (
        checksum == "431f2a73c0072c2482649fb13a9d5c810a8459c3f459c1dbbb0ef112d254c4c3"
    )
    print("Odd-valuation screen including archives")
    assert np.all(sides <= parity)
    checksum = report(parity, masks)
    assert (
        checksum == "d64ec93fa483106be060a2d986a0cb868aa240758a0ffeaf397957b8307829e4"
    )
    print("Prime, valuation, multiplier, first, second, survives other primes")
    # Each large square hit also has a small divisor d to exponent one
    # for which d*N is a nonsquare modulo r.
    witnesses = {
        520_823_521: (21_059, 5),
        420_703_713: (401, 3),
        56_519_137: (13, 3),
    }
    assert len(even) == len(witnesses)
    for base, p, pos, level in sorted(even):
        k = base + 256 * pos
        assert (1 + k * pow(2, Q, p**level)) % (p**level) == 0
        assert (1 + k * pow(2, Q, p ** (level + 1))) % (p ** (level + 1))
        d, r = witnesses.pop(k)
        assert all(d % i for i in range(2, isqrt(d) + 1))
        assert (1 + k * pow(2, Q, d)) % d == 0
        assert (1 + k * pow(2, Q, d * d)) % (d * d)
        assert d * (1 + k * pow(2, Q, r)) % r not in {i * i % r for i in range(r)}
        assert not parity[BASES.index(base), pos]
        print(
            p,
            level,
            k,
            masks["first"][pos],
            masks["second"][pos],
            parity[BASES.index(base), pos],
        )
    print("CPU seconds", process_time() - start)
