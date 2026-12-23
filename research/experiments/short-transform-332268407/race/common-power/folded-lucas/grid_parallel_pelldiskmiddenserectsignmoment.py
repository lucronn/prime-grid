"""Shared prime counts from one run-polynomial derivative per residue class."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import comb, prod
from pathlib import Path

import numpy as np
from flint import fmpz

from grid_parallel_pelldiskmiddenserectsign import ROWS, SHIFT, D, M


def valuation(x):
    if x <= 0:
        raise ValueError("Positive input required")
    return (x & -x).bit_length() - 1


def decode(read, scale, bits):
    """Use only aggregate run counts, with no access to constituent labels."""
    f0 = read(1)
    d = valuation(read(3))
    modulus = 1 << bits
    v = valuation(f0)
    t = valuation(scale)
    assert t >= bits + d.bit_length() and 0 < d
    if v < t:
        return 0, 0, 0
    pad = d.bit_length() - 1
    drop = v - t + pad
    precision = bits + drop
    mask = (1 << precision) - 1
    weight = 1
    accumulator = 0
    max_bits = 0
    samples = 0
    for j in range(1, d + 1):
        weight = weight * (d + 1 - j) // j
        offset = pad - valuation(j)
        width = precision - offset - valuation(weight)
        if width <= 0:
            continue
        sample = read(j + 1) % (1 << width)
        samples += 1
        max_bits = max(max_bits, width)
        reciprocal = pow(j >> valuation(j), -1, 1 << width)
        term = (sample * weight * reciprocal) << offset
        accumulator = (accumulator + (term if j % 2 else -term)) & mask
    assert accumulator % (1 << drop) == 0
    unit = (scale >> t) * pow(f0 >> v, -1, modulus)
    return (accumulator >> drop) * unit % modulus, samples, max_bits


def from_gaps(read, scale, bits):
    """Independent rational evaluation of the short-gap formula."""
    degree = valuation(read(3))
    f0 = read(1)
    derivative = f0 - read(0)
    tail = 0
    reciprocal = Fraction()
    for gap in range(degree, 0, -1):
        coefficient = (-1) ** (gap - 1) * comb(degree, gap)
        tail += coefficient
        reciprocal += Fraction(coefficient, gap)
        multiplicity = read(gap - 1) - 2 * read(gap) + read(gap + 1)
        derivative += multiplicity * (tail - (gap - 1) * reciprocal)
    ratio = Fraction(derivative * scale, f0)
    modulus = 1 << bits
    return ratio.numerator * pow(ratio.denominator, -1, modulus) % modulus


def controls():
    low = (17, 29, 37, 41, 97, 257)
    assert all(fmpz(q).is_prime() and q % 4 == 1 for q in low)
    batches = success = folds = maxbits = 0
    for k, pair in [(32, (1, 5)), (33, (3, 9)), (40, (9, 13)), (56, (9, 15))]:
        values = []
        for a in pair:
            x = a**4 << k
            n = x * x - x + 1
            assert fmpz(n).is_prime()
            values.append(n)
        for bits in (4, 5, 6, 7):
            for m in range(4):
                active = [p for i, p in enumerate(values) if m >> i & 1]
                if any(
                    (a**4 - pair[0] ** 4) % (1 << bits)
                    for i, a in enumerate(pair)
                    if m >> i & 1
                ):
                    continue
                for r in range(2, 7):
                    for other in combinations(low, r):
                        base = active + list(other)
                        # Include overlapping composite controls and repeated constituents.
                        multiple = other[0] * other[-1] ** 2

                        def runs(j, base=base, multiple=multiple):
                            return multiple * prod(p - j for p in base)

                        cnt, reads, width = decode(runs, pair[0] ** 4 << k, bits)
                        assert (
                            cnt
                            == len(active)
                            == from_gaps(runs, pair[0] ** 4 << k, bits)
                        )
                        batches += 1
                        success += cnt
                        folds += reads
                        maxbits = max(maxbits, width)
    assert (batches, success, folds, maxbits) == (2394, 1767, 6603, 88)
    print(
        "Reduced batches, prime occurrences, summands, max bits",
        batches,
        success,
        folds,
        maxbits,
    )


def groups():
    raw = Path("grid_parallel_pelldiskmiddenserectsignpriority.bits").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "82ff8e4bdd7670b6b91be02936b8f633265b9e0496edb508070c02ca3d9f8225"
    )
    mask = np.unpackbits(np.frombuffer(raw, np.uint8), bitorder="little").reshape(
        len(ROWS), 6000
    )
    degree_bound = 337906080 // 42
    cap = (2**42 - 1) // degree_bound
    rows = np.array(ROWS, dtype=np.int32)
    inputs = np.arange(6000, 12000, dtype=np.int32)
    parts = []
    coarse = 0
    assert SHIFT * D - 112635356 >= 16
    for h in range(14):
        eligible = (inputs & -inputs) == 1 << h
        total = int(mask[:, eligible].sum())
        if not total:
            continue
        coarse += (total + cap - 1) // cap
        for r in range(7):
            bits = 10 + r
            period = 1 << (2 + r)
            values = rows[:, None] * ((inputs[eligible] >> h) % period)
            values = values[mask[:, eligible].view(bool)] % period
            tags = np.minimum(values, period - values) // 2
            counts = np.bincount(tags)
            if max(counts) < min(cap, 1 << bits):
                assert min(counts) > 1 and bits <= 16
                assert M == 2**8 * 3**8
                assert all(
                    pow(t, M, 1 << bits) == pow(period - t, M, 1 << bits)
                    for t in range(1, period, 2)
                )
                print(h, total, bits, len(counts), max(counts))
                parts += list(counts)
                break
    assert (
        sum(parts) == 4474138
        and len(parts) == 253
        and max(parts) == 35197
        and coarse == 20
    )
    assert len(parts) + degree_bound * sum(parts) == 35996149330969
    r = 2**35 - 1
    assert sum(min(r, 2 ** (42 - e) - 1) for e in range(1, 42)) == 8 * r - 35
    print(
        "Labels, refined groups, largest, max queries, coarse groups",
        sum(parts),
        len(parts),
        max(parts),
        degree_bound * sum(parts) + len(parts),
        coarse,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for verification")
    controls()
    groups()
