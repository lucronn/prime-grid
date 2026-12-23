"""Finite all-on checks for the uniform tag recurrence and edge-rank criterion."""

from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_cartier import monomials
from proth_diffusion_ghost import binary_ah, factor, units
from proth_diffusion_pair_check import LABELS, components, interior


def pair_vector(m):
    values = [sum(components(m, u)) % 2 for u in LABELS]
    return values + [sum(values) % 2]


def periodicity_checks():
    for residue in (1, 5, 9):
        low = 4320 + residue
        high = 5280 + residue
        assert interior(low) == interior(low + 120)
        assert interior(high) == interior(high + 120)
        direct = (pair_vector(low), pair_vector(high))
        for n in (12, 16, 20, 24, 28):
            start = 1 << n
            a = start + 256
            b = 5 * start // 4 + 256
            pair = a + (residue - a) % 120, b + (residue - b) % 120
            assert tuple(pair_vector(m) for m in pair) == direct
        print("Residue, lower and upper vectors", residue, *direct)


def edge_data(size):
    """G_i(T), L_i(T) packed one bit per tag degree, and the first factor."""
    bits = (8 * size + 1).bit_length()
    _, limit = units(bits)
    ah = list(monomials(binary_ah(8 * size + 1)))
    psi = factor(1, 8 * size + 1, limit, ah)
    g = [1] + [0] * size
    for d in range(3, size + 1, 2):
        step = d * 8 ** (d.bit_count() - 2)
        if step > size:
            continue
        weight = limit(d) * pow(d, -1, 1 << bits)
        atom = factor(1, size // step + 1, lambda _: weight, ah)
        powers = list(monomials(atom ^ 1))
        for j in range(size - step, -1, -1):
            if not g[j]:
                continue
            for power in powers:
                index = j + step * power
                if index > size:
                    break
                g[index] ^= g[j] << power
    shifted = [0] * (size + 1)
    step = 1
    while step <= size:
        for i in range(step, size + 1):
            shifted[i] ^= g[i - step]
        step *= 4
    return psi, shifted, g


def add_pivot(basis, value):
    while value:
        pos = value.bit_length() - 1
        if pos not in basis:
            basis[pos] = value
            return True
        value ^= basis[pos]
    return False


def row_and_rank(data, labels, stride):
    """Group equal first-factor indices before deleting tags below N/16."""
    psi, shifted, g = data
    n = max(labels) * stride
    cutoff = n // 2
    offsets = [n - u * stride for u in labels]
    output = 0
    basis = {}
    for i in range(n + 1):
        for tag, coefficients in ((0, shifted), (2, g)):
            degree = 8 * (n - i) - tag
            if degree < 0:
                continue
            value = 0
            for gap in offsets:
                if i >= gap:
                    value ^= coefficients[i - gap]
            if (psi >> degree) & 1:
                output ^= value << degree
            shift = degree - cutoff
            column = value << shift if shift >= 0 else value >> (-shift)
            if i >= 33 and 16 * i < 15 * n:
                assert column
            if column:
                assert add_pivot(basis, column)
    return output, len(basis)


def direct_rows(m):
    """Independent direct bivariate multiplication in the original x units."""
    size = (29 << (m - 3)) + 1
    _, limit = units(size.bit_length())
    ah = list(monomials(binary_ah(size)))
    table = [0] * size
    step = 2
    while step < size:
        table[step] = 1
        step *= 4
    for d in range(1, size, 2):
        scale = 8 ** (d.bit_count() - 1)
        if d * scale >= size:
            continue
        atom = factor(d, (size - 1) // scale + 1, limit, ah)
        updated = table.copy()
        for degree in monomials(atom ^ 1):
            for j in range(size - degree * scale):
                updated[j + degree * scale] ^= table[j] << (degree // d)
        table = updated
    return [table[u << (m - 3)] for u in LABELS]


def support_positions(bits):
    packed = bits.to_bytes((bits.bit_length() + 7) // 8, "little")
    return [8 * j + i for j, byte in enumerate(packed) for i in monomials(byte)]


def signatures(rows):
    """Matrix rows are (m, low tag word) and columns are positive high words."""
    prefixes = set()
    for high in range(1, 2049):
        prefixes.add(tuple((row >> (16 * high)) & 65535 for row in rows))
    suffixes = set()
    for row in rows:
        positions = support_positions(row)
        for length in range(4, 15):
            stride = 1 << length
            vectors = [0] * stride
            for k in positions:
                if k >= stride:
                    vectors[k % stride] |= 1 << (k // stride - 1)
            suffixes.update(vectors)
    basis = {}
    for value in suffixes:
        add_pivot(basis, value)
    return len(prefixes), len(suffixes), len(basis)


def partition_check(m, row):
    def squarefree(n):
        return all(n % (i * i) for i in range(3, isqrt(n) + 1, 2))

    size = 29 << (m - 3)
    entries = []
    for t in range(size // 128 + 1, (size - 1) // 96 + 1):
        q = size - 3 - 24 * t
        if t % 8 == 5 and squarefree(t) and squarefree(q):
            tag = 1 + t + q
            assert tag > 21 << (m - 3)
            entries.append((t, q, tag, (row >> tag) & 1))
    cancelled = [data[:3] for data in entries if data[3] == 0]
    assert len(entries) == (3 if m == 11 else 8)
    assert cancelled == ([(77, 5573, 5651)] if m == 11 else
                         [(269, 23237, 23507), (277, 23045, 23323)])
    print("Exponent, partition channels, cancellations", m, len(entries), cancelled)


def finite_checks():
    data = edge_data(29 << 7)
    outputs = []
    for m in (7, 9, 11, 13):
        values, ranks = zip(*(row_and_rank(data, labels, 1 << (m - 6))
                              for labels in [(u,) for u in LABELS] + [LABELS]))
        assert values[0] ^ values[1] ^ values[2] == values[3]
        if m <= 9:
            assert direct_rows(m) == list(values[:3])
        else:
            partition_check(m, values[3])
        outputs.append(values)
        print("Exponent, surviving independent column counts", m, *ranks)
    counts = [signatures(rows) for rows in zip(*outputs)]
    assert counts == [(318, 972, 127), (1334, 3483, 295),
                      (1836, 5161, 359), (1840, 5158, 359)]
    print("MSB signatures, LSB signatures, matrix ranks", counts)
    print("Final XOR at m=13, support size and largest tag",
          outputs[-1][-1].bit_count(), outputs[-1][-1].bit_length() - 1)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    periodicity_checks()
    finite_checks()
    print("CPU seconds", round(process_time() - start, 4))
