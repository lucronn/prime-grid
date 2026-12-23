"""Evaluate the first paired probes using four binary forms chosen modulo 3 and 5."""

from math import isqrt
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import ctx

from grid_parallel_pelldisklowlog import direct_masks
from grid_parallel_pelldiskmid import WIDTH, M
from grid_parallel_pelldiskmidprobe import OFFSETS, STEP, queries
from grid_parallel_pelldiskmidseries import primary, triangular

# Row index is 2*[nonresidue mod 3] + [nonresidue mod 5].
FORMS = ((1, 240), (1, 24), (1, 40), (5, 12))
RESIDUES = (1, 49, 97, 73, 41, 89, 17, 113)
GROUP = WIDTH // 64
BASELINE = (1, 8)
Q = 17


def lanes(numbers, q=0):
    """Remove all powers of 3 and 5 and select one of the four forms."""
    result = np.zeros(len(numbers), np.uint8)
    discarded = np.zeros(len(numbers), dtype=bool)
    square = np.ones(len(numbers), np.int64)
    for p, modulus in ((3, 3**19), (5, 5**13)):
        if q:
            reduced = (1 + numbers * pow(2, q, modulus)) % modulus
            assert reduced.all()
        else:
            reduced = numbers.copy()
        odd = np.zeros(len(numbers), dtype=bool)
        active = np.flatnonzero(reduced % p == 0)
        while len(active):
            reduced[active] //= p
            square[active] *= p
            odd[active] ^= True
            active = active[reduced[active] % p == 0]
        discarded |= odd
        if p == 3:
            result += 2 * (reduced % 3 == 2).astype(np.uint8)
        else:
            result += np.isin(reduced % 5, (2, 3))
    result[discarded] = 4
    square[discarded] = 0
    return result, square


def sections(q, sign, code, square):
    """Emit equal-stride products in a disjoint partition of the retained labels."""
    residue = 224 + sign
    covered = np.zeros(len(code), dtype=bool)
    for factor in np.unique(square).tolist():
        if not factor:
            continue
        stride = 15 * factor
        for lane, r in enumerate(RESIDUES):
            k0 = (factor * r - 1) * pow(2, -q, stride) % stride
            first = (k0 - residue) * pow(256, -1, stride) % stride
            if first >= len(code):
                continue
            sl = slice(first, len(code), stride)
            assert (code[sl] == lane // 2).all()
            assert (square[sl] == factor).all() and not covered[sl].any()
            covered[sl] = True
            yield r, factor, sl
    assert np.array_equal(covered, code != 4)


def square_adjustment(root):
    """Difference on an odd square between the -8 and -15 discriminants."""
    correction = 0
    while root % 3 == 0:
        root //= 3
        correction ^= 1
    while root % 5 == 0:
        root //= 5
    return correction ^ int(gmp.kronecker(120, root) < 0)


def unary(modulus, residue, length):
    """Positive x in S_(modulus,residue), returning the renumbered exponents."""
    maximum = isqrt(modulus * (length - 1) + residue)
    return [
        (x * x - residue) // modulus
        for x in range(1, maximum + 1)
        if x * x % modulus == residue
    ]


def products(length):
    """Expand all eight products through the same reduced precision."""
    terms = {
        1: ((120, 1), (1, 0), 2),
        49: ((120, 49), (1, 0), 2),
        97: ((120, 1), (5, 4), 1),
        73: ((120, 49), (5, 1), 1),
        41: ((120, 1), (3, 1), 1),
        89: ((120, 49), (3, 1), 1),
        17: ((24, 1), (10, 1), 1),
        113: ((24, 1), (10, 9), 1),
    }
    out = {}
    for residue, (left, right, dilation) in terms.items():
        flags = bytearray(length)
        xs = unary(*left, length)
        for y in unary(*right, length):
            for x in xs:
                index = x + dilation * y
                if index >= length:
                    break
                flags[index] ^= 1
        out[residue] = flags
    return out


def reduced():
    length = 4096
    maximum = 120 * length
    data = products(length)
    reference = direct_masks(maximum // 8)
    cases = np.zeros(5, np.int64)
    squares = stripped = marks = 0
    inputs = np.arange(1, maximum, 8)
    codes, _ = lanes(inputs)
    for i, code in enumerate(codes):
        n = 1 + 8 * i
        m = n
        for p in (3, 5):
            while m % (p * p) == 0:
                m //= p * p
        assert (m % 3 == 0 or m % 5 == 0) == (code == 4)
        cases[code] += 1
        bit = 0
        if code != 4:
            stripped += m != n
            bit = data[m % 120][m // 120]
            if isqrt(n) ** 2 == n:
                squares += 1
                bit ^= square_adjustment(isqrt(n))
        assert bit == reference[i].bit_count() % 2, (n, m, bit)
        marks += bit
    print("Reduced counts, stripped, squares, marks", *cases, stripped, squares, marks)


def multiply_triangular(bits, stride, length):
    """Multiply packed bits by psi(z**stride) modulo z**length."""
    result = gmp.mpz(0)
    for index in triangular((length + stride - 1) // stride):
        result ^= bits << (int(index) * stride)
    return gmp.f_mod_2exp(result, length)


def weights(width, offset, step, level):
    """Return the first two rows as two-bit values in increasing label order."""
    length = width >> (level + 3)
    first = gmp.mpz(1)
    for b in range(offset.bit_length()):
        if (offset >> b) & 1:
            first = multiply_triangular(first, 1 << b, length)
    second = multiply_triangular(first, step, length) << (step // 8)
    skip = offset // 8
    result = np.zeros(length, np.uint8)
    for bit, row in enumerate((first, second)):
        raw = gmp.f_mod_2exp(row << skip, length).to_bytes(length // 8, "little")
        flags = np.unpackbits(np.frombuffer(raw, np.uint8), bitorder="little")
        result += flags[::-1] << bit
    return result


def check_weights():
    width = 4096
    level = 3
    offset = 25
    step = 16
    first, second = queries(width, level, offset, step)[:2]
    assert first % 64 == 56
    rows = weights(width, offset, step, level)
    sources = products((4 * width << 7) // 120 + 1)
    for q in range(3, 8):
        answer = 0
        for sign in (-1, 1):
            k = 256 * np.arange(len(rows)) + (224 + sign)
            code, square = lanes(k, q)
            for r, factor, sl in sections(q, sign, code, square):
                initial = 1 + (int(k[sl.start]) << q)
                start, rem = divmod(initial - factor * r, 120 * factor)
                assert not rem and 0 <= start < 1 << (q + 5)
                for i, row in enumerate(rows[sl].tolist()):
                    index = start + (i << (q + 5))
                    n = factor * (120 * index + r)
                    bit = sources[r][index]
                    if isqrt(n) ** 2 == n:
                        bit ^= square_adjustment(isqrt(n))
                    if bit:
                        answer ^= row
        v = primary(q, width)
        assert answer == int(v[first]) + 2 * int(v[second])
    print("Direct reduced coefficient checks", 10)


def root_table():
    """The positive odd x < 2^(q+6) give each residue 1 mod 8 once."""
    size = 1 << (Q + 5)
    table = np.zeros(size, np.uint32)
    for base in range(0, size, 1 << 17):
        roots = np.arange(2 * base + 1, 2 * (base + (1 << 17)), 2, dtype=np.int64)
        table[((roots * roots - 1) >> 3) % size] = roots
    assert table.all()
    return table


def contributions(table, sign, form):
    """Join y to its only possible positive x at full width and q=17."""
    c, d = form
    residue = 224 + sign
    maximum = (1 << (Q + 29)) - 1
    modulus = 1 << (Q + 8)
    target = 1 + (residue << Q)
    inverse = pow(c, -1, modulus)
    limit = isqrt(maximum // d)
    step = 2 if c == 5 else 1
    marks = np.zeros(GROUP, np.uint8)
    count = 0
    for base in range(1, limit + 1, 1 << 17):
        y = np.arange(base, min(base + (1 << 17), limit + 1), step, dtype=np.int64)
        count += len(y)
        term = d * y * y
        remaining = ((target - term) % modulus) * inverse % modulus
        assert (remaining % 8 == 1).all()
        x = table[remaining >> 3].astype(np.int64)
        values = c * x * x + term
        assert (values % modulus == target).all()
        offsets = values[values <= maximum] >> (Q + 8)
        np.bitwise_xor.at(marks, offsets, 1)
    return marks, count


def prize(rows):
    """Compute the exact probe support, using only small modular residues."""
    counts = np.zeros((5, 3), np.int64)
    used = np.zeros((2, 3), np.int64)
    factors = set()
    for sign in (-1, 1):
        k = 256 * np.arange(len(rows)) + (224 + sign)
        code, square = lanes(k, M)
        for i, selector in enumerate((rows & 1, rows & 2, rows)):
            counts[:, i] += np.bincount(code[selector != 0], minlength=5)
        for r, factor, sl in sections(M, sign, code, square):
            selected = rows[sl]
            for i, selector in enumerate((selected & 1, selected & 2, selected)):
                if selector.any():
                    factors.add(factor)
                    used[0, i] += 1
                    if factor == 1:
                        used[1, i] += np.count_nonzero(selector)
    print("Prize supports by form, first, second, union")
    print(counts)
    print("Sections, terms at g=1")
    print(used)
    print("Distinct g", sorted(isqrt(f) for f in factors))
    assert tuple(used[0]) == (243, 243, 257)
    assert tuple(used[1]) == (1118989, 1118320, 1678306)
    assert tuple(counts[:4].sum(axis=0)) == (1311791, 1310012, 1966594)
    for factor in factors:
        assert pow(16, factor, 15 * factor) == 1


def product_splits():
    """Check the supported residue pairs for each largest source coefficient."""
    for k, r, left, right, spacing in (
        (536805601, 17, (24, 1), (10, 1), 4),
        (536543457, 73, (120, 49), (5, 1), 8),
    ):
        assert (1 + k * pow(2, M, 120)) % 120 == r
        assert k > 120 * (1 << 22)
        assert (left[0] + right[0]) * (1 << 16) < 4 * (1 << 22)
        for d in range(3, 11):
            stride = 1 << d
            target = (1 + k * pow(2, M, 120 * stride)) % (120 * stride) // 120
            supported = []
            for modulus, residue in (left, right):
                roots = range(1, modulus * stride // 2 + 1, 2)
                supported.append(
                    {
                        (x * x - residue) // modulus % stride
                        for x in roots
                        if x * x % modulus == residue
                    }
                )
            assert supported[1] == set(range(0, stride, spacing))
            assert all((target - y) % stride in supported[0] for y in supported[1])
    print("Both largest product residue splits, depths 3 through 10")


def full_width():
    indices = queries(WIDTH, 3, OFFSETS[0], STEP)
    assert indices[:2] == [134201400, 134135864]
    rows = weights(WIDTH, OFFSETS[0], STEP, 3)
    assert len(rows) == GROUP
    assert (int((rows & 1).sum()), int(np.count_nonzero(rows))) == (1048713, 1572853)
    prize(rows)
    table = root_table()
    answer = 0
    total = 0
    for sign in (-1, 1):
        residue = 224 + sign
        numbers = 1 + ((256 * np.arange(GROUP, dtype=np.int64) + residue) << Q)
        code, _ = lanes(numbers)
        start = process_time()
        bits = np.zeros(GROUP, np.uint8)
        visits = 0
        for lane, form in enumerate(FORMS):
            marks, count = contributions(table, sign, form)
            visits += count
            active = code == lane
            bits[active] = marks[active]
        root = int(table[(residue << Q) >> 3])
        square = (root * root) >> (Q + 8)
        assert numbers[square] == root * root
        bits[square] ^= square_adjustment(root)
        elapsed = process_time() - start
        start = process_time()
        reference, direct = contributions(table, sign, BASELINE)
        direct_elapsed = process_time() - start
        assert np.array_equal(bits, reference)
        answer ^= int(np.bitwise_xor.reduce(rows[bits != 0]))
        total += int(bits.sum())
        print(
            "Sign, theta and direct visits, CPU seconds",
            sign,
            visits,
            direct,
            elapsed,
            direct_elapsed,
        )
    print(
        "Group labels checked, ordinary marks, first two bits",
        GROUP * 2,
        total,
        answer & 1,
        answer >> 1,
    )
    assert total == 345075 and answer == 1


if __name__ == "__main__":
    ctx.threads = 1
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    reduced()
    check_weights()
    product_splits()
    full_width()
    print("CPU seconds", process_time() - start)
