"""Check folded arithmetic masks and aligned dyadic projections of Delta^9."""

from math import isqrt
from time import process_time

import gmpy2 as gmp
import numpy as np

from grid_parallel_pelldiskmidnine import SIZE, Q, compressed_bit, label, odd_pairs


def offset(j):
    return 5 * j * (1 + 5 * j) // 2


def sections(q, low_bits, size):
    """Compare repeated digit-three and zero sections on the actual initial tower."""
    t = 1 << (q // 2)
    m, rem = divmod(q // 2 - 1 - low_bits, 4)
    n = (q // 2 - 3) // 4
    assert rem == 0 and n >= 1 and low_bits % 4 == 2
    step = 1 << low_bits
    v = (step - 4) // 5
    h = (t - 8) // 40
    length = h * (t + 4) + 1
    norms = [1 + ((8 * i + 7) << q) for i in range(length)]
    table, _, _ = odd_pairs(q, norms)
    assert norms[-1] == label(t, 0)
    expected = 0
    branches = []
    for j in range(size):
        ell = 1 + 10 * j
        addr = v + offset(j)
        assert addr < step
        marked = compressed_bit(label(t, j))
        expected |= marked << j
        branch = table[addr::step]
        digits = branch
        for _ in range(m):
            digits = digits[3::16]
        assert int(digits[2 * (h - j)]) == marked
        spread = np.zeros(5 * len(branch), np.uint8)
        spread[1::5] = branch
        cylinder = spread[:: 16**m]
        assert np.array_equal(cylinder[1::5], digits)
        branches.append((ell, cylinder))
    stop = 2 * 16**n
    for mask in range(1 << size):
        total = np.zeros(stop + 1, np.uint8)
        for i, (ell, branch) in enumerate(branches):
            if (mask >> i) & 1:
                dest = total[ell:]
                used = min(len(dest), len(branch))
                dest[:used] ^= branch[:used]
        assert total[::stop][1] == (expected & mask).bit_count() % 2
    print(
        "q, low bits, initial terms, masks, direct bit pattern",
        q,
        low_bits,
        length,
        1 << size,
        hex(expected),
    )


def folded(t, j):
    return j * (2 * t - 5 - 25 * j) // 2


def progressions():
    blocks = points = 0
    for q in (14, 22, 30, 38, 46):
        t = 1 << (q // 2)
        bits = min(12, q // 2 - 5)
        width = 1 << bits
        for a in range(1, bits + 1):
            stride = 1 << a
            count = width // stride
            for b in range(stride):
                first = label(t, b)
                hits = bytearray(count)
                for j in range(b, width, stride):
                    n = label(t, j)
                    diff, rem = divmod(first - n, 1 << (q + a + 2))
                    assert rem == 0
                    i = (j - b) // stride
                    assert diff == i * (2 * t - 5 - 50 * b - 25 * stride * i)
                    assert label(t, 0) - n == (folded(t, j) << (q + 3))
                    hits[diff % count] += 1
                assert all(hits)
                blocks += 1
                points += count
    print("Dyadic progressions and positions", blocks, points)


def marks(limit):
    """Coefficients at 1+8i from positive odd x and y, stored at index i."""
    series = gmp.mpz(0)
    for x in range(1, isqrt(1 + 8 * limit) + 1, 2):
        series = series.bit_set((x * x - 1) // 8)
    result = gmp.mpz(0)
    for y in range(1, isqrt(limit) + 1, 2):
        result ^= series << (y * y)
    result &= (gmp.mpz(1) << (limit + 1)) - 1
    data = np.frombuffer(result.to_bytes((limit + 8) // 8, "little"), np.uint8)
    return np.unpackbits(data, bitorder="little", count=limit + 1)


def shifted(values, labels):
    top = len(values) - 1
    result = np.zeros_like(values)
    for n in labels:
        end = (n - 1) // 8
        result[top - end :] ^= values[: end + 1]
    return result


def row(values, labels, tau, modulus):
    """The support after aligning projections at each label, before truncation ends."""
    top = len(values) - 1
    step = modulus // 8
    support = set()
    for n in labels:
        end = (n - 1) // 8
        start = ((tau * n - 1) // 8) % step
        positions = np.flatnonzero(values[start : end + 1 : step])
        support.symmetric_difference_update(
            (top - end + start + step * positions).tolist()
        )
    return support


def aligned(values, labels, period):
    """Measure finite rank while every aligned row has a distinct residue support."""
    combined = shifted(values, labels)
    top_norm = 8 * (len(values) - 1) + 1
    ranks = []
    for modulus in (
        period // 8,
        period,
        8 * period,
        16 * period,
        32 * period,
        64 * period,
    ):
        stride = modulus // 8
        padded = np.pad(combined, (0, -len(values) % stride))
        matrix = padded.reshape(-1, stride)
        rank = int(matrix.any(axis=0).sum())
        ranks.append(rank)
        for tau in (1, 9, 17, 25, 33, modulus - 7):
            first = (top_norm + (tau - 1) * labels[0] - 1) // 8 % stride
            positions = first + stride * np.flatnonzero(combined[first::stride])
            direct = row(values, labels, tau, modulus)
            assert direct == set(positions.tolist())
            children = row(values, labels, tau, 2 * modulus) ^ row(
                values, labels, tau + modulus, 2 * modulus
            )
            assert direct == children
    assert ranks == sorted(ranks)
    return int(combined[-1]), ranks


def reduced():
    q = 14
    t = 1 << (q // 2)
    period = t * t
    labels = [label(t, j) for j in range(4)]
    values = marks((labels[0] - 1) // 8)
    direct = [compressed_bit(n) for n in labels]
    assert direct == [0, 0, 0, 1] == [values[(n - 1) // 8] for n in labels]
    print("q=14 direct marks", direct)
    for positions in (labels[::2], labels[1::2], labels):
        folded_mask = set()
        for n in positions:
            folded_mask ^= {(labels[0] - n) % (16 * period)}
        answer, ranks = aligned(values, positions, period)
        assert folded_mask == (set() if len(positions) == 4 else {0, 8 * period})
        assert ranks == [
            256,
            2048,
            16384,
            32768,
            65536,
            131072 - int(positions == labels[1::2]),
        ]
        assert answer == sum(compressed_bit(n) for n in positions) % 2
        print("Folded shifts, exact answer, ranks", sorted(folded_mask), answer, ranks)
    witnesses = [17 * u * u for u in range(1, period // 10, 2) if u % 17]
    assert len(witnesses) == len({n % period for n in witnesses})
    assert all(values[(n - 1) // 8] for n in witnesses)
    print("Distinct 17u² witnesses", len(witnesses))


def prize():
    assert Q == 166_096_406 and SIZE == 1 << 27
    n, rem = divmod(Q // 2 - 3, 4)
    assert rem == 0 and n == 20_762_050
    m, rem = divmod(Q // 2 - 1 - 58, 4)
    assert rem == 0 and m == 20_762_036
    assert (4 * m, 4 * n + 1) == (83_048_144, 83_048_201)
    v = ((1 << 58) - 4) // 5
    high = v + offset(SIZE - 1)
    assert 5 * v + 4 == 1 << 58 and high < 1 << 58
    assert offset(SIZE - 1) >= 1 << 57
    assert 1 + 10 * (SIZE - 1) < 1 << 31
    print("First and last bottom address", v, high)
    # Solve 5(i+j) = -1 modulo each of the three residual powers.
    for bits, expected in ((27, SIZE // 2), (28, 26_843_546), (29, 0)):
        step = 1 << bits
        s = -pow(5, -1, step) % step
        pairs = 0
        for total in range(s, 2 * SIZE - 1, step):
            assert total % 2
            low = max(0, total - SIZE + 1)
            pairs += (total + 1) // 2 - low
        assert expected == pairs
        print(
            "Fold exponent, first reflection sum, colliding pairs, XOR support",
            Q + 2 + bits,
            s,
            pairs,
            SIZE - 2 * pairs,
        )
    # Check the endpoint and the constants in the finite prefix bound.
    ell = 10 * (SIZE - 1) + 1
    assert 64 * 4 * ell < 1 << 64 and Q // 2 >= 64
    assert 5 * 17 * 64 < 63 * 100
    assert 5 * (17 + 32) * 64 < 63 * 256
    assert (16 * 32 - 340) * 128 > 2 * 340 * 32 and Q >= 7
    assert Q - 5 == 166_096_401
    print("Binary rank at every depth from Q exceeds 2^", Q - 5)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    prize()
    progressions()
    reduced()
    sections(22, 6, 2)
    sections(22, 10, 8)
    print("CPU seconds", process_time() - start)
