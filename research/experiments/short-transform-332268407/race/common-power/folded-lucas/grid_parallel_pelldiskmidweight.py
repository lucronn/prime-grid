"""Evaluate the weighted Euler sections and count the first two probe inputs."""

from math import isqrt
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import ctx, nmod_poly

from grid_parallel_pelldiskendpoint import substitute
from grid_parallel_pelldisklog import series
from grid_parallel_pelldisklowlog import direct_masks, scalar_tower
from grid_parallel_pelldiskmid import WIDTH, M
from grid_parallel_pelldiskmidjump import power
from grid_parallel_pelldiskmidprobe import OFFSETS, STEP, queries
from grid_parallel_pelldiskmidseries import primary
from grid_parallel_pelldiskmidtheta import weights


def transpose(rows):
    """Replace w[t] by XOR_t w[t] [z^t] Delta(z)^s for both probes together."""
    length = len(rows)
    data = gmp.mpz.from_bytes(rows.tobytes(), "little")
    step = 1
    while 9 * step < length:
        # At this level keep the entries with index bit zero and update the
        # others with the odd-square shifts. The shift for the square 1 is zero.
        mask = ((gmp.mpz(1) << (8 * step)) - 1) << (8 * step)
        period = 2 * step
        while period < length:
            mask |= mask << (8 * period)
            period *= 2
        correction = gmp.mpz(0)
        for a in range(3, isqrt((length - 1) // step) + 1, 2):
            correction ^= data >> (8 * step * (a * a - 1))
        data ^= correction & mask
        step *= 2
    return np.frombuffer(data.to_bytes(length, "little"), np.uint8)


def sections(q, rows):
    """Yield one progression for each sign, even 3-valuation and residue 1 or 17."""
    for sign in (1, -1):
        base = 224 + sign
        d = 1
        while True:
            first_multiple = (-pow(2, -q, d) - base) * pow(256, -1, d) % d
            if first_multiple >= len(rows):
                break
            stride = 3 * d
            for residue in (1, 17):
                k = (d * residue - 1) * pow(2, -q, stride) % stride
                start = (k - base) * pow(256, -1, stride) % stride
                if start < len(rows):
                    yield d, residue, base + 256 * start, rows[start::stride]
            d *= 9


def shifts(residue, length):
    scale = 1
    while True:
        shift = scale if residue == 1 else 2 * (scale - 1) // 3
        if shift >= length:
            break
        yield shift
        scale *= 4


def square_correction(n, d):
    root = isqrt(n)
    if root * root != n:
        return 0
    factor = isqrt(d)
    odd_exponent = isqrt(factor) ** 2 != factor
    return int(gmp.kronecker(3, root // factor) < 0) ^ int(odd_exponent)


def check_transpose():
    rng = np.random.default_rng(3)
    for length in (17, 63, 64, 317, 2048):
        indices = range(1, isqrt(length - 1) + 1, 2)
        delta = series((a * a for a in indices), length)
        source = rng.integers(0, 4, length, dtype=np.uint8)
        moved = transpose(source)
        for _ in range(3):
            sample = rng.integers(0, 2, length, dtype=np.uint8)
            poly = nmod_poly(sample.tolist(), 2)
            image = substitute(poly, delta, length)
            actual = np.bitwise_xor.reduce(moved[sample == 1], initial=0)
            expected = 0
            for i in range(length):
                if image[i]:
                    expected ^= int(source[i])
            assert actual == expected
    print("Full transpose inner products", 15)


def reduced(q, width=4096, offset=25, step=16):
    rows = weights(width, offset, step, 3)
    indices = queries(width, 3, offset, step)[:2]
    stride = 1 << (q + 5)
    limit = 4 * width << (q - 3)
    masks = direct_masks(limit)
    expected = primary(q, width)
    start = process_time()
    _, tower = scalar_tower(1 << ((limit + 2) // 3 - 1).bit_length())
    checks = samples = answer = squares = 0
    controls = []
    for d, residue, k0, source in sections(q, rows):
        m0 = (1 + (k0 << q)) // d
        first, rem = divmod(m0 - residue, 24)
        assert not rem and 0 <= first < stride
        length = first + stride * (len(source) - 1) + 1
        unit = power(tower[0], m0, 3, length)
        terms = tuple(shifts(residue, length))
        compressed = transpose(source)
        computed = []
        physical = []
        for i, value in enumerate(compressed):
            index = first + stride * i
            bit = 0
            for shift in terms:
                if shift <= index:
                    bit ^= int(unit[index - shift])
                    samples += int(value != 0)
            if bit:
                answer ^= int(value)
            k = k0 + 768 * d * i
            n = 1 + (k << q)
            correction = square_correction(n, d)
            if correction:
                answer ^= int(source[i])
                squares += 1
            computed.append(bit)
            physical.append((masks[k << (q - 3)].bit_count() % 2) ^ correction)
            checks += 1
        controls.append((computed, physical))
    elapsed = process_time() - start
    for computed, physical in controls:
        size = len(physical)
        odd = range(1, isqrt(size - 1) + 1, 2)
        delta = series((i * i for i in odd), size)
        assert substitute(nmod_poly(computed, 2), delta, size) == nmod_poly(physical, 2)
    direct = 0
    for sign in (1, -1):
        for i, value in enumerate(rows):
            k = 224 + sign + 256 * i
            if masks[k << (q - 3)].bit_count() % 2:
                direct ^= int(value)
    assert direct == answer == int(expected[indices[0]]) + 2 * int(expected[indices[1]])
    print(
        q, checks, samples, squares, answer & 1, answer >> 1, round(1000 * elapsed, 3)
    )


def check_cut():
    """Test the shift cutoff and the only possible high-scale contribution."""
    checks = omitted = axes = 0
    for q in (10, 12, 14):
        maximum = min(63, (1 << (q - 4)) - 1)
        length = 1 + (maximum << q) // 24
        _, tower = scalar_tower(1 << (length - 1).bit_length())
        for k in range(1, maximum + 1, 2):
            n = 1 + (k << q)
            if n % 3 == 0:
                continue
            residue = n % 24
            index = (n - residue) // 24
            unit = power(tower[0], n, 3, index + 1)
            end = (q + k.bit_length() - 5 - 2 * (residue == 17)) // 4 + 1
            for r, shift in enumerate(shifts(residue, index + 1)):
                if r < end:
                    continue
                axis = residue == 17 and 2 * r == q - 4 and isqrt(k) ** 2 == k
                assert int(unit[index - shift]) == int(axis)
                axes += int(axis)
                omitted += 1
            checks += 1
    print("Cutoff labels, checked shifts and axis terms", checks, omitted, axes)


def finite_cut():
    # The largest target index is (2^q k - 16)/24, near 2^(q+24.42).
    k = 536_805_601
    cut = M // 2 + 12
    assert 24 * (1 << 23) < k - 1 < k < 24 * (1 << 25) - 1
    assert 2 * cut + 1 == M + 25
    print("Finite weight cut", cut)


def collect_shifts(q, d, residue, k0, moved):
    """Count distinct requested weight positions for a nontrivial power of nine."""
    assert 1 < d <= 9**7 and q >= 64 and q % 2 == 0
    low_end = q // 2 + (3 if residue == 1 else 2)
    count = low_end * np.count_nonzero(moved[1:])
    if moved[0]:
        scale = 24 if residue == 1 else 16
        first = low_end
        while first:
            bits = 2 * first - 2 - q
            if (scale * d << max(0, bits)) < (k0 << max(0, -bits)):
                break
            first -= 1
        count += first
    tail = np.zeros_like(moved)
    term = 1
    while True:
        if residue == 1:
            offset = 2 * term
        else:
            offset = (term - 1) // 3 + int(k0 < 256 * d)
        if offset >= len(moved):
            break
        tail[: len(tail) - offset] ^= moved[offset:]
        term *= 4
    return count, int(np.count_nonzero(tail))


def check_collected():
    q = 64
    rows = weights(1 << 17, 25, 16, 3)
    stride = 1 << (q + 5)
    checked = 0
    for d, residue, k0, source in sections(q, rows):
        if d == 1:
            continue
        moved = transpose(source)
        reads = {}
        first = ((1 + (k0 << q)) // d - residue) // 24
        for i, value in enumerate(moved.tolist()):
            index = first + i * stride
            for shift in shifts(residue, index + 1):
                pos = index - shift
                reads[pos] = reads.get(pos, 0) ^ value
        expected = sum(value != 0 for value in reads.values())
        assert sum(collect_shifts(q, d, residue, k0, moved)) == expected
        checked += 1
    print("Collected-shift checks at q=64", checked)


def prize():
    rows = weights(WIDTH, OFFSETS[0], STEP, 3)
    assert queries(WIDTH, 3, OFFSETS[0], STEP)[:2] == [134_201_400, 134_135_864]
    largest_shift = 0
    axis = samples = maximum = low = high = 0
    square_rows = np.zeros(4, dtype=np.int64)
    groups = {}
    for d, residue, k0, source in sections(M, rows):
        compressed = transpose(source)
        active = np.flatnonzero(compressed)
        count = groups.setdefault(d, np.zeros(6, dtype=np.int64))
        count += (
            1,
            len(source),
            np.count_nonzero(source),
            np.count_nonzero(compressed & 1),
            np.count_nonzero(compressed & 2),
            len(active),
        )
        if d != 1:
            ordinary, tail = collect_shifts(M, d, residue, k0, compressed)
            low += ordinary
            high += tail
            continue
        k = k0 + 768 * active
        if len(k):
            maximum = max(maximum, int(k[-1]))
        exponents = np.frexp(k.astype(np.float64))[1].astype(np.int64) - 1
        assert np.all((1 << exponents) <= k) and np.all(k < (2 << exponents))
        shifts_per_sample = (M + exponents - 4 - 2 * (residue == 17)) // 4 + 1
        samples += int(shifts_per_sample.sum())
        largest_shift = max(largest_shift, int(shifts_per_sample.max()))
        if residue == 17:
            for root in range(1, isqrt(k0 + 768 * (len(source) - 1)) + 1, 2):
                index, rem = divmod(root * root - k0, 768)
                if index >= 0 and rem == 0:
                    axis ^= int(source[index])
                    square_rows[source[index]] += 1
    for d, row in groups.items():
        print("Square part at three", d, *row)
    print("Totals", *sum(groups.values()))
    print("Largest multiplier and shift count", maximum, largest_shift)
    print("Coprime-section weight samples", samples)
    print("Other low and high requests, grand total", low, high, samples + low + high)
    print("Square multipliers by query mask", *square_rows)
    print("Square-multiplier correction", axis & 1, axis >> 1)
    assert maximum == 536_805_601
    assert axis == 1 and samples == 174_132_244_003_658


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    check_transpose()
    check_cut()
    check_collected()
    print("q, labels, weight reads, corrections, two bits, CPU ms")
    for q in range(3, 8):
        reduced(q)
    finite_cut()
    prize()
