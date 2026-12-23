"""Triangular offsets on the second dyadic lift of the prime-marker row."""

from collections import Counter
from math import isqrt, log

import numpy as np

from prime_norm_residual import rows
from prime_norm_tree import operands
from prime_row_origin import H, K_LOG


def representation_check():
    # All possible odd absolute centered frequencies on the panel.
    odd = np.arange(1, 512, 2)
    norm = 4 * odd[:, None]**2 + 3 * odd**2
    counts = np.bincount(norm.ravel()).astype(np.int32)
    divisors = np.zeros(len(counts), dtype=np.int32)
    for d in range(1, isqrt(len(counts) - 1) + 1):
        divisors[d * d::d] += 2
        divisors[d * d] -= 1
    assert np.all(4 * counts <= 6 * divisors)
    four = np.zeros_like(divisors)
    maximum = len(counts) - 1
    for d in range(1, isqrt(maximum) + 1):
        four[d * d::d] += 2 * divisors[d] * divisors[d:maximum // d + 1]
        four[d * d] -= divisors[d]**2
    assert np.all(divisors**2 <= four)
    for j in range(maximum.bit_length()):
        limit = 1 << j
        assert four[:limit + 1].sum() <= limit * (1 + log(limit))**3
    print("squared divisor checks", maximum, "cumulative", maximum.bit_length())
    print("signed representations", int(4 * counts.sum()), "norms", np.count_nonzero(counts))
    return divisors


def coordinates(u, address):
    n = np.arange(u)
    x = 1 + 4 * n
    x += 4 * u * (x % 3 == 0)
    e = (x**2 - 1) // 24
    all_y = 3 + 16 * n
    f = (all_y**2 - 9) // 32
    inverse = np.empty(u, dtype=np.int64)
    inverse[f % u] = n
    y = all_y[inverse[(address - e) % u]]
    turn, low = np.divmod(e + (y**2 - 9) // 32 - address, u)
    assert not low.any() and np.all(x % 3 != 0)
    return x, y, turn


def histogram(u, address, x, y, width):
    shifts = np.arange(1 - width, width)
    weights = width - abs(shifts)
    first = ((x[:, None] + 12 * u * shifts)**2 - 1) // 24
    second = ((y[:, None] + 16 * u * shifts)**2 - 9) // 32
    # Use the ordinary squares here, independently of the affine formula.
    output = np.zeros(u, dtype=np.int64)
    for column, weight in enumerate(weights):
        lifted = ((first[:, column, None] + second - address) // u) % u
        contribution = np.bincount(lifted.ravel(), np.tile(weights, u), minlength=u)
        output += weight * contribution.astype(np.int64)
    assert output.sum() == u * width**4
    return output


def compare_spectra(u, address, divisors, stats, translated):
    x, y, turn = coordinates(u, address)
    original = turn
    if translated:
        n = np.arange(u)
        j, t = n % 5 - 2, (n**2 + 2) % 7 - 3
        turn = (turn + x * j + y * t) % u
        x, y = x + 12 * u * j, y + 16 * u * t
    else:
        for power in range(1, u.bit_length()):
            modulus = 1 << power
            frequencies = np.arange(1, modulus, 2)
            values = frequencies**2 * (31 + 96 * address) % modulus
            assert np.bincount(values).max() <= 4
            stats["odd squares"] += len(values)
    roots = np.exp(-2j * np.pi * np.arange(u) / u)
    widths = (2, 4, 8, 16)
    reference, kernels = {}, {}
    for width in widths:
        counts = histogram(u, address, x, y, width)
        spectrum = np.fft.fft(counts) / (u * width**4)
        assert spectrum[0] == 1
        variance = np.mean((counts / width**4 - 1)**2)
        assert abs(variance - np.sum(abs(spectrum[1:])**2)) < 1e-9
        reference[width] = spectrum
        kernels[width] = abs(sum(roots**i for i in range(width)) / width)**2
        stats["histograms"] += 1
        stats["lifted addresses"] += u
    for start in range(1, u, 32):
        h = np.arange(start, min(u, start + 32))[:, None]
        scale = h & -h
        conductor = u // scale
        odd = h // scale
        left = h * x % u
        right = h * y % u
        phase = roots[h * turn % u]
        if translated:
            old_phase = roots[h * original % u]
        a = np.minimum(left, u - left) // scale
        b = np.minimum(right, u - right) // scale
        norm = 4 * a**2 + 3 * b**2
        assert np.all((norm - odd**2 * (31 + 96 * address)) % conductor == 0)
        radius = np.maximum(a, b)
        max_divisors = divisors[norm].max(axis=1)
        for width in widths:
            amplitude = kernels[width][left] * kernels[width][right]
            predicted = np.mean(phase * amplitude, axis=1)
            if translated:
                wrong = np.mean(old_phase * amplitude, axis=1)
                stats["missing phase errors"] += int((abs(wrong - predicted) > 1e-9).sum())
            difference = abs(predicted - reference[width][h.ravel()])
            assert difference.max() < 1e-9
            stats["max error"] = max(stats["max error"], float(difference.max()))
            stats["frequencies"] += len(h)
            small = conductor[:, 0] <= width
            assert np.all(abs(predicted[small]) < 1e-9)
            stats["vanishing conductors"] += int(small.sum())
            for j in range(width.bit_length() - 1):
                inside = radius * width <= (1 << j) * conductor
                # Each centered pair occurs at most 4U/M times.
                bound = 4 * scale[:, 0] * 6 * max_divisors * (
                    1 + 7 * (1 << (2 * j)) * conductor[:, 0] // width**2)
                assert np.all(inside.sum(axis=1)[~small] <= bound[~small])
                stats["radial bounds"] += int((~small).sum())


def block_lines():
    stats = Counter()
    for anchor, step, length in rows():
        stride = step // 96
        dyadic = stride & -stride
        modulus = 4 * dyadic
        address = (anchor - 31) // 96
        left, right = operands(stride, length)
        blocks = {}
        for e in left:
            x = isqrt(24 * e + 1)
            x = x if x % 4 == 1 else -x
            d, x0 = divmod(x, 4 * modulus)
            for f in right:
                if (e + f - address) % dyadic:
                    continue
                y = isqrt(32 * f + 9)
                y = y if y % 16 == 3 else -y
                t, y0 = divmod(y, 16 * modulus)
                first_slot = (e + f - address) // dyadic * pow(stride // dyadic, -1, 4) % 4
                for slot in range(first_slot, length, 4):
                    target = anchor + slot * step
                    delta = target - 4 * x0**2 - 3 * y0**2
                    assert delta % (32 * modulus) == 0
                    needed = delta // (32 * modulus)
                    linear = (d * x0 + 3 * t * y0 - needed) % modulus == 0
                    assert linear == ((e + f - address - slot * stride) % modulus**2 == 0)
                    stats["slot tests"] += 1
                    if linear:
                        group = blocks.setdefault((x0, y0, slot), [])
                        group.append((d, t, 4 * x**2 + 3 * y**2 == target))
        for group in blocks.values():
            stats["occupied"] += 1
            stats["linear survivors"] += len(group)
            true_count = sum(point[2] for point in group)
            stats["true points"] += true_count
            check_collinear(group, modulus, stats)
    # At a fixed signed origin and slot, arrange for a long line and two hits.
    for modulus in (64, 128, 256, 512):
        x0, y0 = 9, 3
        # The signed x also needs to be a unit at three on each actual point.
        target = 4 * x0**2 + 3 * y0**2 + 32 * modulus**2 * 26
        group = []
        for d in range(-3, 4):
            for t in range(-3, 4):
                x, y = x0 + 4 * modulus * d, y0 + 16 * modulus * t
                if (x0 * d + 3 * y0 * t) % modulus == 0 and x % 3:
                    group.append((d, t, 4 * x**2 + 3 * y**2 == target))
        assert len(group) >= 3 and sum(point[2] for point in group) == 2
        check_collinear(group, modulus, stats)
    print("whole blocks including four synthetic lines", dict(stats))


def check_collinear(group, modulus, stats):
    if len(group) < 3:
        return
    left, right, true_hits = zip(*group)
    area = (max(left) - min(left)) * (max(right) - min(right))
    for d, t, _ in group[2:]:
        determinant = ((left[1] - left[0]) * (t - right[0])
                       - (right[1] - right[0]) * (d - left[0]))
        assert determinant % modulus == 0
        if 2 * area < modulus:
            assert determinant == 0
    if 2 * area < modulus:
        assert sum(true_hits) <= 2
        stats["strict determinant bound"] += 1
    stats["three or more"] += 1


def price():
    p = 111_070_067
    b = H // 2 - p - 9
    assert K_LOG >= p and H + 1 < 1 << 29 and p < 1 << 27 and b < 1 << 26
    # 24^2 * 2^(1/4) < 2^10, (s+t)^2 <= 2s^2+2t^2.
    common = 10 + 108 * 29 + 1 + 27
    first = common + 2 - b // 2
    second = common + 2 * 29 + (3 * p + 1) // 2 - 4 * b
    variance = max(first, second) + 1
    assert 6 * (2**21 - 1) * 4 / .803 < 2**26
    print("p, b, two terms, variance, loss, count per slot",
          p, b, first, second, variance, variance + 26, 2 * b - 1)


def lifted_price(p, penalty=0, high=0):
    common = 111_070_067
    b = H // 2 - p - 9 - penalty - high
    assert p >= common and b > 0 and p < 1 << 27 and b < 1 << 26
    assert K_LOG - high - (p - common) >= p
    assert 1 + H * log(2) < 1 << 28
    assert 4608 * 28 * (1 << (3 * 28 + 27)) < 1 << 129
    assert 4608 * 98 * (1 << (3 * 28 + 2 * 26)) < 1 << 156
    first, second = 129 - 2 * b, 156 + p - 4 * b
    loss = max(first, second) + 1 + 26
    return loss, 2 * b - 1, 2 * b + 19, b


def extended_prices():
    for p, penalty, high in ((111_070_067, 0, 0), (132_877_064, 0, 0),
                             (111_070_067, 64, 0), (111_070_067, 64, 27_000_000)):
        print("p, penalty, fixed high, (loss, slot, row, b)",
              p, penalty, high, lifted_price(p, penalty, high))
    for penalty in (0, 64):
        p = (2 * H - 4 * (9 + penalty) - 156 - 27 - 120) // 5
        assert lifted_price(p, penalty)[0] <= -120 < lifted_price(p + 1, penalty)[0]
        print("largest p by rounded bound", p, penalty, lifted_price(p, penalty))


if __name__ == "__main__":
    counts = representation_check()
    for translated in (False, True):
        stats = Counter()
        for power in range(5, 11):
            u = 1 << power
            for r in (0, 1, u // 3):
                compare_spectra(u, r, counts, stats, translated)
        print("lift transform, translated", translated, dict(stats))
    assert stats["missing phase errors"]
    block_lines()
    price()
    extended_prices()
