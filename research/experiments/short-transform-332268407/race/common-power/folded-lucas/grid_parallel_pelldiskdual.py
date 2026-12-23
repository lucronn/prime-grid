"""Trace-dual recovery of the binary disk coefficients from representation parities."""

from math import isqrt
from random import Random
from time import process_time

from grid_parallel_pelldisketa import multiply, power
from grid_parallel_pelldisklowlog import direct_masks
from grid_parallel_pelldisklowrank import gray
from grid_parallel_pelldiskmix import coefficients


def theta_unit(modulus, root, length):
    """Sum z^(modulus*n²/2 + root*n) over signed integers, below length."""
    assert 0 < root < modulus // 2
    bits = 1
    for sign in (-1, 1):
        n = 1
        while (degree := n * (modulus * n // 2 + sign * root)) < length:
            bits ^= 1 << degree
            n += 1
    return bits


def inverse(unit, length):
    """Every binary unit to a power of two at least length is 1 modulo z^length."""
    assert unit & 1
    return power(unit, (1 << (length - 1).bit_length()) - 1, length)


def conjugate(height, k, length):
    """Return the valuation, normalized unit and two top root units at place k."""
    orders = [0]
    ratios = [1]
    for i in range(height):
        modulus = 8 << i
        b = 2 * k + 1
        root = min(b % modulus, -b % modulus)
        other = modulus // 2 - root
        primary = theta_unit(modulus, root, length)
        sibling = theta_unit(modulus, other, length)
        ratio = multiply(sibling, inverse(primary, length), length)
        order = (modulus + other**2 - root**2) // (2 * modulus)
        assert (order <= 0) == bool(gray(k) & (1 << i))
        orders += [v + order for v in orders]
        ratios += [multiply(x, ratio, length) for x in ratios]
    return orders, ratios, primary, sibling


def trace(height, projections, length, psi):
    """All C_s(Δ) modulo z^length, including terms beyond the first block."""
    size = 1 << height
    result = [0] * size
    for k, projected in enumerate(projections):
        orders, ratios, _, sibling = conjugate(height, k, length)
        base = multiply(projected, inverse(sibling, length), length)
        quotient = k * (k + 1) // (2 * size)
        least = (k - gray(k).bit_count()) // 2 - quotient
        assert least >= 0
        for mask in range(size):
            offset = orders[mask] + k - mask.bit_count() - quotient
            different = gray(k) ^ mask
            excess = sum(
                abs(orders[1 << i] - 1) for i in range(height) if different & (1 << i)
            )
            assert offset == least + excess
            if offset < length:
                result[mask] ^= multiply(base, ratios[mask], length - offset) << offset
    for mask, word in enumerate(result):
        weight = 4 * (size - 1 - mask.bit_count())
        result[mask] = multiply(word, power(psi, weight, length), length)
    return result


def factored_trace(height, projections, length, psi):
    """Use one two-by-two series transform for each pair along each Gray bit."""
    size = 1 << height
    keep = (1 << length) - 1
    words = [0] * size
    for k, projected in enumerate(projections):
        mask = gray(k)
        shift = (k - mask.bit_count()) // 2 - k * (k + 1) // (2 * size)
        if shift >= length:
            continue
        sibling = theta_unit(4 * size, 2 * size - 2 * k - 1, length)
        unit = inverse(sibling, length)
        words[mask] = multiply(projected, unit, length - shift) << shift
    for i in reversed(range(height)):
        stride = 1 << i
        for j in range(stride):
            root = 2 * j + 1
            primary = theta_unit(8 * stride, root, length)
            sibling = theta_unit(8 * stride, 4 * stride - root, length)
            ratio = multiply(sibling, inverse(primary, length), length)
            reciprocal = inverse(ratio, length)
            v = min(stride - j, length + 1)
            for low in range(gray(j), size, 2 * stride):
                high = low + stride
                left, right = words[low], words[high]
                words[low] = (left ^ (right << v)) & keep
                mixed = multiply(left, ratio, length) << (v - 1)
                words[high] = (mixed & keep) ^ multiply(right, reciprocal, length)
    factors = [power(psi, 4 * (size - 1 - w), length) for w in range(height + 1)]
    return [
        multiply(word, factors[mask.bit_count()], length)
        for mask, word in enumerate(words)
    ]


def check_inverse(height, images, projections, length, psi, count):
    """Evaluate the recovered basis at every root, allowing for poles of the basis."""
    size = 1 << height
    weighted = [
        multiply(image, power(psi, 4 * mask.bit_count(), length), length)
        for mask, image in enumerate(images)
    ]
    for k, expected in enumerate(projections):
        orders, ratios, primary, _ = conjugate(height, k, length)
        quotient = k * (k + 1) // (2 * size)
        pole = -min(orders) - quotient
        assert 0 <= pole <= length - count
        restored = 0
        for mask, word in enumerate(weighted):
            offset = pole + quotient + orders[mask]
            if offset < count + pole:
                restored ^= (
                    multiply(word, ratios[mask], count + pole - offset) << offset
                )
        assert restored % (1 << pole) == 0
        assert multiply(restored >> pole, primary, count) == expected % (1 << count)


def check_first(rows, marks):
    """Use the triangular two-sided formula for 0 < b <= 2L."""
    size = len(rows)
    total = 0
    for index in range(size):
        mask = gray(index)
        b = index * (index + 1) % (2 * size) or 2 * size
        numerator = b + index * (size - 1 - index) - size * mask.bit_count()
        degree, rem = divmod(numerator, 2 * size)
        assert rem == 0 and degree >= 0
        value = 0
        for k in range(size):
            diff = mask ^ gray(k)
            if k <= index:
                if diff & ~index:
                    continue
                cost = (index - k) * (index + k + 1)
            else:
                if diff & index:
                    continue
                cost = (k - index) * (2 * size - 1 - index - k)
            if cost < b:
                value ^= marks[(b - cost) // 2]
                total += 1
        assert value == (rows[mask] >> degree) & 1
    return total


def check(height):
    size = 1 << height
    cutoff = (height + 1) // 2 + 1
    rows = coefficients(height, cutoff)
    rows[0] ^= 1 << (1 << (2 * (cutoff - 1) - height))  # Still-delayed last scale.
    count = 12
    length = max(count + size // 8, max(word.bit_length() for word in rows) + 1)
    psi = sum(
        1 << (n * (n + 1) // 2)
        for n in range(isqrt(2 * length) + 1)
        if n * (n + 1) // 2 < length
    )
    selected = (1 << cutoff) - 1
    marks = [(x & selected).bit_count() % 2 for x in direct_masks(size * length)]
    projections = []
    for k in range(size):
        r = k * (k + 1) // 2 % size
        projections.append(sum(marks[r + size * n] << n for n in range(length)))
    images = trace(height, projections, length, psi)
    assert factored_trace(height, projections, length, psi) == images
    check_inverse(height, images, projections, length, psi, count)
    rng = Random(height)
    arbitrary = [rng.getrandbits(length) for _ in range(size)]
    other = factored_trace(height, arbitrary, length, psi)
    assert other == trace(height, arbitrary, length, psi)
    check_inverse(height, other, arbitrary, length, psi, count)
    reciprocal = inverse(psi, length)
    higher = 0
    for a in range(length):
        unit = power(reciprocal, 8 * a, length)
        for i in range(size):
            mask = gray(i)
            bit = multiply(images[mask], unit, a + 1) >> a
            assert bit == (rows[mask] >> a) & 1
            if bit:
                b = size * (2 * a + mask.bit_count()) - i * (size - 1 - i)
                higher += b > 2 * size
    return size * length, size * count, check_first(rows, marks), higher


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = process_time()
    results = [check(h) for h in range(1, 9)]
    print("Coefficient bits, roundtrip bits, first-block summands, higher hits")
    print(*(sum(column) for column in zip(*results, strict=True)))
    print("CPU seconds", process_time() - start)
