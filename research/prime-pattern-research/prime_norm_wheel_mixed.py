"""Mixed-conductor point sampling and exact lift filters on reduced wheels."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd, log

import numpy as np

from prime_norm_wheel import designs, forbidden, progression, projected
from prime_norm_wheel_sampler import norm, ranks
from prime_row_origin import crt


def fourier():
    stats = Counter()
    for z, dyadic in product((1, 5, 7, 35, 55), (8, 16, 32)):
        modulus = z * dyadic
        units = np.arange(1, dyadic, 2)
        orders = sorted({modulus // gcd(i, modulus) for i in range(1, modulus)})
        for order in orders:
            d = order & -order
            odd = order // d
            numerators = [i for i in range(1, order) if gcd(i, order) == 1]
            # Fix the odd numerator and range over the dyadic numerator and slope.
            numerators = [i for i in numerators if i % odd == 1 % odd]
            frequencies = Counter((i * a % d, i % d) for i in numerators for a in units)
            assert len(frequencies) == max(1, d // 2)**2 and len(set(frequencies.values())) == 1
            stats["independence checks"] += 1
        coefficients = [(1, 1), (0, 1), (1, 0)]
        if z > 7:
            coefficients.extend(((5, z // 5), (z // 5, 5)))
        modes = np.arange(1, modulus)
        for width, height in ((dyadic // 2, dyadic // 4), (dyadic // 4, dyadic // 8)):
            left = abs(np.fft.fft(np.arange(modulus) < width))
            right = abs(np.fft.fft(np.arange(modulus) < height))
            for odd_a, odd_b in coefficients:
                worst, envelope = [], []
                for slope in units:
                    a = crt({dyadic: int(slope), z: odd_a})
                    b = crt({dyadic: 1, z: odd_b})
                    assert gcd(a, b, modulus) == 1
                    grid = (a * np.arange(width)[:, None] + b * np.arange(height)) % modulus
                    counts = np.bincount(grid.ravel(), minlength=modulus)
                    peak = max(abs(counts - width * height / modulus))
                    bound = np.sum(left[a * modes % modulus] * right[b * modes % modulus]) / modulus
                    assert peak <= bound + 1e-10
                    worst.append(peak)
                    envelope.append(bound)
                    stats["intercepts"] += modulus
                    stats["unit-only losses"] += int(gcd(a, modulus) != 1 or gcd(b, modulus) != 1)
                harmonic = 29 * (1 + log(modulus))
                conditional = 4 * (1 + log(dyadic)) + 2 * width / dyadic * (1 + log(dyadic, 2) / 2)
                assert np.mean(envelope) <= harmonic * conditional
                stats["max mean discrepancy"] = max(stats["max mean discrepancy"], float(np.mean(worst)))
                stats["max Fourier envelope"] = max(stats["max Fourier envelope"], float(np.mean(envelope)))
        if z > 1:
            # Both coefficients 1 modulo D and zero modulo z lose a whole projection.
            bad = crt({dyadic: 1, z: 0})
            assert bad * dyadic % modulus == 0
            stats["nonprimitive controls"] += 1
    print("mixed Fourier", dict(stats))


def wheel_filters():
    stats = Counter()
    for wheel, first, step, guards, base in designs():
        z = wheel // (wheel & -wheel)
        count = 2 * (wheel // z)
        for p in guards + base:
            count *= p + (1 if p % 3 == 2 else -1)
        for block, size in enumerate((wheel, wheel, wheel // 3)):
            anchor = first + block * 96 * wheel**2
            restrictions = list(forbidden(anchor, step, wheel, guards))
            for i in range(len(guards)):
                target = anchor + i * step
                _, groups = projected(target, wheel, size, count, Counter())
                baseline = progression(target, 96 * wheel, size)
                for divisor in (z, 4 * z):
                    if wheel % divisor:
                        continue
                    selected = Counter()
                    for (x, y), hits in groups.items():
                        carry = (norm(x, y) - target) // (96 * wheel)
                        for address, u, v in hits:
                            key = (carry + x * u + y * v) % divisor
                            assert key == address % divisor
                            selected[key] += 1
                    for key in range(divisor):
                        allowed = all(key % p not in (a, b) for p, a, b in restrictions)
                        assert selected[key] == sum(baseline[key::divisor])
                        expected = (size + divisor - 1 - key) // divisor
                        assert len(baseline[key::divisor]) == expected
                        for j in range(key, size, divisor):
                            assert allowed == all(j % p not in (a, b) for p, a, b in restrictions)
                        stats["prescribed residues"] += 1
                        stats["passing"] += allowed
                        stats["partial"] += size < wheel
                        stats["points"] += selected[key]
    print("odd and mixed lift filters", dict(stats))


def coarse_examples(h, odd, target):
    power = 1 << h
    full = power * odd
    ys = defaultdict(list)
    for y in range(1, full, 2):
        ys[3 * y * y % (2 * full)].append(y)
    examples = []
    planted = None
    for x in range(1, full, 2):
        for y in ys[(target - 4 * x * x) % (2 * full)]:
            if len(examples) < 8:
                examples.append((x, y))
            elif odd == 105 and gcd(x, 35) > 1 and gcd(y, 35) > 1:
                planted = x, y
                break
        if len(examples) == 8 and (odd != 105 or planted):
            break
    assert len(examples) == 8
    if planted:
        examples.append(planted)
    return examples


def solve_box(width, height, modulus, a, b, c, stats):
    """Separate the two forced coordinates at nonunit prime components."""
    dx, dy = gcd(b, modulus), gcd(a, modulus)
    assert gcd(dx, dy) == 1
    x0 = c * pow(a, -1, dx) % dx
    y0 = c * pow(b, -1, dy) % dy
    small = modulus // (dx * dy)
    inverse = pow(b // dx, -1, small)
    offset, rem = divmod(c - a * x0 - b * y0, dx * dy)
    assert not rem
    nx = (width - x0 + dx - 1) // dx
    ny = (height - y0 + dy - 1) // dy
    assert ny <= small
    if not nx or not ny:
        return set()
    points = ranks(nx, ny, small, -(a // dy) * inverse % small, offset * inverse % small, stats)
    return {(x0 + dx * u, y0 + dy * v) for u, v in points}


def lattice_box(width, height, modulus, a, b, c, stats):
    dx = gcd(b, modulus)
    x0 = c * pow(a, -1, dx) % dx
    inverse = pow(b // dx, -1, modulus // dx)
    y0 = (c - a * x0) // dx * inverse % (modulus // dx)
    x, y = 0, modulus // dx
    u, v = dx, -a * inverse % (modulus // dx)
    while v * v > modulus:
        q = y // v
        x, y, u, v = u, v, x - q * u, y - q * v
    if v == 0:
        stats["zero remainders"] += 1
    norm2 = u * u + v * v
    # On toys dx can exceed sqrt(M), so also reduce the longer vector.
    while True:
        q = (2 * (x * u + y * v) + norm2) // (2 * norm2)
        x, y = x - q * u, y - q * v
        if x * x + y * y >= norm2:
            break
        u, v, x, y = x, y, u, v
        norm2 = u * u + v * v
    determinant = x * v - y * u
    assert abs(determinant) == modulus and (x * x + y * y) * norm2 <= 2 * modulus**2
    assert (a * u + b * v) % modulus == (a * x + b * y) % modulus == 0
    assert (a * x0 + b * y0 - c) % modulus == 0
    if determinant < 0:
        x, y = -x, -y
    corners = [(j - x0, k - y0) for j in (0, width - 1) for k in (0, height - 1)]

    def indices(values):
        return range(-(-min(values) // modulus), max(values) // modulus + 1)

    first = indices([j * v - k * u for j, k in corners])
    second = indices([k * x - j * y for j, k in corners])
    hits = set()
    for i, t in product(first, second):
        j, k = x0 + i * x + t * u, y0 + i * y + t * v
        if 0 <= j < width and 0 <= k < height:
            hits.add((j, k))
    stats["basis candidates"] += len(first) * len(second)
    stats["basis empty"] += not hits
    return hits


def short_vectors():
    stats = Counter()
    for z, dyadic, radius in product((1, 5, 7, 35, 55), (8, 16, 32), (2, 4, 8)):
        if radius * radius > z * dyadic or radius >= dyadic:
            continue
        coefficients = [(1, 1), (0, 1), (1, 0)]
        if z > 7:
            coefficients.extend(((5, z // 5), (z // 5, 5)))
        for a, b in coefficients:
            allowed = [(u, v) for u in range(1 - radius, radius) for v in range(1 - radius, radius)
                       if 0 < u * u + v * v < radius**2 and (a * u + b * v) % z == 0]
            bad = sum(any((slope * u + v) % dyadic == 0 for u, v in allowed)
                      for slope in range(1, dyadic, 2))
            assert 2 * bad * z <= 16 * radius**2 + 4 * radius.bit_length() * radius * z
            stats["bounds"] += 1
            stats["slopes"] += dyadic // 2
            stats["short"] += bad
    print("short differences", dict(stats))


def zero_remainders():
    stats = Counter()
    # Here the gcd is larger than sqrt(M), so Euclid reaches zero first.
    for modulus, a, b in ((520, 65, 1), (280, 35, 1), (440, 55, 3)):
        for c in (0, 1, 5, modulus - 1):
            expected = {(j, k) for j in range(16) for k in range(8)
                        if (a * j + b * k - c) % modulus == 0}
            assert lattice_box(16, 8, modulus, a, b, c, stats) == expected
    assert stats["zero remainders"] == 12
    print("extra basis controls", dict(stats))


def affine_cases():
    stats = Counter()
    for h, odd, target, extra in product((6, 7, 8), (15, 21, 105), (31, 127), (0, 2)):
        if gcd(odd, target) > 1:
            continue
        m = (1 << (2 * h)) * odd
        raised = h + extra // 2
        full = (1 << raised) * odd
        z = odd // 3
        period = z << extra
        modulus = (1 << (raised - 3)) * z
        span = m // (4 * full)
        for x, y in coarse_examples(raised, odd, target):
            assert (norm(x, y) - target) % (2 * full) == 0
            for tile in ((0, 0), (1, 3)):
                left, bottom = tile[0] * span, tile[1] * span
                reference = defaultdict(set)
                for i, j in product(range(span), repeat=2):
                    value = norm(x + full * (left + i), y + full * (bottom + j))
                    address, rem = divmod(value - target, m)
                    if not rem:
                        reference[address % period].add((i, j))
                selected = {0, 1}
                if reference:
                    selected.add(min(reference))
                for suffix in selected:
                    c, rem = divmod(target + m * suffix - norm(x, y), 2 * full)
                    assert rem == 0
                    c -= 4 * x * left + 3 * y * bottom
                    v0 = c * pow(3 * y, -1, 4) % 4
                    c = (c - 3 * y * v0) // 4
                    points = solve_box(span, span // 4, modulus, x, 3 * y, c, stats)
                    assert points == lattice_box(span, span // 4, modulus, x, 3 * y, c, stats)
                    assert {(i, v0 + 4 * j) for i, j in points} == reference[suffix]
                    stats["boxes"] += 1
                    stats["hits"] += len(points)
                    if gcd(x, z) > 1 and gcd(y, z) > 1:
                        stats["both nonunit"] += 1
                        stats["both nonunit hits"] += len(points)
    assert stats["both nonunit hits"] and stats["empty"]
    print("mixed box solutions", dict(stats))


def physical():
    h, odd_bits = 55_535_036, 55_025_891
    maximum = 2 * ((h - 1539 - odd_bits) // 3)
    for r in (0, 338000, maximum, maximum + 2):
        log_high = 1536 + 2 * r + odd_bits
        log_low = h + r // 2 - 3 - log_high
        assert (log_low >= 0) == (r <= maximum)
        if r > maximum:
            continue
        log_width = 899 + r + odd_bits
        log_height = 897 + r + odd_bits
        assert log_width + log_height - log_high - odd_bits == 260
        assert log_high + odd_bits < 1 << 27
        assert log_height < log_high - 600
        assert 29 * (1 + 2**27) * (4 * (1 + 2**27) + 1) < 1 << 62
        assert 260 - 62 > 190
        print("r, log low, log high, upper modulus bits, residual address bits",
              r, log_low, log_high, log_high + odd_bits, 111_070_067 - r)


if __name__ == "__main__":
    fourier()
    wheel_filters()
    short_vectors()
    zero_remainders()
    affine_cases()
    physical()
