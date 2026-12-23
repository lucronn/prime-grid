"""Single-seed heat extraction for the raw screen, without the tower polynomials."""

from math import isqrt
import json

from heat import move
from verify import euler, power, product, section


def triangle(n):
    return n * (n + 1) // 2


def floor_order(level, n):
    return -(n * n // (2 * ((1 << level) + 1)))


def representative(level, n):
    period = 2 * ((1 << level) + 1)
    residue = n % period
    return min(residue, period - residue)


def endpoint(level, n, size):
    if n == 0:
        scale = 1 if level % 2 else 2
        return sum(1 << (scale * r * r) for r in range(1, isqrt((size - 1) // scale) + 1))
    if n == (1 << level) + 1:
        if not level or level % 2:
            return 0
        return sum(1 << (4 * triangle(r)) for r in range(isqrt(size) + 1)
                   if 4 * triangle(r) < size)
    if level == 0:
        return 0
    return None


def children(level, n, stop):
    # Solve (n-k)^2 - k^2/(D+2) < 2*stop exactly.
    d = 1 << level
    square = (d + 2) * (n * n + 2 * (d + 1) * stop)
    if square <= 0:
        return
    radius = isqrt(square - 1)
    center = (d + 2) * n
    for k in range((center - radius + d) // (d + 1), (center + radius) // (d + 1) + 1):
        yield k, 2 * stop - (n - k) ** 2


def evaluation(level, j, stop):
    vertices = [dict() for _ in range(level + 1)]
    bound = isqrt(8 * stop + 4 * (2 * j + 1) ** 2) + 1
    output = []
    for n in range(-bound, bound + 1):
        shift = triangle(n + j)
        if shift + floor_order(level, n) >= stop:
            continue
        root = representative(level, n)
        output.append((root, shift + floor_order(level, n)))
        need = stop - shift - floor_order(level, n) + floor_order(level, root)
        vertices[level][root] = max(vertices[level].get(root, need), need)
    for i in range(level, 0, -1):
        previous = vertices[i - 1]
        for n, limit in vertices[i].items():
            if n in (0, (1 << i) + 1):
                continue
            for k, need in children(i, n, limit):
                root = representative(i - 1, k)
                need += floor_order(i - 1, root) - floor_order(i - 1, k)
                previous[root] = max(previous.get(root, need), need)

    row = {}
    for i in range(level + 1):
        next_row = {}
        for n, limit in vertices[i].items():
            lo = floor_order(i, n)
            special = endpoint(i, n, limit - lo)
            if special is not None:
                next_row[n] = special
                continue
            numerator = 0
            for k, _ in children(i, n, limit):
                shift = (n - k) ** 2 + floor_order(i - 1, k) - 2 * lo
                numerator ^= move(row[representative(i - 1, k)], shift)
            next_row[n] = section(numerator & ((1 << (2 * (limit - lo))) - 1))
        row = next_row
    offset = triangle(j) // (1 << level) + 2
    result = 0
    for n, shift in output:
        result ^= move(row[n], shift + offset)
    result = product(result, power(euler(stop + offset), -3, stop + offset), stop + offset)
    assert result % 4 == 0
    return result >> 2, sum(map(len, vertices))


def direct(level, j, stop):
    d = 1 << level
    offset = triangle(j) // d
    result = 0
    for index in range(-offset, stop):
        number = (2 * j + 1) ** 2 + 8 * d * index
        parity = 0
        for y in range(4, isqrt(number - 1) + 1, 4):
            square = number - y * y
            parity ^= isqrt(square) ** 2 == square
        result |= parity << (index + offset)
    return result


def theta_product(steps, precision):
    # Laurent polynomials in y, coefficients binary q-polynomials.
    values = {0: 1}
    mask = (1 << precision) - 1
    for k in range(steps):
        radius = isqrt((precision - 1) >> k)
        after = {}
        for a, series in values.items():
            for b in range(-radius, radius + 1):
                after[a + b] = after.get(a + b, 0) ^ ((series << (b * b << k)) & mask)
        values = after
    return {n: series for n, series in values.items() if series}


def triangle_kernel(scale, precision):
    radius = isqrt(2 * precision // scale) + 2
    return {n: 1 << (scale * triangle(n))
            for n in range(-radius, radius + 1) if scale * triangle(n) < precision}


def check_kernel():
    precision = 192
    for steps in range(1, 9):
        scale = 1 << steps
        values = theta_product(steps, precision)
        large = triangle_kernel(scale, precision)
        result = {}
        for n, series in values.items():
            order = (series & -series).bit_length() - 1
            assert 2 * (scale - 1) * order >= scale * n * n
            for k, monomial in large.items():
                result[n + k] = result.get(n + k, 0) ^ product(series, monomial, precision)
        result = {n: s for n, s in result.items() if s}
        factor = power(euler(precision), 3 * (scale - 1), precision)
        expected = {n: product(monomial, factor, precision)
                    for n, monomial in triangle_kernel(1, precision).items()}
        assert result == expected
    return {"powers": 8, "precision": precision}


def check():
    records = []
    stop = 32
    for level in range(7):
        offsets = sorted({0, 1, (1 << level) - 1, (1 << level) // 2, 3, 7})
        states = bits = ones = 0
        for j in offsets:
            value, count = evaluation(level, j, stop)
            assert value == direct(level, j, stop), (level, j)
            bits += stop + triangle(j) // (1 << level)
            states += count
            ones += value.bit_count()
        records.append({"level": level, "offsets": offsets, "coefficients": bits,
                        "ones": ones, "states": states})
    return {"raw": records, "jump": check_kernel()}


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
