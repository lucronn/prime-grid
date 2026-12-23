"""Two modular extrema and an exact ellipse intersection for a given class."""

from collections import Counter, defaultdict
from math import gcd, isqrt
from random import Random

from pell import floor_sum
from prime_cache_edges import actual_points
from prime_norm_residual import rows
from prime_norm_tree import operands


def minimum(count, modulus, slope, start, stats):
    """Minimum least residue of start + slope*j for 0 <= j < count."""
    best = modulus
    while count:
        stats["minimum rounds"] += 1
        slope %= modulus
        start %= modulus
        if 2 * slope > modulus:
            start = (start + (count - 1) * slope) % modulus
            slope = modulus - slope
        best = min(best, start)
        if not slope or not best:
            break
        count = (start + (count - 1) * slope) // modulus
        modulus, slope, start = slope, -modulus, start - modulus
    return best


def extrema(width, height, modulus, slope, start, stats):
    low = minimum(height, modulus, slope, start, stats)
    if low >= width:
        return []
    high = width - 1 - minimum(height, modulus, -slope, width - 1 - start, stats)
    inverse = pow(slope, -1, modulus)
    return [(x, (x - start) * inverse % modulus) for x in sorted({low, high})]


def prefix_reference(width, height, modulus, slope, start, stats):
    def count(n):
        stats["prefix calls"] += 1
        return (floor_sum(n, modulus, slope, start)
                - floor_sum(n, modulus, slope, start - width))

    total = count(height)
    ends = []
    for target in sorted({1, total}) if total else ():
        lo, hi = 0, height
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if count(mid) < target:
                lo = mid
            else:
                hi = mid
        ends.append(((start + slope * lo) % modulus, lo))
    return sorted(ends)


def ellipse(x0, y0, modulus, target, box, stats):
    left, right, bottom, top = box
    width, height = right - left + 1, top - bottom + 1
    assert 1 <= width <= modulus and 1 <= height <= modulus
    assert 2 * (width - 1) * (height - 1) < modulus
    delta, remainder = divmod(target - 4 * x0**2 - 3 * y0**2, 32 * modulus)
    assert not remainder
    inverse = pow(x0, -1, modulus)
    slope = -3 * y0 * inverse % modulus
    start = (delta * inverse + slope * bottom - left) % modulus
    ends = extrema(width, height, modulus, slope, start, stats)
    assert ends == prefix_reference(width, height, modulus, slope, start, stats)
    stats["classes"] += 1
    stats["endpoints", len(ends)] += 1

    def point(u, v):
        return x0 + 4 * modulus * u, y0 + 16 * modulus * v

    def valid(u, v):
        x, y = point(u, v)
        return left <= u <= right and bottom <= v <= top and x % 3 and 4 * x**2 + 3 * y**2 == target

    offsets = [(u + left, v + bottom) for u, v in ends]
    answer = {point(u, v) for u, v in offsets if valid(u, v)}
    if len(ends) == 2:
        (u, v), (last, end) = offsets
        divisor = gcd(last - u, end - v)
        du, dv = (last - u) // divisor, (end - v) // divisor
        x, y = point(u, v)
        dx, dy = 4 * modulus * du, 16 * modulus * dv
        leading = 4 * dx**2 + 3 * dy**2
        half = 4 * x * dx + 3 * y * dy
        constant = 4 * x**2 + 3 * y**2 - target
        discriminant = half**2 - leading * constant
        hits = set()
        if discriminant >= 0 and isqrt(discriminant)**2 == discriminant:
            root = isqrt(discriminant)
            for numerator in {-half - root, -half + root}:
                index, rem = divmod(numerator, leading)
                a, b = u + index * du, v + index * dv
                if not rem and valid(a, b):
                    hits.add(point(a, b))
        stats["endpoints alone wrong"] += hits != answer
        answer = hits
    reference = {point(u, v) for u in range(left, right + 1)
                 for v in range(bottom, top + 1) if valid(u, v)}
    assert answer == reference
    stats["points"] += len(answer)
    return answer


def check_minimum():
    stats = Counter()
    for modulus in range(1, 25):
        for a in range(modulus):
            for b in range(modulus):
                best = modulus
                for i in range(modulus + 1):
                    best = min(best, (a * i + b) % modulus)
                    assert minimum(i + 1, modulus, a, b, stats) == best
                    stats["intervals"] += 1
    print("minimum", dict(stats))


def signed_classes(values, divisor, shift, step, sign):
    classes = defaultdict(list)
    for value in values:
        coord = isqrt(divisor * value + shift)
        if coord % sign[0] != sign[1]:
            coord = -coord
        quotient, residue = divmod(coord, step)
        classes[residue].append(quotient)
    return {key: (min(items), max(items)) for key, items in classes.items()}


def check_rows():
    stats = Counter()
    for anchor, step, length in rows():
        stride = step // 96
        left, right = operands(stride, length)
        modulus = 4 * (stride & -stride)
        while True:
            xs = signed_classes(left, 24, 1, 4 * modulus, (4, 1))
            ys = signed_classes(right, 32, 9, 16 * modulus, (16, 3))
            dx = max(hi - lo for lo, hi in xs.values())
            dy = max(hi - lo for lo, hi in ys.values())
            if max(dx, dy, 2 * dx * dy) < modulus:
                break
            modulus *= 2
            stats["enlargements"] += 1
        result = []
        for x, x_range in xs.items():
            for y, y_range in ys.items():
                offset = 4 * x**2 + 3 * y**2 - anchor
                if offset % gcd(step, 32 * modulus):
                    continue
                for i in range(length):
                    if (offset - i * step) % (32 * modulus):
                        continue
                    hits = ellipse(x, y, modulus, anchor + i * step, x_range + y_range, stats)
                    result.extend((i, abs(a), abs(b)) for a, b in hits)
        assert sorted(result) == sorted(actual_points([anchor + i * step for i in range(length)]))
        stats["rows"] += 1
    print("clipped", dict(stats))


def planted():
    random = Random(118)
    stats = Counter()
    for bits in (5, 7, 11, 17, 29, 61):
        modulus = 1 << bits
        radius = min(8, isqrt(modulus // 16))
        box = (-radius, radius, -radius, radius)
        for index in range(64):
            x, y = 1 + 4 * random.randrange(modulus), 3 + 16 * random.randrange(modulus)
            choices = [u for u in range(-radius, radius + 1) if (x + 4 * modulus * u) % 3]
            a = x + 4 * modulus * random.choice(choices)
            b = y + 16 * modulus * random.randint(-radius, radius)
            target = 4 * a**2 + 3 * b**2 + (index % 2) * 96 * modulus
            result = ellipse(x, y, modulus, target, box, stats)
            if not index % 2:
                assert (a, b) in result
    for modulus in (64, 128, 256, 512):
        target = 351 + 32 * modulus**2 * 26
        assert len(ellipse(9, 3, modulus, target, (-2, 2, -2, 2), stats)) == 2
    print("planted", dict(stats))
    assert stats["endpoints alone wrong"] >= 4


if __name__ == "__main__":
    check_minimum()
    check_rows()
    planted()
