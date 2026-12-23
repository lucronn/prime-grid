"""Small exact checks for choosing a true point in a wheel block."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, log

from pell import floor_sum
from prime_row_origin import crt


def norm(x, y):
    return 4 * x * x + 3 * y * y


def tiles():
    stats = Counter()
    for bits in (12, 14, 16):
        lower = 1 << bits
        upper = lower + lower // 2
        span = isqrt(upper - 1) + 1
        width = (2 * (upper - lower) + span - 1) // span + 2
        direct = {(x, y) for x in range(span) for y in range(span)
                  if lower <= norm(x, y) and norm(x + 1, y + 1) <= upper}
        proposed = Counter()
        for minor, major in ((4, 3), (3, 4)):
            for small in range(span):
                start = isqrt(max(0, lower - minor * small**2) // major)
                for large in range(start, start + width):
                    x, y = (small, large) if minor == 4 else (large, small)
                    if (x <= y) != (minor == 4):
                        continue
                    if lower <= norm(x, y) and norm(x + 1, y + 1) <= upper:
                        proposed[x, y] += 1
        assert proposed == Counter(direct)
        stats["proposals"] += 2 * span * width
        stats["full tiles"] += len(direct)
        stats["ties"] += sum(x == y for x, y in direct)
    print("tiles", dict(stats))


def conic(modulus, target):
    return {(x, y) for x in range(modulus) for y in range(modulus)
            if (norm(x, y) - target) % modulus == 0}


def rotations():
    stats = Counter()
    for p in (5, 7, 11, 17):
        for target in range(1, p):
            direct = conic(p, target)
            x, y = min(direct)
            images = Counter()
            for u in range(p):
                for v in range(p):
                    denominator = (u * u + 3 * v * v) % p
                    if not denominator:
                        continue
                    a = (u * u - 3 * v * v) * pow(denominator, -1, p)
                    b = 2 * u * v * pow(denominator, -1, p)
                    first = (2 * a * x - 3 * b * y) * pow(2, -1, p) % p
                    second = (a * y + 2 * b * x) % p
                    images[first, second] += 1
            assert set(images) == direct and set(images.values()) == {p - 1}
            stats["conics"] += 1
            stats["unit rotations"] += images.total()
            stats["zero coordinates"] += sum(not x or not y for x, y in direct)
    print("odd", dict(stats))


def coarse(h, odd, target, stats):
    power = 1 << h
    full = odd * power
    even_choices = []
    for t in range(1, power, 2):
        square = target * pow(4 * t * t + 3, -1, 2 * power) % (2 * power)
        roots = [y for y in range(power) if y * y % (2 * power) == square]
        assert len(roots) == 2
        even_choices.extend((t * y % power, y) for y in roots)
    choices = sorted((crt({power: x, odd: u}), crt({power: y, odd: v}))
                     for (x, y), (u, v) in product(even_choices, conic(odd, target)))
    assert len(choices) == len(set(choices))
    if h <= 6:
        brute = {(x, y) for x in range(full) for y in range(full)
                 if (norm(x, y) - target) % (2 * full) == 0}
        assert brute == set(choices)
        stats["exhaustive coarse classes"] += len(brute)
    return choices[:8]


def ranks(width, height, modulus, slope, start, stats):
    def count(end):
        return (floor_sum(end, modulus, slope, start)
                - floor_sum(end, modulus, slope, start - height))

    total = count(width)
    stats["empty"] += not total
    selected = []
    for rank in range(total):
        lo, hi = 0, width
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if count(mid) > rank:
                hi = mid
            else:
                lo = mid
        selected.append((lo, (slope * lo + start) % modulus))
    direct = [(u, v) for u in range(width) for v in range(height)
              if (slope * u + start - v) % modulus == 0]
    assert selected == direct
    stats["ranked points"] += total
    return selected


def lifted(x, y, target, h, odd, cut, tile, stats):
    full, wheel = odd << h, odd << (2 * h)
    span = 1 << (h - cut)
    left, bottom = tile[0] * span, tile[1] * span
    modulus = 1 << (h - 3)
    constant, rem = divmod(target - norm(x, y), 2 * full)
    assert rem == 0
    v0 = constant * pow(3 * y, -1, 4) % 4
    inverse = pow(3 * y, -1, modulus)
    slope = -x * inverse % modulus
    start = ((constant - 3 * y * v0) // 4 * inverse + slope * left - bottom // 4) % modulus
    high = min(modulus, 16 if cut == 2 else 8)
    low = modulus // high
    width, height = span // low, span // (4 * low)
    assert height > 0 and low * height * 4 == span
    output = set()
    for r in range(low):
        offset, s = divmod(slope * r + start, low)
        predicted = ranks(width, height, high, slope, offset, stats)
        wrong = slope * r // low + start // low
        omitted = [(j, k) for j in range(width) for k in range(height)
                   if (slope * j + wrong - k) % high == 0]
        stats["dropped carry errors"] += predicted != omitted
        for j, k in predicted:
            output.add((left + r + j * low, bottom + v0 + 4 * (s + k * low)))
    reference = {(u, v) for u in range(left, left + span) for v in range(bottom, bottom + span)
                 if (norm(x + full * u, y + full * v) - target) % wheel == 0}
    assert reference == output
    stats["tile classes"] += 1


def sample_checks():
    stats = Counter()
    for h, odd, target in product(range(4, 9), (3, 15, 21), (31, 127)):
        if gcd(target, odd) != 1:
            continue
        classes = coarse(h, odd, target, stats)
        for x, y in classes:
            for tile in ((0, 0), (1, 3), (-3, 1)):
                if h <= 6:
                    lifted(x, y, target, h, odd, 2, tile, stats)
                if h >= 6:
                    lifted(x, y, target, h, odd, 4, tile, stats)
    assert stats["empty"] and stats["dropped carry errors"]
    print("coarse and high lift", dict(stats))


def discrepancy():
    stats = Counter()
    worst = 0
    for bits in range(4, 10):
        modulus = 1 << bits
        for width, height in ((modulus // 4, modulus // 8), (modulus // 2, modulus // 4)):
            maxima = []
            for slope in range(1, modulus, 2):
                residues = {j * slope % modulus for j in range(width)}
                count = sum(k in residues for k in range(height))
                peak = 0
                for start in range(modulus):
                    peak = max(peak, abs(count * modulus - width * height))
                    count -= (height - 1 - start) % modulus in residues
                    count += (-start - 1) % modulus in residues
                maxima.append(peak)
                stats["intercepts"] += modulus
            average = sum(maxima) / (modulus * len(maxima))
            assert average <= 2 * (1 + log(modulus))**2
            worst = max(worst, average)
    print("uniform discrepancy", dict(stats), "peak mean", worst)


if __name__ == "__main__":
    tiles()
    rotations()
    sample_checks()
    discrepancy()
