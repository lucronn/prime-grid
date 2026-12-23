"""Clipped norm floors, shared windows, and sparse translated sections."""

from collections import Counter, deque
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, comb, factorial, gcd, isqrt, prod
from random import Random

from flint import fmpz

from pell import floor_sum
from prime_cube_compact import LOG_HI, LOG_LO, SCALE, independent_check, prefix_data
from prime_norm_half_jump import first, positive, second
from prime_norm_hidden_window import menu_bound
from prime_norm_window_polyhedra import divide_binomial, order
from prime_norm_window_projection import direct_coefficients, normalize
from structure import primes_through


def shape(f):
    return (2, 1) if f == first else (24, 9)


def quadratic_clip(a, b, c, start, stop):
    """Integers with a*x*x+b*x+c <= 0 inside [start,stop)."""
    discriminant = b * b - 4 * a * c
    if discriminant < 0:
        return range(start, start)
    radius = isqrt(discriminant)
    lo = max(start, -((radius + b) // (2 * a)))
    hi = min(stop, (radius - b) // (2 * a) + 1)
    return range(lo, max(lo, hi))


def clip(f, target, domain):
    return quadratic_clip(*shape(f), -target, domain.start, domain.stop)


def moments(n):
    return n * (n - 1) // 2, n * (n - 1) * (2 * n - 1) // 6


def strip_line(intercept, slope, modulus, length, width):
    """Return a first point and step for residues in [0, width) on a thin strip."""
    assert 0 < width <= modulus and (width - 1) * (length - 1) < modulus
    def count(n):
        return (floor_sum(n, modulus, slope, intercept)
                - floor_sum(n, modulus, slope, intercept - width))

    hits = count(length)
    if not hits:
        return 0, 0, 0, 0, 0

    def member(index):
        lo, hi = 0, length
        while hi > lo + 1:
            mid = (lo + hi) // 2
            if count(mid) < index:
                lo = mid
            else:
                hi = mid
        return lo, (intercept + slope * lo) % modulus

    x, y = member(1)
    if hits == 1:
        return 1, x, y, 0, 0
    x1, y1 = member(2)
    dx, dy = x1 - x, y1 - y
    assert dx > 0
    return hits, x, y, dx, dy


def count_line(a, intercept, slope, modulus, length, stats):
    """Count tangent overestimates by selecting two members of a thin strip."""
    width = a * (length - 1)**2
    if not width:
        return 0
    hits, x, y, dx, dy = strip_line(intercept, slope, modulus, length, width)
    if not hits:
        stats["empty"] += 1
        return 0
    stats["candidate sites"] += hits
    if hits == 1:
        stats["singleton"] += 1
        return int(y < a * x**2)
    stats["lines"] += 1
    stats["ambient multiple"] += gcd(dx, dy) > 1
    stats["ties"] += y == a * x**2 or y + dy == a * (x + dx)**2
    excluded = quadratic_clip(a * dx**2, 2 * a * x * dx - dy,
                              a * x**2 - y, 0, hits)
    return hits - len(excluded)


def tangent(f, target, modulus, interval, stats):
    a, b = shape(f)
    width = 1 + int(fmpz(modulus // a).root(3))
    total = 0
    for t in range(interval.start, interval.stop, width):
        length = min(width, interval.stop - t)
        slope, intercept = -2 * a * t - b, target - f(t)
        correction = count_line(a, intercept, slope, modulus, length, stats)
        total += length + floor_sum(length, modulus, slope, intercept) - correction
        stats["corrections"] += correction
        stats["blocks"] += 1
    return total


def affine(f, target, modulus, interval):
    a, b = shape(f)
    p = max(0, (order(modulus) - order(a)) // 2)
    step = 1 << p
    assert 2 * a * step**2 % modulus == 0
    total = 0
    for t in range(interval.start, min(interval.start + step, interval.stop)):
        n = 1 + (interval.stop - t - 1) // step
        slope = -(2 * a * t + b) * step - a * step**2
        linear, squares = moments(n)
        correction = a * step**2 * (squares - linear)
        assert correction % modulus == 0
        total += n + floor_sum(n, modulus, slope, target - f(t)) - correction // modulus
    return total


def complete(f, target, modulus, interval):
    a, b = shape(f)
    length = len(interval) // modulus * modulus
    x = interval.start
    linear, squares = moments(length)
    sum_f = f(x) * length + (2 * a * x + b) * linear + a * squares
    numerator = length * target - sum_f - length * (modulus - 1) // 2
    assert numerator % modulus == 0
    return (length + numerator // modulus
            + affine(f, target, modulus, range(x + length, interval.stop)))


def levels(f, target, modulus, domain):
    interval = clip(f, target, domain)
    if not interval:
        return 0
    maximum = max(f(interval.start), f(interval.stop - 1))
    minimum = f(min(max(0, interval.start), interval.stop - 1))
    whole = (target - maximum) // modulus
    total = whole * len(interval)
    for i in range(whole, (target - minimum) // modulus + 1):
        total += len(clip(f, target - i * modulus, interval))
    return total


def shared(f, targets, modulus, domain, stats):
    previous = None
    last = value = 0
    for target in targets:
        interval = clip(f, target, domain)
        if not interval:
            yield 0
            continue
        if previous is None:
            value = tangent(f, target, modulus, interval, stats)
        else:
            assert target >= last and (target - last) % modulus == 0
            step = (target - last) // modulus
            delta = step * len(previous)
            delta += tangent(f, target, modulus, range(interval.start, previous.start), stats)
            delta += tangent(f, target, modulus, range(previous.stop, interval.stop), stats)
            stats["odd shift changes"] += step * len(previous) % 2
            value += delta
        last, previous = target, interval
        yield value


def arithmetic_panels():
    stats = Counter()
    rng = Random(228)
    for f, s in product((first, second), range(19)):
        modulus = 1 << s
        a, b = shape(f)
        for trial in range(48):
            start = rng.randrange(-200, 90)
            domain = range(start, start + rng.randrange(1, 230))
            target = rng.choice([rng.randrange(-80, 300000), 0, -1,
                                 f(rng.choice(domain)), f(domain[-1]) + (1 << 45)])
            interval = clip(f, target, domain)
            assert list(interval) == [x for x in domain if f(x) <= target]
            expected = sum(1 + (target - f(x)) // modulus for x in interval)
            assert expected == affine(f, target, modulus, interval)
            assert expected == complete(f, target, modulus, interval)
            assert expected == tangent(f, target, modulus, interval, stats)
            if s >= 9 or trial < 2:
                assert expected == levels(f, target, modulus, domain)
                stats["horizontal"] += 1
            stats["panels"] += 1
            if interval:
                stats["end ties"] += target == f(interval.start) or target == f(interval.stop - 1)
        width = 1 + int(fmpz(modulus // a).root(3))
        for left, length in product((-83, -1, 0, 32), (1, 9, 40, 145)):
            raw = range(left, left + length)
            expected = sum(1 + (-7 - f(t)) // modulus for t in raw)
            assert expected == tangent(f, -7, modulus, raw, stats)
            assert expected == affine(f, -7, modulus, raw)
            assert expected == complete(f, -7, modulus, raw)
            stats["unclipped"] += 1
        if 3 <= width <= 60:
            for t in range(-12, 13):
                length = 2 * width + 2
                height = min(modulus, a * (length - 1)**2)
                points = [(i, ((-2 * a * t - b) * i) % modulus) for i in range(length)]
                pts = [(x, y) for x, y in points if y < height]
                if len(pts) >= 3:
                    x, y = pts[1]
                    stats["oversized triangles"] += any(x * v != y * u for u, v in pts[2:])
        for multiple in (1, 2, 6):
            domain = range(-106, 106)
            targets = [multiple * modulus * j - 3 for j in range(24)]
            actual = list(shared(f, targets, modulus, domain, stats))
            expected = [complete(f, t, modulus, clip(f, t, domain)) for t in targets]
            assert actual == expected
            stats["shared addresses"] += len(actual)
    assert all(stats.values())
    print("floors", dict(stats))


def strip_controls():
    stats = Counter()
    for s in range(12):
        modulus = 1 << s
        for f in (first, second):
            a, _ = shape(f)
            length = 1 + int(fmpz(modulus // a).root(3))
            for start in (-27, 5):
                residues = {(f(x) + 35) % modulus for x in range(start, start + modulus)}
                assert len(residues) == modulus
                stats["rotations"] += 1
            for slope, intercept in product((0, 2, -6, modulus), (-1, 0, 4, 11)):
                answer = sum((intercept + slope * i) % modulus < a * i**2
                             for i in range(length))
                assert answer == count_line(a, intercept, slope, modulus, length, stats)
                stats["even slopes"] += 1
            if s:
                domain = range(-17, 19)
                for target in (0, 1, 42, f(6), f(-10)):
                    step = modulus // 2
                    active = clip(f, target, domain)
                    previous = complete(f, target, modulus, active)
                    actual = complete(f, target + step, modulus, active)
                    stats["missing bit"] += (actual - previous) % 2
    assert stats["missing bit"]
    print("strip controls", dict(stats))


def norm_controls():
    limit = 30000
    reference = positive(limit)
    domain = range(-128, 128)
    stats = Counter()
    for target in range(0, (limit - 31) // 32, 3):
        raw = sum(1 for t in domain if second(t) <= target
                  for r in clip(first, target - second(t), domain)
                  if first(r) + second(t) == target)
        assert raw == reference[32 * target + 31]
        # Finite differences of the clipped sum recover the theta coefficient.
        for d in (1, 4, 32, 256):
            def value(y):
                return complete(second, y, d, clip(second, y, domain))

            single = value(target) - value(target - 1) - value(target - d) + value(target - d - 1)
            assert single == sum(second(t) == target for t in domain)
            stats["single theta"] += 1
        stats["norm"] += 1
    print("norm controls", dict(stats))


def kernel(steps, lengths, direction_bits, h, odd, numerator_limit):
    """Spend at most one multiplier per group and retain the exact numerator."""
    e = (len(steps) - 1).bit_length()
    groups = [[] for _ in direction_bits]
    high = []
    for p, size in zip(steps, lengths, strict=True):
        assigned = next((i for i, s in enumerate(direction_bits) if order(p) <= h + s), None)
        if assigned is None:
            high.append((p, size))
        else:
            groups[assigned].append((p, size))
    shifts = [odd << (h + e + s) for s in direction_bits]
    mask = (1 << numerator_limit) - 1
    combined = 1
    for shift, group in zip(shifts, groups, strict=True):
        terms = (1 << shift) | 1
        for p, _ in group:
            terms = divide_binomial(terms, p)
        if group:
            assert terms.bit_length() <= shift
            assert all(not (terms >> i & 1) or i % (1 << min(order(p) for p, _ in group)) == 0
                       for i in range(terms.bit_length()))
        base, combined = combined, 0
        while terms:
            bit = order(terms)
            terms ^= 1 << bit
            combined ^= (base << bit) & mask
        for p, length in group:
            if length is not None:
                combined ^= (combined << (p * length)) & mask
    return combined, high, shifts


def support_checks():
    rng = Random(2281)
    tests = Counter()
    for d, odd in product(range(1, 5), (1, 3, 5, 15)):
        h = 2
        word_bits = 7
        b = 1 << word_bits
        scale = odd << h
        dirs = [0, 2, 4]
        max_index = b * scale + 55
        for trial in range(9):
            choices = [i for i in range(1, odd + 1, 2) if odd % i == 0]
            raw = [(1 << rng.randrange(0, 10)) * rng.choice(choices) * rng.choice((1, -1))
                   for _ in range(d)]
            if trial == 1:
                raw = [1] * d
            lengths = [rng.choice([None, 2, 3, 6]) for p in raw]
            shift, steps = normalize(raw, lengths)
            target = rng.randrange(-45, 50) - shift
            ceiling = max_index + abs(target)
            numerator, high, shifts = kernel(steps, lengths, dirs, h, odd, ceiling)
            direct = direct_coefficients(steps, lengths, ceiling)
            high_values = direct_coefficients([p for p, _ in high], [l for _, l in high], ceiling)
            residual = 0
            for j, flag in enumerate(high_values):
                if flag:
                    residual ^= numerator << j
            # Compare the original projected formula and independent cancellation.
            f = rng.choice((first, second))
            theta = [f(t) for t in range(-5, 5)]
            predicted = observed = 0
            for t in theta:
                predicted ^= residual << t
                observed ^= sum(flag << (i + t) for i, flag in enumerate(direct))
            for q in shifts:
                observed ^= observed << q
            assert (observed ^ predicted) % (1 << ceiling) == 0
            for x in range(b):
                index = target + scale * x
                if index < 0:
                    continue
                check = 0
                for delta in product((0, 1), repeat=len(dirs)):
                    position = index - sum(v * j for v, j in zip(shifts, delta, strict=True))
                    for t in theta:
                        if position >= t:
                            check ^= direct[position - t]
                assert check == (predicted >> index & 1)
                tests["raw sites"] += 1
                tests["nonzero"] += check
            tests["uncanceled"] += bool(high)
            tests["empty group"] += len(steps) < len(dirs)
            tests["terms"] += 1
            tests["orientations"] += any(p < 0 for p in raw)
    # Removing a required odd divisor breaks the polynomial division.
    residual = direct_coefficients([3], [None], 64)
    assert residual[63] != residual[63 - 8]
    print("cancellations", dict(tests))


def fold_checks():
    tests = Counter()
    for odd, h, d in product((1, 3, 5), (1, 2), (2, 3, 4)):
        scale = odd << h
        dirs = [0, 2, 4]
        modulus = scale * 128
        for u in range(8):
            steps = [1 << u, odd << (u + 2)] + [1] * (d - 2)
            lengths = [3, 5] + [2] * (d - 2)
            total = sum(p * (n - 1) for p, n in zip(steps, lengths, strict=True))
            limit = total + sum(scale << (j + (d - 1).bit_length()) for j in dirs) + 1
            poly, high, shifts = kernel(steps, lengths, dirs, h, odd, limit)
            for step, length in high:
                current, poly = poly, 0
                for i in range(length):
                    poly ^= current << (i * step)
            mask = (1 << modulus) - 1
            folded = 0
            while poly:
                folded ^= poly & mask
                poly >>= modulus
            raw = {0}
            for p, n in zip(steps + shifts, lengths + [2] * len(shifts), strict=True):
                result = set()
                for x in raw:
                    for i in range(n):
                        result.symmetric_difference_update([(x + i * p) % modulus])
                raw = result
            assert folded == sum(1 << x for x in raw)
            tests["folded"] += 1
            tests["nonzero"] += bool(folded)
            tests["long"] += total >= modulus
    for l in range(2, 6):
        for offsets in combinations(range(9), l):
            for p in (7, 11, 13):
                active = [j for j, x in enumerate(offsets)
                          if all((x - y) % p for y in offsets[:j])]
                nu = len({x % p for x in offsets})
                assert len(active) == nu
                assert F(p, p - 1)**nu - 1 <= F(nu, p - nu)
                tests["local"] += 1
                tests["singular"] += nu < l
    assert all(tests.values())
    print("folds and gaps", dict(tests))


def support_geometry():
    stats = Counter()
    for f, odd, u in product((first, second), (1, 3, 5), range(7)):
        h, m, b = 3, 5, 9
        z = max(0, u - h + 1)
        spacing = odd << h
        step = 1 << u
        degree = spacing << (z + 1)
        for origin in (-19, 0, 31):
            sites = {f(x) + y - origin for x in range(-16, 16) for y in range(0, degree, step)}
            hits = sum(spacing * a in sites for a in range(1 << b))
            bound = 1 << (m + z + 1 - u)
            assert hits <= bound
            residues = {item % (1 << (h + b)) for item in sites}
            tail = sum(spacing * a % (1 << (h + b)) in residues for a in range(1 << b))
            assert tail <= odd * bound
            stats["translates"] += 1
            stats["odd charge needed"] += tail > bound
    assert stats["odd charge needed"]
    print("support geometry", dict(stats))


def split_controls():
    # Two columns on Z/4. Each misses one direction, even with repeated vertices.
    stats = Counter()
    for x, y in product(range(4), repeat=2):
        marks = [((x >> (i % 2)) & 1) + 2 * ((y >> (i % 2)) & 1) for i in range(4)]
        for truth in product(range(4), repeat=4):
            wins = sum(bool(a & p) for a, p in zip(marks, truth, strict=True))
            listed = sum(a.bit_count() for a in marks)
            composite = sum((a & ~p).bit_count() for a, p in zip(marks, truth, strict=True))
            assert composite <= listed - wins
            pairs = intersections = tangent = 0
            for mask in (1, 2, 3):
                step = 1 if mask & 1 else 2
                fixed = 2 if mask == 3 else 0
                for i, bit in product(range(4), (1, 2)):
                    count = sum(bool(truth[(i - fixed - j * step) % 4] & bit)
                                for j in range(1, 5))
                    if truth[i] & bit:
                        pairs += count
                    elif marks[i] & bit:
                        intersections += count
                    # Order two with pivot two has intercept 3/2.
                    tangent += comb(count, 2)
            assert 4 * wins <= pairs + intersections
            assert 2 * intersections <= 9 * (listed - wins) + tangent
            stats["splits"] += 1
            stats["multiple wins"] += wins > 1
    print("split", dict(stats))


def ratio_data(depth):
    primes = primes_through(1 << depth)
    row, = deque(prefix_data(primes), maxlen=1)
    ratio = independent_check(primes, row)
    blocks = [fmpz(prod(primes[i:i + 256])) for i in range(1, len(primes), 256)]
    while len(blocks) > 1:
        blocks = [prod(blocks[i:i + 2]) for i in range(0, len(blocks), 2)]
    assert row[1] == blocks[0].bit_length()
    return row[1], F(row[2], SCALE), ratio


def ceiling_bits(groups, r, jump, wheel_bits, size, m, h):
    e = 5
    top = (r - 1) * jump
    # First quotient counted geometrically, later ones by monomial support.
    per_extra = wheel_bits + jump + e + 68
    low = m - size + e + 68 + (groups - 1) * per_extra
    tail = m - top + wheel_bits + e + 68 + (groups - 2) * per_extra
    assert jump < h and top + e + 75 < size - 500
    assert top > m + 320 - h and m + 320 - h < size
    return max(low, tail, -320) + 32 + r


def companion_moments(depth, positions, rate, bits):
    population = 1 << bits
    bounds = {}
    for s in range(2, 33):
        loss = F(0)
        if bits > depth:
            loss = F(comb(s, 2) * bits, depth * ((1 << depth) - 1))
        assert loss < 1
        bounds[s] = (positions * comb(population, s) * factorial(s) * rate**s
                     * (1 + F(1, 2**700)) / (1 - loss))
    return bounds


def split_bound(depth, positions, pair, rate, size):
    r, bits, order, pivot = 17, 32, 18, 21512
    copies = 1 << bits
    masks = (1 << r) - 1
    moments = companion_moments(depth, positions, rate, bits)
    slope = comb(pivot, order - 1)
    charge = F(masks, copies) * (pivot - F(comb(pivot, order), slope))
    intercept = F(masks, copies) * moments[order] / slope
    # Above 2^40 each new prime divisor uses at least 40 bits of the gap.
    y = 1 << depth
    exponent = F(size, 40 * (2**40 - 1))
    excess = 50 * (F(1, y - 1) + (1 + 40 * LOG_HI) / copies)
    inflation = (1 + excess) / (1 - exponent)
    assert inflation < F("1.001")
    intercept += masks * positions * pair * inflation + F(1, 2**60)
    upper = (intercept + charge) / (1 + charge)
    unsplit = masks * menu_bound(moments, 1, copies)[0] + F(1, 2**60)
    print("split 17", depth, "unsplit", float(unsplit), "charge", float(charge),
          "intercept", float(intercept), "upper", float(upper))
    if depth == 16:
        assert upper < F(1, 2) < unsplit


def plan(depth, width, data):
    w, ratio, _ = data
    k, h, big = 166096420, 110944625, 332192840
    m = k - 18
    d = h + 4
    size = big - 85 - h - w
    assert 3 * d - big >= 641047 and size > k + 300
    assert 2 * 109000000 + 700 <= size
    assert width <= depth
    p = 1 << width
    lower = ratio / (big * LOG_HI) - F(1, 2**180)
    upper_ratio = ratio * (1 + F(1, 10**12))
    upper = upper_ratio / ((big - 33) * LOG_LO) + F(1, 2**180)
    rate = upper_ratio / (109000000 * LOG_LO)
    pair = 2 * rate**2 * (1 + F(1, 2**700))
    false = upper_ratio / ((big - 289) * LOG_LO * (1 << depth)) + F(1, 2**127)
    one = p * lower - comb(p, 2) * pair
    # Upper bound per-step roundoff by storing downward to 100 binary places.
    precision = 1 << 100
    certified = F(int(one * precision), precision)
    failure = F(1)
    count = 0
    floors = []
    failure_limit = F(1)
    upper_floors = []
    while not floors or floors[-1] < F(1, 2):
        count += 1
        failure = F(ceil(failure * (1 - certified) * precision), precision)
        floors.append(1 - failure - count * p * false - F(".004002") - F(1, 2**60))
        failure_limit = F(int(failure_limit * (1 - one) * precision), precision)
        upper_floors.append(1 - failure_limit - count * p * false - F(".004002") - F(1, 2**60))
    total = p * count
    assert floors[-2] <= upper_floors[-2] < F(1, 2) <= floors[-1]
    assert max(upper_floors[:-1]) < F(1, 2)
    assert lower - F(1, 2**60) > F(1, 2**24)
    assert total < 2**30
    inputs = ((size + 7) // 8) * count
    prefix, tail = big - 32 - d - 1, d - 2
    squares, linear = 2 * prefix + tail, 3 * prefix + tail
    remaining = (290 * 86400 - 10800 - 22 * count - F(4 * total, 1000)
                 - 2 * squares * F(".0066899224"))
    # Sampling 64-bit x_i jitter. Upper bound the prime-gap inflation deterministically.
    y = 1 << depth
    exponent = F(size, 32 * (2**32 - 2))
    assert exponent < F(".002")
    mean = 2 * (F(1, y) + F(1 + size, 2**64))
    inflation = 1 + mean * 41
    pairs = pair * inflation
    ceilings = [(1 - F((q - 1)**5, q**5) + F(q**5 - 1, 2) * total * pairs
                 + F(1, 2**60), q) for q in range(2, 17)]
    best, grid = min(ceilings)
    print("plan", depth, width, "b", size, "P", p, "windows", count, "J", total,
          "floors", *(round(float(x), 10) for x in floors[-2:]),
          "rank", grid, float(best), "input", inputs,
          "time", int(remaining - F(2 * linear, 1000)), int(remaining))
    if width == 14:
        print("single", float(lower), float(upper), "false", float(false), "pair", float(pairs),
              "proof", squares, linear, "q10", float(ceilings[8][0]))
        assert ceilings[8][0] < F(1, 2)
        # Full direct schedule, one primary per address and one independent replay.
        proof = squares * F(".0066899224")
        overhead = 75 * 86400 + 10800 + 22 * count + F(4 * total, 1000)
        years = [(overhead + (total + 1) * (proof + linear * price)) / (365 * 86400)
                 for price in (0, F(".001"))]
        print("direct years", *(float(t) for t in years),
              "raw bytes", inputs, "bitmap bytes", total // 8)
        menus = {}
        for bits in (depth, 25, 32):
            moments = companion_moments(depth, total, rate, bits)
            menus[bits] = [menu_bound(moments, g, 1 << bits) for g in (1, 2, 10)]
        for groups, r, jump in [(2, 5, 43000000), (3, 9, 25000000), (4, 13, 17100000)]:
            if depth == 20 and groups > 2:
                jump = {3: 24000000, 4: 15800000}[groups]
                r = {3: 10, 4: 14}[groups]
            support = ceiling_bits(groups, r, jump, w, size, m, h)
            assert support + 134 + 30 + 20 < -61
            for bits, entries in menus.items():
                values = [float(cost * (2**r - 1) + F(1, 2**60)) for cost, s, pivot in entries]
                print("sparse", groups, r, jump, support, bits, *values, entries[-1][1:])
        if depth == 16:
            support = ceiling_bits(5, 17, 13200000, w, size, m, h)
            assert support + 134 + 30 + 17 < -61
        split_bound(depth, total, pair, rate, size)
    return size


def physical():
    for bits, bound in ((32, 40), (40, 50)):
        log = bits * LOG_HI
        assert F("1.782") * (log + 1 / (2 * log)) < bound
    for depth in (16, 20):
        data = ratio_data(depth)
        print("wheel", depth, data[0], data[2])
        for width in (13, 14, 15, 16):
            plan(depth, width, data)
    m = 166096402
    for width in (0, 14, 22):
        worst = max((min(width + s // 2, m - s // 3), s)
                    for s in range(6 * (m - width) // 5 - 10, 6 * (m - width) // 5 + 11))
        print("floor exponents", width, worst)


if __name__ == "__main__":
    arithmetic_panels()
    strip_controls()
    norm_controls()
    support_checks()
    fold_checks()
    support_geometry()
    split_controls()
    physical()
