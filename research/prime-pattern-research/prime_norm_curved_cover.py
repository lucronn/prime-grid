"""Independent finite checks for line triples, convex covers and partial witnesses."""

from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import gcd

from prime_norm_curved import conic, exact, valuation
from prime_norm_wheel import designs, forbidden, progression
from prime_norm_wheel_sampler import norm
from prime_row_origin import crt


def check_triple(origin, step, positions, bits, z, stats):
    modulus = (3 * z**2) << bits
    points = {i: (origin[0] + i * step[0], origin[1] + i * step[1]) for i in positions}
    assert len(set(points.values())) == 3
    assert len({norm(*point) % modulus for point in points.values()}) == 1
    f = bits // 2 - 1
    for i, j, k in permutations(positions):
        dx, dy = points[j][0] - points[i][0], points[j][1] - points[i][1]
        t = abs((k - i) * (k - j))
        assert t * norm(dx, dy) % modulus == 0
        lost = z // gcd(dx, dy, z)
        divisor = lost << (valuation(t) // 2)
        assert t % divisor**2 == 0 and divisor <= max(positions) - min(positions)
        scale = exact(z << f, divisor)
        assert dx % scale == dy % (4 * scale) == 0
        stats["odd losses"] += lost > 1
        stats["scale without losses fails"] += bool(dx % (z << f) or dy % (z << (f + 2)))
        stats["incident orientations"] += 1


def triples():
    stats = Counter()
    for w, r in ((7, 1), (8, 2), (9, 3), (10, 3)):
        bits = w + r
        for z in (1, 5, 7, 35):
            m = (3 * z) << w
            by_suffix = defaultdict(list)
            for x, y in product(range(1, 97), repeat=2):
                index, rem = divmod(norm(x, y) - 31, m)
                if not rem:
                    by_suffix[index % (z << r)].append((x, y))
            for group in by_suffix.values():
                for (x, y), (xx, yy), (xxx, yyy) in combinations(group, 3):
                    if (xx - x) * (yyy - y) != (xxx - x) * (yy - y):
                        continue
                    length = gcd(xxx - x, yyy - y)
                    if length > 16:
                        continue
                    direction = ((xxx - x) // length, (yyy - y) // length)
                    middle = gcd(xx - x, yy - y)
                    check_triple((x, y), direction, (0, middle, length), bits, z, stats)
                    stats["square triples"] += 1
        for x, y in ((1, 3), (5, 3), (7, 1)):
            first = norm(x, y)
            dyadic = 1 << bits
            grid = conic(dyadic, first)
            for gap in (2, 3, 5, 7, 8, 16, 25, 49):
                directions = [(xx - x, yy - y) for xx, yy in grid if (x, y) != (xx, yy)
                              and (norm(x + gap * (xx - x), y + gap * (yy - y)) - first) % dyadic == 0]
                assert directions
                for z in (1, 5, 7, 35):
                    if gcd(first, 3 * z) != 1:
                        continue
                    for dx, dy in directions[:3] + directions[-3:]:
                        residues = {dyadic: dx, 3: 0}, {dyadic: dy, 3: 0}
                        for p in (5, 7):
                            if z % p == 0:
                                reflect = gap * (gap - 1) % (p * p) == 0
                                residues[0][p**2] = -2 * x if reflect else 0
                                residues[1][p**2] = -2 * y if reflect else 0
                        direction = tuple(crt(coord) for coord in residues)
                        check_triple((x, y), direction, (0, 1, gap), bits, z, stats)
                        stats["planted triples"] += 1
    assert stats["odd losses"]
    print("collinear triples", dict(stats))


def convex_covers():
    stats = Counter()
    for length, shear, cut in product((2, 3, 4, 8), (0, 2, -3), (0, 1, 2)):
        polygon = {(x + shear * y, y) for x in range(2 * length + 1) for y in range(length + 2)
                   if x + 2 * y <= (5 - cut) * length}
        assert len(polygon) > length**2
        sums = {(x + u, y + v) for x, y in polygon for u, v in polygon}
        assert len(sums) <= 4 * len(polygon)
        first = {}
        for x, y in sorted(polygon):
            key = (x % length, y % length)
            if key in first:
                u, v = first[key]
                dx, dy = (x - u) // length, (y - v) // length
                break
            first[key] = x, y
        line = {(u + j * dx, v + j * dy) for j in range(length + 1)}
        assert len(line) == length + 1 and line <= polygon
        # A set with at most two points on any line. All other proposals are charged.
        accepted = {(x, y) for x, y in polygon if (x - shear * y) == y**2}
        ways = Counter((x + a, y + b) for x, y in accepted for a, b in line)
        assert max(ways.values()) <= 2 and ways.keys() <= sums
        assert len(accepted) * (length + 1) <= 8 * len(polygon)
        stats["polygons"] += 1
        stats["proposals"] += len(polygon)
        stats["selected"] += len(accepted)
        stats["sum multiplicities"] += sum(ways.values())
    print("convex covers", dict(stats))


def completions():
    stats = Counter()
    for wheel, anchor, step, guards, _ in designs():
        z = wheel >> valuation(wheel)
        exclusions = list(forbidden(anchor, step, wheel, guards))
        for i in range(len(guards)):
            counts = progression(anchor + i * step, 96 * wheel, wheel)
            for r in range(valuation(wheel) + 1):
                period = z << r
                passed = [c for c in range(period) if
                          all(c % p not in (left, right) for p, left, right in exclusions)]
                masses = Counter()
                matches = 0
                for c in passed:
                    for d in range(c, wheel, period):
                        for index in range(c, wheel, period):
                            masses[index] += counts[d]
                            if d == index:
                                matches += counts[d]
                choices = wheel // period
                assert sum(masses.values()) == choices * matches
                assert len(masses) == choices * len(passed)
                suffix_mass = {c: sum(counts[c::period]) for c in passed}
                assert all(amount == suffix_mass[index % period] for index, amount in masses.items())
                stats["panels"] += 1
                stats["matches"] += matches
                stats["weighted completions"] += sum(masses.values())
    print("co-generated anchors", dict(stats))


def fourier():
    stats = Counter()
    for w, r in ((7, 1), (8, 2)):
        for odd in (3, 15, 21):
            m, period = odd << w, (odd // 3) << r
            step = odd << ((w + r) // 2)
            lift = exact(m * period, step)
            half = lift // 2
            coarse = {(x % step, y % step) for x, y in conic(2 * step, 31)}
            occurrences = Counter()
            pairs = defaultdict(set)
            for x, y in coarse:
                rhs = exact(31 - norm(x, y), 2 * step)
                a, b = 4 * x, 3 * y
                assert gcd(a, b, half) == 1
                common = gcd(b, half)
                ux = pow(a, -1, common)
                uy = exact(1 - a * ux, common) * pow(b // common, -1, half // common)
                assert (a * ux + b * uy - 1) % half == 0
                stats["both nonunit"] += common > 1 and gcd(a, half) > 1
                representatives = [(ux * (rhs + c * (m // (2 * step))) % lift,
                                    uy * (rhs + c * (m // (2 * step))) % lift)
                                   for c in range(period)]
                for c, (xx, yy) in enumerate(representatives):
                    value = norm(x + step * xx, y + step * yy)
                    assert (value - 31 - c * m) % (m * period) == 0
                frequencies = set()
                for tau in range(half):
                    u, v = 2 * tau * a % lift, 2 * tau * b % lift
                    frequencies.add((u, v))
                    s = tau % period
                    occurrences[s, u, v] += 1
                    pairs[s].add((u % period, v % period))
                    for c, (xx, yy) in enumerate(representatives):
                        assert (u * xx + v * yy - 2 * tau * rhs - (lift // period) * s * c) % lift == 0
                    stats["phases"] += period
                assert len(frequencies) == half
                stats["coarse classes"] += 1
            for (s, u, v), count in occurrences.items():
                if s % (1 << r):
                    assert count <= 1024 * gcd(s, period)
                    assert len(pairs[s]) * gcd(s, period) < 20 * period
                    stats["nonconstant groups"] += 1
    print("Fourier grouping", dict(stats))


def physical():
    w, k, z_lower = 111_070_072, 166_096_420, 55_025_889
    for r, log_span in ((14_000_000, 2_500_000), (28_000_000, 5_000_000),
                        (14_000_000, 5_000_000), (28_000_000, 10_000_000),
                        (28_020_530, 10_000_000)):
        f = (w + r) // 2 - 1
        d = w + r - f - 3
        width = k - f - z_lower
        assert 0 < f - log_span and d + log_span < w
        assert width + log_span < d and width + log_span < 1 << 27
        volume = 2 * width - 2 - d - z_lower
        first = 916 + 10 + 4 + volume + 4 * log_span
        second = 916 + 10 + 2 + 27 + width - d + 2 * log_span
        assert max(first, second) + 1 < -480_000
        assert w - 5 - r > 2 * log_span
        print("r log-span log-tail-upper log-exact-cover-lower log-proposal-rate-upper",
              r, log_span, max(first, second) + 1, w - 7 - r, 3 - log_span)


if __name__ == "__main__":
    triples()
    convex_covers()
    completions()
    fourier()
    physical()

