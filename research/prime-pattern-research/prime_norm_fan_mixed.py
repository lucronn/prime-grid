"""Verify coarse conic batches, exact row clipping and the selection calendar."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, sqrt

from prime_cube_compact import LOG_LO
from prime_norm_curved import conic, exact
from prime_norm_fan import direct
from prime_norm_section_shell import shell_parts
from prime_norm_sections import det, interval, odd_basis, offset, root
from prime_norm_sections_price import calendar, sieve_bound
from prime_norm_wheel import designs, permitted, progression
from prime_norm_wheel_sampler import norm


def directions(x, y, D, stats):
    u, v = odd_basis(x, y, D)
    choices = [(u, v), (v, u), (offset(u, 1, v), v), (offset(u, -1, v), v)]

    def size(pair):
        return max(map(abs, pair[0]))

    h, other = min(choices, key=size)
    if det(h, other) < 0:
        other = -other[0], -other[1]
    assert det(h, other) == D
    radius = max(map(abs, h))
    assert 0 < radius*radius <= D
    stats["content"] += gcd(*h) > 1
    stats["axes"] += 0 in h
    stats["changed vector"] += h != u
    if D <= 128:
        assert all((x*i + 3*y*j) % D for i, j in product(range(1-radius, radius), repeat=2)
                   if i or j)
        stats["direct minimum"] += 1
    def odd_quotient(vector):
        a, b = vector
        return exact(x*a + 3*y*b, D) % 2

    stats["even shortest quotient"] += not odd_quotient(h)
    along, across = (u, v) if odd_quotient(u) else (v, u)
    assert odd_quotient(along)
    if det(along, across) < 0:
        across = -across[0], -across[1]
    assert 2 * max(map(abs, along)) * radius <= 3*D
    return (h, other), (along, across)


def affine(x, y, F, target, stats):
    D = F // 8
    low = exact(target - norm(x, y), 2*F) * pow(3*y, -1, 4) % 4
    y += F*low
    c = exact(target - norm(x, y), 8*F)
    common = gcd(3*y, D)
    assert gcd(x, common) == 1
    u = c * pow(x, -1, common) % common
    v = exact(c - x*u, common) * pow(3*y // common, -1, D // common) % (D // common)
    assert (x*u + 3*y*v - c) % D == 0
    stats["both nonunit"] += common > 1 and gcd(x, D) > 1
    stats["extra y bits"] += low != 0
    return (x + F*u, y + 4*F*v), directions(x, y, D, stats)


def check_suffixes(lead, linear, constant, start, F, left, right, work):
    a, b, c = [exact(n, F*F) for n in (lead, linear, constant - start)]
    assert a % 4 == 0 and b % 2
    for modulus in (2, 8, 32):
        direct_hits = [[] for _ in range(modulus)]
        for t in range(left, right + 1):
            direct_hits[((a*t + b)*t + c) % modulus].append(t)
        for suffix, expected in enumerate(direct_hits):
            residue = root(a, b, c - suffix, modulus)
            first = left + (residue - left) % modulus
            count = (right - residue) // modulus - (left - 1 - residue) // modulus
            assert count == len(expected)
            assert [first + k*modulus for k in range(count)] == expected
            assert abs(modulus*count - (right - left + 1)) < modulus
            work["suffix checks"] += 1
            work["multiple hits"] += count > 1


def clipped_rows(origin, h, other, F, start, upper, work):
    a, b = h
    dx, dy = F*a, 4*F*b
    step = F**2 // 2
    limit_x, limit_y = isqrt((upper - 1) // 4), isqrt((upper - 1) // 3)
    projections = [4*b*x - a*y for x, y in product((1, limit_x), (1, limit_y))]
    base = 4*b*origin[0] - a*origin[1]
    # The projection decreases by F^2/2 on increasing the second basis index.
    lo, hi = -((max(projections) - base) // step), (base - min(projections)) // step
    radius = max(abs(a), abs(b))
    assert max(0, hi-lo)**2 * F**3 * (F//8) <= 4 * upper * radius**2
    work["rows"] += max(0, hi - lo + 1)
    for j in range(lo, hi + 1):
        x, y = origin[0] + F*j*other[0], origin[1] + 4*F*j*other[1]
        assert 4*b*x - a*y == base - step*j
        assert (norm(x, y) - start) % F**2 == 0
        lead, linear = norm(dx, dy), 8*x*dx + 6*y*dy
        used = 0
        for left, right in shell_parts(lead, linear, norm(x, y), start, upper):
            for coord, delta, bound in ((x, dx, limit_x), (y, dy, limit_y)):
                if delta:
                    first, last = interval(coord - 1, delta, bound)
                    left, right = max(left, first), min(right, last)
                elif not 1 <= coord <= bound:
                    right = left - 1
            if left > right:
                continue
            used += 1
            work["negative parameter"] += left < 0
            work["anonymous"] += right - left + 1
            yield (x, y), (dx, dy), left, right
        work["empty rows"] += used == 0
        work["two clips"] += used == 2


def scan(origin, h, other, F, start, upper, work, *, odd=False):
    for (x, y), (dx, dy), left, right in clipped_rows(origin, h, other, F, start, upper, work):
        if odd:
            check_suffixes(norm(dx, dy), 8*x*dx + 6*y*dy, norm(x, y), start, F, left, right, work)
        for t in range(left, right + 1):
            X, Y = x + t*dx, y + t*dy
            yield exact(norm(X, Y) - start, F*F), X, Y


def panel(F, start, length, stats, odd_stats):
    upper = start + F**2 * length
    work = Counter()
    result, requested = [], []
    pairs = [(x, y) for x, y in conic(2*F, start) if x < F and y < F]
    odd = F // (F & -F)
    count = 2 * (F & -F) * 3
    for p in (5, 7, 11, 17):
        if odd % p == 0:
            count *= p + (1 if p % 3 == 2 else -1)
    assert len(pairs) == count
    for x, y in pairs:
        origin, (minimum, bijective) = affine(x, y, F, start, work)
        result.extend(scan(origin, *minimum, F, start, upper, work))
        requested.extend(scan(origin, *bijective, F, start, upper, odd_stats, odd=True))
    actual = [(i, x, y) for i in range(length) for x, y in direct(start + i*F**2)]
    assert sorted(result) == sorted(requested) == actual and work["anonymous"] == len(actual)
    reference = progression(start, F**2, length)
    tally = Counter(i for i, _, _ in actual)
    assert [tally[i] for i in range(length)] == reference
    assert work["rows"] <= count * (1 + 2*sqrt(upper / F**3))
    work["batches"] += 1
    work["classes"] += count
    work["labels"] += length
    stats.update(work)


def replay():
    stats, bijective = Counter(), Counter()
    for wheel, first, slope, guards, _ in designs():
        if wheel > 110:
            continue
        m = 96 * wheel
        dyadic = m & -m
        w = dyadic.bit_length() - 1
        allowed = permitted(first, slope, wheel, guards, 2*wheel, Counter())
        for h in ((w+1)//2, (w+1)//2 + 1):
            F = (m // dyadic) << h
            step = exact(F*F, m)
            base = allowed.index(True) % step
            indices = range(base, 2*wheel, step)
            assert all(allowed[i] for i in indices)
            assert [i for i in range(2*wheel) if (i - base)*m % (F*F) == 0] == list(indices)
            for i in range(len(guards)):
                for j in range(i):
                    assert all((j-i)*slope % p for p in guards)
                    stats["different slots"] += 1
                panel(F, first + slope*i + m*base, len(indices), stats, bijective)
    print("mixed original", dict(stats))
    extra = Counter()
    for odd, h, target in product((3, 15, 21, 105), (4, 6), (31, 127)):
        F = odd << h
        for delta in (0, 192) if odd <= 21 else (0,):
            panel(F, target + delta*F*F, 48, extra, bijective)
    print("mixed boundary", dict(extra))
    stats.update(extra)
    planted = Counter()
    before = bijective["multiple hits"]
    panel(24, 31, 256, planted, bijective)
    assert norm(1, 195) == 31 + 24**2 * 198
    assert bijective["multiple hits"] > before
    print("mixed planted", dict(planted))
    stats.update(planted)
    print("odd quotient", dict(bijective))
    assert stats["even shortest quotient"] and bijective["multiple hits"]
    assert bijective["anonymous"] == stats["anonymous"]
    assert all(stats[k] for k in ("two clips", "empty rows", "axes", "both nonunit",
                                  "changed vector", "content", "negative parameter"))


def physical():
    H, w, log_K = 332192840, 111070072, 166096820
    for h in (55535036, 55705017, 55705057):
        f_low, f_high = h + 55025891, h + 55025892
        n_low = log_K + w - (2*h + 55025892)
        assert f_high * 2 < H - 9
        assert h - 3 - 55025892 >= 509141
        print("h, F lower exponent, n lower exponent", h, f_low, n_low)
        if h == 55535036:
            assert n_low == 111070928
            assert H - f_low == 2*110815956 + 1
            assert f_high < 110815956 - 256
            assert 5 * Fraction(1415, 1000) + Fraction(1, 2**200) < 8
            assert 520 * Fraction(1415, 1000) + Fraction(1, 2**200) < 1024
            assert n_low - 110815956 - 10 == 254962
        elif h == 55705017:
            assert n_low == 110730966 and H - f_low == 2*n_low
            assert f_high + 8 < n_low
        else:
            assert 3*f_low > H + 2 and f_low + 1 - (n_low + 1) >= 62
    # At minimum h, any interval of at least 2^110815980 labels has C/j > 1.115.
    assert Fraction("1.1157479383") - Fraction(1, 2**14) > Fraction("1.115")
    assert 135 * Fraction(1415, 1000) + Fraction(1, 2**200) < 256
    assert 110815965 + 254700 - 111070928 == -263
    for bits, mass, cap in ((110730966, "1", ".000000756"),
                            (110815980, "1.115", ".000000678")):
        upper = 58 / (bits * LOG_LO * Fraction(mass))
        print("interval exponent, mass, upper", bits, mass, float(upper))
        assert upper < Fraction(cap)
        calendar(Fraction(cap))
    # At the minimum spacing every row vector has sup norm below 2^110560928.
    assert 3*110560928 + 166096420 + 7 < 2**29
    ratio = Fraction(32, 21) * (1 + 1 / (2*(32*LOG_LO)**2)) / (1 - 1 / (2*(21*LOG_LO)**2))
    extra = Fraction(1, 2**21) + Fraction(2**24, 2**32 - 1)
    assert ratio / (1 - extra) < Fraction("1.55")
    for bits, y, cap in ((0, 126900, ".00046"), (250000, 2400, ".0243"), (253900, 500, ".117")):
        upper = sieve_bound(y, 254963 - bits)
        print("total bits, sieve exponent, upper", bits, y, float(upper))
        assert upper < Fraction(cap) and (1 - Fraction(cap))**5 > Fraction(1, 2)
        calendar(Fraction(cap))


def weight_checks():
    total = 0
    for weights in product(range(4), repeat=7):
        increments = sum(max(0, now - before) for before, now in zip((0,) + weights, weights))
        reconstructed = [0] * len(weights)
        intervals = 0
        for level in range(1, 4):
            start = None
            for i, value in enumerate(weights + (0,)):
                if start is None and value >= level:
                    start = i
                elif start is not None and value < level:
                    intervals += 1
                    for k in range(start, i):
                        reconstructed[k] += 1
                    start = None
        assert increments == intervals and tuple(reconstructed) == weights
        assert sum(abs(v-u) for u, v in zip((0,) + weights, weights + (0,))) == 2*increments
        total += intervals
    print("weighted strings, integrated intervals", 4**7, total)
    assert Fraction(".000000678") * 2**17 < Fraction(".089")
    assert 58 * 2**14 / (110815965 * LOG_LO * Fraction(".115")) < Fraction(".109")
    ratio = Fraction(29, 21) * (1 + 1 / (2*(29*LOG_LO)**2)) / (1 - 1 / (2*(21*LOG_LO)**2))
    extra = Fraction(1, 2**21) + Fraction(2**29, 29*(2**29 - 1))
    assert ratio / (1 - extra) < Fraction("1.44")
    for loss, y, bits in (("1.55", 452, 934), ("1.44", 420, 870)):
        # Three extra bits offset the generic factor eight in sieve_bound.
        upper = sieve_bound(y, bits + 3, Fraction(loss))
        assert upper < Fraction(".1294")
        print("loss, sieve level, variation bits, upper", loss, y, bits, float(upper))
    assert (1 - Fraction(".1294"))**5 > Fraction(1, 2)
    calendar(Fraction(".1294"))


if __name__ == "__main__":
    replay()
    physical()
    weight_checks()

