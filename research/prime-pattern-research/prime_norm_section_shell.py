"""Whole-shell intervals and exact membership within one aligned coarse class."""

from collections import Counter
from itertools import product
from math import gcd, isqrt

from prime_norm_sections import aligned_pair, direction, interval, odd_examples, sections
from prime_norm_wheel_sampler import norm


def exponent(side, odd, v, rows):
    # 2^(2q) * W z * rows <= side * V
    ratio = side * v // (odd * (odd // 3) * rows)
    return (ratio.bit_length() - 1) // 2


def below(a, b, c, bound):
    """Integer indices whose quadratic value is strictly below bound."""
    disc = b*b + 4*a*(bound - 1 - c)
    if disc < 0:
        return 1, 0
    length = isqrt(disc)
    return -((b + length) // (2*a)), (length - b) // (2*a)


def shell_parts(a, b, c, lower, upper):
    left, right = below(a, b, c, upper)
    if left > right:
        return
    middle, end = below(a, b, c, lower)
    if middle > end:
        yield left, right
    else:
        if left < middle:
            yield left, middle - 1
        if end < right:
            yield end + 1, right


def count(first, m, step, corner, span, basis, suffix, period, stats):
    """Clip each real section once, returning the count and its first witness."""
    target = first + m * suffix
    low, box = sections(*corner, step, target, span, m * period, *basis)
    lower, upper = first, first + m * (m // 96)
    full = period == m // 96
    _, _, row_low, row_high = box.indices()
    total, witness = 0, None
    a, b = box.along
    dx, dy = step * a, 4 * step * b
    lines = max(0, row_high - row_low + 1)
    stats["max rows"] = max(stats["max rows"], lines)
    for j in range(row_low, row_high + 1):
        p, root, _ = box.row(j)
        left, right = interval(p[0], a, span)
        low_y, high_y = interval(p[1], b, span // 4)
        left, right = max(left, low_y), min(right, high_y)
        x, y = corner[0] + step*p[0], corner[1] + step*(4*p[1] + low)
        lead = norm(dx, dy)
        linear = 8*x*dx + 6*y*dy
        constant = norm(x, y)
        if full:
            disc = linear**2 + 4*lead*(target-constant)
            direct = set()
            if disc >= 0 and isqrt(disc)**2 == disc:
                for sign in (-1, 1):
                    t, rem = divmod(-linear + sign*isqrt(disc), 2*lead)
                    if not rem and left <= t <= right:
                        direct.add(t)
            candidate = left + (root - left) % box.period
            assert right - left < box.period
            lifted = set()
            if candidate <= right and norm(x + dx*candidate, y + dy*candidate) == target:
                lifted.add(candidate)
            assert direct == lifted
            stats["integer line checks"] += 1
        for lo, hi in shell_parts(lead, linear, constant, lower, upper):
            lo, hi = max(lo, left), min(hi, right)
            if lo > hi:
                continue
            first_t = lo + (root - lo) % box.period
            hits = (hi - root) // box.period - (lo - 1 - root) // box.period
            if hits:
                for t in (first_t, first_t + (hits - 1) * box.period):
                    value = norm(x + dx*t, y + dy*t)
                    assert lower <= value < upper and (value - target) % (m * period) == 0
                    if witness is None:
                        witness = (value - first) // m
                total += hits
            stats["clips"] += 1
    stats["queries"] += 1
    if full:
        stats["full hits"] += total
        stats["empty full queries"] += not total
    return total, witness, lines


def axis(target, step, corner, span):
    xmax = isqrt(target // 4)
    result = 0
    for x in range(corner[0], min(xmax + 1, corner[0] + step*span), step):
        y = isqrt((target - 4*x*x) // 3)
        if (corner[1] <= y < corner[1] + step*span and (y-corner[1]) % step == 0
                and norm(x, y) == target):
            result += 1
    return result


def small():
    stats = Counter()
    for w, odd, first in product((24, 28, 32), (3, 15, 21, 105), (31, 127)):
        m, z = odd << w, odd // 3
        size = m // 96
        for x, y in odd_examples(odd, first):
            basis = direction(x, y, z)
            v = max(map(abs, basis[0]))
            for cut, i, j in ((4, 0, 0), (4, 1, 3), (1, 0, 0)):
                side = m // cut
                q = exponent(side, odd, v, 4)
                step = odd << q
                span = side // step
                px, py = aligned_pair(x, y, odd, q, first, basis[0], 0)
                corner = px + i*side, py + j*side
                addresses = {0, size // 2, size - 1}
                if w - 2*q - 1 >= 0:
                    _, witness, _ = count(first, m, step, corner, span, basis, 0, z, stats)
                    if witness is not None:
                        addresses.add(witness)
                        stats["planted queries"] += 1
                for address in addresses:
                    total, _, lines = count(first, m, step, corner, span, basis, address, size, stats)
                    assert lines <= 81
                    if w == 24 or span <= 4096:
                        assert total == axis(first + m*address, step, corner, span)
                        stats["independent axis checks"] += 1
    assert stats["full hits"] and stats["empty full queries"]
    print("fixed address inside one class", dict(stats))


def shells():
    stats = Counter()
    for w, r, odd, initial in product((72, 96, 160), (2, 4), (15, 105, 1155), (31, 127)):
        m, z = odd << w, odd // 3
        first = initial + (m*m << 18)
        assert gcd(first, m) == 1
        top = first + m * (m // 96)
        side = 1 << isqrt(top - 1).bit_length()
        for x, y in odd_examples(odd, initial)[:2]:
            basis = direction(x, y, z)
            v = max(map(abs, basis[0]))
            geometric = exponent(side, odd, v, 64)
            q = min(geometric, (w + r - 1) // 2)
            capped = q != geometric
            stats["capped classes"] += capped
            step = odd << q
            span = 4 * ((side + 4*step - 1) // (4*step))
            corner = aligned_pair(x, y, odd, q, first, basis[0], 1)
            period = z << r
            d = 1 << (w + r - 2*q - 1)
            for suffix in (0, period - 1):
                total, hit, lines = count(first, m, step, corner, span, basis, suffix, period, stats)
                assert total and hit % period == suffix
                assert total >= 2*m*m // (2**12 * side * step * v * d) - 1
                if not capped:
                    assert lines <= 1282
                    stats["uncapped max rows"] = max(stats["uncapped max rows"], lines)
                exact_count, _, _ = count(first, m, step, corner, span, basis, hit, m // 96, stats)
                assert exact_count > 0
                stats["verified suffixes"] += 1
    print("shells", dict(stats))


if __name__ == "__main__":
    small()
    shells()

