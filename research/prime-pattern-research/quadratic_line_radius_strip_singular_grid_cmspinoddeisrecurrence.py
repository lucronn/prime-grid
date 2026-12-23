"""Compare finite forward and reverse recurrences on the raw wheel ranks."""

from collections import Counter
from functools import reduce
from operator import xor

from quadratic_line_radius_strip_singular_grid_cmspinoddeisbundle import small_grids
from quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle import Circle48, ORDER
from theta_decode import powers


def merged(row):
    pieces = sorted(row)
    if len(pieces) == 2 and pieces[0][1] == pieces[1][0]:
        return [(pieces[0][0], pieces[1][1])]
    return pieces


def boundaries(pieces, cursor, m, q, mode="exact"):
    terms = []
    for left, right in pieces:
        shift = -m if right <= 0 and m < 4 * q and mode != "forward" else 0
        weight_shift = 0 if mode == "wrong power" else shift
        terms.append((left + shift, cursor + weight_shift))
        if left < 0 < right and m == q and mode != "drop":
            terms.append((left + m, cursor + m))
        cursor += right - left
        terms.append((right + shift, cursor + weight_shift))
    return terms


def replay(k, s, field, a):
    q, top = 1 << s, 7 << k
    stride = top // q
    reflected, data = small_grids(k, s)
    conjugate = field.power(a, 1 << 24)
    assert field.mul(a, conjugate) == 1
    positive = powers(field, a, 4 * q * 578)
    negative = powers(field, conjugate, 4 * q + 1)

    def power(t):
        return positive[t] if t >= 0 else negative[-t]

    stats = Counter()
    cursor = 0
    for g in range(576):
        (height, address), rows, marks = data(g)
        for j, row in enumerate(rows):
            pieces = merged(row)
            h = height + j * (3 * top // 16)
            y = 2 * (h + 1)
            cone = [i for i in range(-2 * q, 2 * q)
                    if (4 * address + 1 + stride * i)**2 < 2 * y**2]
            live = {i for i in cone if (h, address + stride // 4 * i) in reflected}
            stats["cone"] += len(cone)
            target = {}
            expected = 0
            for left, right in pieces:
                for i in range(left, right):
                    value = positive[cursor + len(target)]
                    target[i] = value
                    if j + 2 * (i % (2 * q)) in marks:
                        expected ^= value
            for m in (4 * q, 2 * q, 7 * q // 4, q):
                terms = boundaries(pieces, cursor, m, q)
                assert len(terms) <= (4 if j else 2 + int(m == q))
                for i in cone:
                    actual = reduce(xor, (power(tag + i - v) for v, tag in terms
                                          if v <= i < v + m), 0)
                    assert actual == target.get(i, 0)
                word = 0
                for v, tag in terms:
                    active = [i - v for i in live if v <= i < v + m]
                    forward = reduce(xor, (positive[t] for t in active), 0)
                    reverse = reduce(xor, (negative[m - 1 - t] for t in active), 0)
                    assert forward == field.mul(positive[m - 1], reverse)
                    following = reduce(xor, (positive[i - v - 1] for i in live
                                             if v < i <= v + m), 0)
                    boundary = int(v in live) ^ (positive[m] if v + m in live else 0)
                    assert forward ^ field.mul(a, following) == boundary
                    word ^= field.mul(power(tag), forward)
                    stats["endpoint checks"] += 1
                assert word == expected
                stats["words"] += 1
            for mode in ("forward", "wrong power", "drop"):
                terms = boundaries(pieces, cursor, q, q, mode)
                wrong = reduce(xor, (power(tag + i - v) for v, tag in terms
                                     for i in live if v <= i < v + q), 0)
                stats[mode] += wrong != expected
            cursor += len(target)
    assert cursor < ORDER
    print("Height bits, address bits, tags, counts", k, s, cursor, dict(stats))
    return stats


if __name__ == "__main__":
    field = Circle48()
    generator = field.generator(ORDER)
    totals = replay(6, 2, field, generator) + replay(7, 4, field, generator)
    assert all(totals[mode] for mode in ("forward", "wrong power", "drop"))
