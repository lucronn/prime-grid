"""Check centered interval certification and the finite twisted multiplier."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisrandommask import (
    Field, coefficients, factor, powers, tuple_counts,
)


def certified_rows(top, stride, bands, base, start, bits):
    scale = 1 << bits
    q = top // stride
    address = start * scale // stride
    result = []
    for j in range(bands):
        height = (base + j * (3 * top // (4 * bands))) * scale // top
        edges = []
        for h in (height, height + 1):
            inner = max(0, 2 * h * h - scale**2)
            outer = min(h * h, 2 * h * h - scale**2 // 8)
            edges.append((isqrt(q * q * inner), isqrt(q * q * outer)))
        row = []
        for sign, phase in ((1, address), (-1, scale - address - 1)):
            intervals = []
            for pair, offset in zip(edges, (phase + 1, phase)):
                intervals.append(tuple(1 + (edge - offset) // scale for edge in pair))
            if intervals[0] != intervals[1]:
                return None
            lo, hi = intervals[0]
            lo, hi = max(0, lo), min(q, hi)
            if lo < hi:
                row.append((lo, hi) if sign == 1 else (-hi, -lo))
        result.append(row)
    return result


def binomials(field, power, bands, s, k, shorten):
    """Multiply the binomials in address-step units."""
    poly = {0: 1}
    for bit in range(k, s + 2 - shorten):
        gap = 1 << bit
        term = power[bands * gap]
        shifted = {i + gap: field.mul(term, value) for i, value in poly.items()}
        assert not poly.keys() & shifted.keys()
        poly.update(shifted)
    return poly


def compare_nodes(rows, observed, support, field, point, s, b, stats):
    q, bands = 1 << s, 1 << b
    depth = s + b + 1
    power = powers(field, point, 4 * q * bands + 1)
    for level in range(depth + 1):
        h, k = min(level, b), max(0, level - b)
        step = 1 << k
        children = [Counter(), Counter()]
        for shortened, answers in enumerate(children):
            poly = binomials(field, power, bands, s, k, shortened)
            for j, row in enumerate(rows):
                for lo, hi in row:
                    for first in range(lo, min(lo + step, hi)):
                        end = first + ((hi - first + step - 1) // step) * step
                        prefix = (j + bands * first) % (1 << level)
                        shift = 2 * q if first < 0 else 0
                        for endpoint in (first, end):
                            weight = power[j + bands * (endpoint + shift)]
                            for delta, value in poly.items():
                                if (j, endpoint + delta) in observed:
                                    answers[prefix] ^= field.mul(weight, value)
        expected = Counter()
        for tag in support:
            expected[tag % (1 << level)] ^= power[tag]
        for prefix in range(1 << level):
            assert children[0][prefix] == expected[prefix]
            stats["short errors"] += children[1][prefix] != expected[prefix]
            stats["nodes"] += 1


def tiny(k, d, s, b):
    top, modulus, q, bands = 1 << k, 1 << d, 1 << s, 1 << b
    step, stride = 3 * top // (4 * bands), top // q
    field = Field(8)
    product = factor(top // 2 - 1)
    reflected = {y: coefficients(product, y)[0]
                 for y in range(top // 4, top, 2) if y % 3}
    direct = tuple_counts(top)
    stats = Counter()
    for base in range(top // 4, top // 4 + step, 2):
        if base % 3 == 0:
            continue
        for start in range(1, stride, 4):
            if (2 * base**2 - start**2 + 1) % (2 * modulus) != modulus:
                continue
            stats["grids"] += 1
            args = top, stride, bands, base, start
            rows = certified_rows(*args, 256)
            assert rows is not None
            coarse = certified_rows(*args, 4)
            assert coarse is None or coarse == rows
            stats["coarse skips"] += coarse is None
            unfiltered, struck = set(), set()
            full_tags, struck_tags = set(), set()
            for j, row in enumerate(rows):
                y = base + step * j
                for i in range(-2 * q, 2 * q):
                    x = start + stride * i
                    norm = 2 * y**2 - x**2
                    centered = abs(x) < y and top**2 // 8 <= norm < top**2
                    assert centered == any(lo <= i < hi for lo, hi in row)
                    stats["cells"] += 1
                    keep = all(norm <= p or norm % p for p in (3, 5, 7))
                    if reflected[y][(x - 1) // 4] % 2:
                        unfiltered.add((j, i))
                        if keep:
                            struck.add((j, i))
                    if centered and direct[x, y] // 12 % 2:
                        tag = j + bands * (i % (2 * q))
                        full_tags.add(tag)
                        if keep:
                            struck_tags.add(tag)
            for point in (0, 1, 103):
                compare_nodes(rows, unfiltered, full_tags, field, point, s, b, stats)
                compare_nodes(rows, struck, struck_tags, field, point, s, b, stats)
    assert stats["short errors"] and stats["coarse skips"]
    print(k, dict(stats))


if __name__ == "__main__":
    tiny(7, 4, 3, 1)
    tiny(8, 3, 4, 2)
