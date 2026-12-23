"""Middle projections of the two signed, phase-weighted unary factors."""

from collections import Counter, defaultdict
from functools import reduce
from itertools import product
from math import isqrt
from operator import xor

from prime_norm_half_jump import positive, rank
from prime_norm_half_lottery_cut import phase
from theta_decode import Field


FIELD = Field(3)
MUL = [[FIELD.mul(a, b) for b in range(8)] for a in range(8)]


def pascal(values):
    result = values.copy()
    step = 1
    while step < len(result):
        for base in range(0, len(result), 2 * step):
            for j in range(base, base + step):
                result[j] ^= result[j + step]
        step *= 2
    return result


def comparisons():
    stats = Counter()
    for selected in range(16):
        varied = [m for m in range(16) if not m & ~selected]
        fixed = [m for m in range(16) if not m & selected]
        for a, b in product(fixed, repeat=2):
            height = (a ^ b).bit_length()
            size = 1 << (selected >> height).bit_count()
            rows = [sum(int(a + m > b + n) << j for j, n in enumerate(varied)) for m in varied]
            assert rank(rows) == size - (a <= b)
            assert rank([row ^ ((1 << len(varied)) - 1) for row in rows]) == size - (a > b)
            stats["fixed panels"] += 1
            stats["collapsed"] += size < len(varied)
    for m, n in product(range(16), repeat=2):
        above = sum((m >> (j + 1) == n >> (j + 1)) and (m >> j & 1) and not (n >> j & 1)
                    for j in range(4))
        assert above == (m > n)
        if m:
            low = m & -m
            assert 16 - m == low | ((15 ^ m) & -2 * low)
    print("comparison", dict(stats))


def signed_inputs(gap, step, rows, origin):
    limit = (gap + origin + (rows - 1) * step - 1) // 4
    h = phase(7, 7, step, gap, 2)
    left = []
    right = []
    for u in range(-isqrt(limit) - 1, isqrt(limit) + 2):
        a = u * (3 * u - 1) // 2
        d = 8 * u * u + 3 * u
        if a <= limit:
            left.append((a, FIELD.power(2, h(4 * a))))
        if d <= limit:
            right.append((d, FIELD.power(2, -h(origin - 1 - 4 * d))))
    return left, right


def raw_projection(items, size, unit, shift, low, rows, reflect=False):
    groups = defaultdict(lambda: [0] * rows)
    tape = bytearray(size)
    points = []
    for degree, weight in items:
        x = (unit * degree + shift) % size
        tape[x] ^= weight
        if reflect:
            x = size - 1 - x
        high, middle = divmod(x // low, rows)
        groups[x % low, high][middle] ^= weight
        points.append((degree, x % low, middle, high))
    return groups, points, pascal(tape)


def comparison_join(left, right, height, rows):
    word = uncoupled = 0
    zero = [0] * rows
    for (residue, high), x in left.items():
        y = right.get((residue, high), zero)
        following = right.get((residue, (high + 1) % height), zero)
        uncoupled ^= MUL[reduce(xor, x)][reduce(xor, y)]
        width = 1
        while width < rows:
            for start in range(0, rows, 2 * width):
                a = reduce(xor, x[start + width:start + 2 * width])
                b = reduce(xor, y[start:start + width]) ^ reduce(xor, following[start:start + width])
                word ^= MUL[a][b]
            width *= 2
    return word ^ uncoupled, uncoupled


def hasse_join(left, right, low, rows):
    size = len(left)
    word = wrong = 0
    for index, value in enumerate(left):
        if not value:
            continue
        middle = index // low % rows
        mate = size - 1 - index
        mate += low * ((-middle) % rows - (rows - 1 - middle))
        wrong ^= MUL[value][right[mate]]
        if middle:
            mate -= low * rows
        if mate >= 0:
            word ^= MUL[value][right[mate]]
            assert index + mate == size - 1 - (rows - 1) * low
    return word, wrong


def panels():
    stats = Counter()
    for gap, step, rows in ((16384, 1400, 4), (32768, 1400, 8), (65536, 2800, 8)):
        size = gap // 4
        low = (step & -step) // 4
        height = size // (low * rows)
        unit = pow(step // (4 * low), -1, size)
        target = size - 1 - (rows - 1) * low
        counts = positive(24 * 3 * gap + 7)
        origins = [e for e in range(1, 500, 4) if (24 * (e + 2 * gap) + 7) % 25 in (5, 10, 15, 20)]
        for origin in origins[:2]:
            assert 2 * (origin + (rows - 1) * step) < gap
            inputs = signed_inputs(gap, step, rows, origin)
            control = Counter()
            expected = 0
            for row in range(rows):
                e = origin + row * step
                assert not counts[24 * (e + 2 * gap) + 7]
                for j in range(2):
                    control[row, j] = counts[24 * (e + j * gap) + 7]
                    if control[row, j] % 2:
                        expected ^= FIELD.power(2, 2 * row + j)
                    stats["labels"] += 1
            for split in (0, -1, 1, size // 2 + 3):
                other = target - unit * (origin // 4) - split
                x, xp, a = raw_projection(inputs[0], size, unit, split, low, rows)
                y, yp, b = raw_projection(inputs[1], size, unit, other, low, rows, True)
                observed = Counter()
                for degree, l, m, p in xp:
                    for d, r, n, q in yp:
                        if l != r:
                            continue
                        hit = (p + (m > n)) % height == q
                        stats["false pairs"] += p == q and not hit
                        if hit:
                            level, offset = divmod(4 * (degree + d) + 1 - origin, gap)
                            assert offset % step == 0 and offset // step < rows
                            observed[offset // step, level] += 1
                            stats["carry hits"] += m > n
                            stats["wrap hits"] += p + (m > n) == height
                assert observed == control
                projected, wrong = comparison_join(x, y, height, rows)
                hasse, missing = hasse_join(a, b, low, rows)
                assert projected == hasse == expected
                stats["panels"] += 1
                stats["raw errors"] += wrong != expected
                stats["Hasse errors"] += missing != expected
    assert stats["false pairs"] and stats["raw errors"] and stats["Hasse errors"]
    print("signed", dict(stats))


def contraction():
    stats = Counter()
    size = 256
    low = 2
    rows = 8
    block = 128
    for side in (0, 1):
        items = signed_inputs(16384, 1400, 4, 5)[side]
        # Retain a short balanced interval to include collisions and isolated rows.
        items = sorted(items)[:5]
        entries = [((5 * a - 1) % size, weight) for a, weight in items]
        raw = bytearray(size)
        for index, weight in entries:
            raw[index] ^= weight
        transformed = pascal(raw)
        full_middle = low * (rows - 1)
        keys = Counter((index % block) & ~full_middle for index, _ in entries)
        for mask in range(rows):
            subset = low * mask
            choices = [t for t in range(size) if not t & ~subset]
            for functional in range(1, 1 << len(choices)):
                selected = [t for j, t in enumerate(choices) if functional >> j & 1]
                mapped = {p: sum(t & p == t for t in selected) % 2 for p in choices}
                assert any(mapped.values())
                direct = bytearray(size)
                before = bytearray(size)
                isolated = set()
                for index, value in enumerate(transformed):
                    if index & subset in selected:
                        direct[index & ~subset] ^= value
                for index, weight in entries:
                    if mapped[index & subset]:
                        before[index & ~subset] ^= weight
                        if keys[(index % block) & ~full_middle] == 1:
                            isolated.add(index // block)
                assert pascal(before) == direct
                occupied = sum(any(direct[i:i + block]) for i in range(0, size, block))
                assert occupied >= len(isolated)
                stats["contractions"] += 1
                stats["isolated blocks"] += len(isolated)
    assert stats["isolated blocks"]
    print("Lucas", dict(stats))


if __name__ == "__main__":
    comparisons()
    panels()
    contraction()
