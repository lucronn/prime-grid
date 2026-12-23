"""First nonzero Hasse index of a binary projective mask, using tiny carry states."""

from functools import lru_cache
from random import Random
from time import process_time


def multiply(left, right):
    result = 0
    while right:
        if right & 1:
            result ^= left
        right >>= 1
        left <<= 1
        if left & 128:
            left ^= 0x83
    return result


MUL = [[multiply(a, b) for b in range(128)] for a in range(128)]
assert all(len(set(row)) == 128 for row in MUL[1:])


def base(offset, index):
    return offset + 6 * (index // 2) + (1 if index % 2 == 0 else 5)


def lanes(offset, size, start, left, right):
    """Split at wrap and low two bits, returning c,s,L,U,l for y=c+s*j."""
    out = []
    for delta in (start, start - size):
        lo, hi = max(left, -delta), min(right, size - delta)
        for lane in range(4):
            lower, upper = (lo + 3 - lane) // 4, (hi + 3 - lane) // 4
            if lower >= upper:
                continue
            d = base(offset, delta + lane)
            sign = 1 if d % 4 == 1 else -1
            out.append(((sign * d - 1) // 4, sign * 3, lower, upper, lane))
    return out


def transitions(pieces, states, t, weights):
    """The next-state addresses, field multipliers and permitted Hasse digits."""
    options = weights[t] if t < len(weights) else (1,)
    next_states = {}
    moves = []
    for index, (piece, carry, borrow_lo, borrow_hi) in enumerate(states):
        c, slope, lo, hi, _ = pieces[piece]
        for x, factor in enumerate(options):
            if not factor:
                continue
            y = ((c >> t) & 1) + slope * x + carry
            new_state = (piece, y // 2, x < ((lo >> t) & 1) + borrow_lo,
                         x < ((hi >> t) & 1) + borrow_hi)
            dest = next_states.setdefault(new_state, len(next_states))
            moves.append((7 * index, 7 * dest, MUL[factor], y & 1))
    return list(next_states), moves


def independent(candidates):
    """Keep original vectors in increasing index order, with binary elimination."""
    pivots = {}
    for index, word in candidates:
        residue = word
        while residue:
            key = residue.bit_length()
            if key not in pivots:
                pivots[key] = residue
                yield index, word
                break
            residue ^= pivots[key]


def leading(offset, size, start, left, right, weights, projection, prune=True):
    pieces = lanes(offset, size, start, left, right)
    states = [(i, 0, 0, 0) for i in range(len(pieces))]
    vector = sum(1 << (7 * i + row[4]) for i, row in enumerate(pieces))
    width = (offset + 3 * size + 4).bit_length()
    rows = [(0, vector)]
    max_states = max_rows = 0
    for t in range(width):
        states, moves = transitions(pieces, states, t, weights)
        zero, one = [], []
        for index, word in rows:
            all_values = odd_values = 0
            for src, dest, table, odd in moves:
                value = table[(word >> src) & 127] << dest
                all_values ^= value
                if odd:
                    odd_values ^= value
            zero.append((index, all_values))
            one.append((index | (1 << t), odd_values))
        rows = list(independent(zero + one)) if prune else zero + one
        max_states = max(max_states, len(states))
        max_rows = max(max_rows, len(rows))
    final = sum(projection << (7 * i) for i, (_, _, below, inside) in enumerate(states)
                if not below and inside)
    order = next((k for k, word in rows if (word & final).bit_count() % 2), None)
    return order, max_states, max_rows


def draw(random, size):
    def pair():
        point = random.randrange(129)
        return (1, point) if point < 128 else (0, 1)

    return [pair() for _ in range((size - 1).bit_length() - 2)], random.randrange(1, 128)


def amplitude(j, weights):
    value = 1
    for t, pair in enumerate(weights):
        value = MUL[value][pair[(j >> t) & 1]]
    return value


def normalized(d, e, length):
    return (pow(d, 1 << e, length << (e + 2)) - 1) >> (e + 2)


def pascal(length):
    rows = [1]
    for _ in range(1, length):
        rows.append(rows[-1] ^ (rows[-1] << 1))
    return rows


def first(word):
    return (word & -word).bit_length() - 1 if word else None


def direct(panel, e, table):
    offset, size, start, left, right, weights, projection = panel
    word = unsigned = reset = 0
    all_field = [0] * 7
    for i in range(left, right):
        d = base(offset, (start + i) % size)
        j = normalized(d, e, len(table))
        value = MUL[1 << (i % 4)][amplitude(i // 4, weights)]
        child = MUL[1 << ((i - left) % 4)][amplitude((i - left) // 4, weights)]
        if (child & projection).bit_count() % 2:
            reset ^= table[j]
        if (value & projection).bit_count() % 2:
            word ^= table[j]
            unsigned ^= table[d // 4]
        for k in range(7):
            if (value >> k) & 1:
                all_field[k] ^= table[j]
    union = 0
    for row in all_field:
        union |= row
    return tuple(map(first, (word, unsigned, reset, union)))


def short_check(panel, table):
    """Independently sum the high-digit products for each low residue."""
    offset, size, start, left, right, weights, projection = panel
    q = len(table)
    bits = q.bit_length() - 1
    high = weights[bits:]
    totals = [1]
    for a, b in high:
        totals.append(MUL[totals[-1]][a ^ b])

    @lru_cache(None)
    def prefix(count):
        if count == (1 << len(high)):
            return totals[-1]
        above = 1
        result = 0
        for t in reversed(range(len(high))):
            a, b = high[t]
            if (count >> t) & 1:
                result ^= MUL[MUL[above][a]][totals[t]]
                above = MUL[above][b]
            else:
                above = MUL[above][a]
        return result

    word = 0
    for u in range(4 * q):
        low = MUL[1 << (u % 4)][amplitude(u // 4, weights[:bits])]
        for delta in (start, start - size):
            lo = max(left, -delta)
            hi = min(right, size - delta)
            if lo >= hi:
                continue
            before = (lo + 4 * q - 1 - u) // (4 * q)
            after = (hi + 4 * q - 1 - u) // (4 * q)
            value = MUL[low][prefix(before) ^ prefix(after)]
            if (value & projection).bit_count() % 2:
                d = base(offset, delta + u)
                word ^= table[normalized(d, 22, q)]
    return first(word)


def small(random):
    table = pascal(512)
    negative = [0, 0, 0]
    zeros = 0
    for trial in range(96):
        size = random.randrange(16, 128)
        start = random.randrange(size)
        left = random.randrange(size) if trial % 2 else 0
        right = random.randrange(left + 1, size + 1) if trial % 2 else size
        panel = (0, size, start, left, right, *draw(random, size))
        actual = leading(*panel)[0]
        assert leading(*panel, prune=False)[0] == actual
        zeros += actual is None
        for e in (1, 3, 22):
            true, *controls = direct(panel, e, table)
            assert true == actual, (panel, actual, true)
            if e == 22:
                for k, value in enumerate(controls):
                    negative[k] += value != actual
    assert all(negative) and zeros
    print("Scaled 96, zeros", zeros, "omit sign, reset child, omit projection", negative)


def physical(random):
    offset, size = 2_468_413_344, 147_862_208
    unit = [(1, 1)] * 26
    panels = [(0, 0, size, unit, 15), (0, 0, 1 << 27, unit, 1),
              (0, 0, size, unit, 16)]
    for start, left, right in ((0, 0, size), (0, 0, 1 << 27),
                               (size - 73, 0, size), (size // 2, 83, 1 << 26)):
        panels.append((start, left, right, *draw(random, size)))
    table = pascal(1024)
    for i, spec in enumerate(panels):
        panel = (offset, size, *spec)
        start = process_time()
        order, states, rows = leading(*panel)
        seconds = process_time() - start
        if i < 3:
            assert order == (48, (1 << 25) - 1, None)[i]
        assert short_check(panel, table) == (order if order is not None and order < 1024 else None)
        print("Physical", i, order, states, rows, round(seconds, 6))


def extremal():
    offset, size = 2_468_413_344, 147_862_208
    r = 35_990_202
    weights = [(1, (r >> t) & 1) for t in range(26)]
    result = leading(offset, size, 0, 0, size, weights, 5)
    assert result[0] == (1 << 28) + r
    assert leading(offset, size, 0, 1, size, weights, 5)[0] == 0
    j = r
    pairs = 0
    while True:
        k = r - j
        assert 4 * max(j, k) + 2 < size
        assert amplitude(j, weights) == amplitude(k, weights) == 1
        first_d, second_d = base(offset, 4 * j), base(offset, 4 * k + 2)
        assert first_d + second_d == 5 << 30
        first_y = normalized(first_d, 22, 1 << 29)
        second_y = normalized(second_d, 22, 1 << 29)
        assert abs(first_y - second_y) == 1 << 28
        pairs += 1
        if not j:
            break
        j = (j - 1) & r
    assert pairs == 4096
    print("Extremal order, states, rank", result, "pairs", pairs)


if __name__ == "__main__":
    random = Random(20261221)
    small(random)
    physical(random)
    extremal()
