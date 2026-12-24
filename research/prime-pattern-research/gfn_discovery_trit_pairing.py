"""Integer certificates for 18-level cubic wings and their fixed fold masks."""

from collections import Counter
from functools import cache
from itertools import product
from random import Random

from gfn_discovery_trit_narrow_price import clipped, fold, weighted
from gfn_discovery_trit_octet import EXTRA, FIXED, LIMIT, R, RIGHT, VARIABLE, bounds, variant
from gfn_discovery_trit_orientation import reference
from gfn_discovery_trits import first, second
from gfn_discovery_trits_price import root_of_order
from gfn_dither import center


# Depth increases from the left. W applies centered weights to both outputs.
FORWARD = {28: "000000000010000000", 29: "000010001000100010", 30: "010110101101011010"}
INVERSE = {28: "W10010001000100001", 29: "W01010100100101001", 30: "W11110111011101111"}
FIELDS = RIGHT + EXTRA + VARIABLE
BITS = tuple(product((0, 1), repeat=4))
LATE_MASKS = {28: "W10001000100010001", 29: "W01010101010101001", 30: "W11111111111111111"}
INNER_MASKS = {28: "W10001000100010001", 29: "W10101010101010101", 30: "W11111111111111111"}


def terminal(q):
    return 2 * 791031423 if variant(q)[1] == 30 else 2 * q


def plain(q, m, correct):
    return fold(q, m, 1 << variant(q)[1]) if correct else m


def single(q, m, flags):
    """A natural layer. Siblings have identical orientations."""
    return 2 * max(plain(q, m, flags[0]), weighted(q, m))


def pair(q, m, flags):
    """Keep the two positions distinct until their opposite-oriented join."""
    a = 2 * plain(q, m, flags[1])
    b = 2 * weighted(q, m)
    if max(a, b) >= LIMIT:
        return LIMIT
    return max(plain(q, a, flags[0]) + weighted(q, b),
               plain(q, b, flags[0]) + weighted(q, a))


def best_forward(q):
    states = {0: q}
    for _ in range(18):
        following = {}
        for count, m in states.items():
            for bit in (0, 1):
                radius = plain(q, m, bit) + weighted(q, m)
                if radius < LIMIT:
                    key = count + bit
                    following[key] = min(radius, following.get(key, LIMIT))
        states = following
    return min(states)


def best_inverse(q, runs):
    """Run lengths one or two, listed from d1 to d17. The d17 fold is required."""
    assert sum(runs) == 17
    states = {0: terminal(q)}
    for index, length in enumerate(reversed(runs)):
        following = {}
        for count, m in states.items():
            for flags in product((0, 1), repeat=length):
                if index == 0 and not flags[-1]:
                    continue
                operation = pair if length == 2 else single
                radius = operation(q, m, flags)
                if radius < LIMIT:
                    key = count + sum(flags)
                    following[key] = min(radius, following.get(key, LIMIT))
        states = following
    return min(count for count, m in states.items() if weighted(q, m) <= q)


def branch_words():
    """Four S words indexed by local branch bits u,v, independent of entering t."""
    for first_bit in (0, 1):
        options = []
        for second_bit in (0, 1):
            words = [s for s in range(0, 16, 3)
                     if s >> 2 == 2 * first_bit + second_bit]
            options.extend(product(words, repeat=2))
        for low, high in product(options, repeat=2):
            yield low + high


def flags_for(words):
    """Decode S by depth for all groups in a four-level run, including t."""
    paths = [words[2 * u + v] for _, u, v, _ in BITS]
    flags = []
    for depth in range(4):
        step = 8 >> depth
        row = []
        for start in range(0, 16, step):
            choices = {(s >> (3 - depth)) & 1 for s in paths[start:start + step]}
            assert len(choices) == 1
            row.append(choices.pop())
        flags.append(tuple(row))
    return tuple(flags)


NATURAL = flags_for((0, 0, 0, 0))
LATE = flags_for((0, 3, 0, 3))
INNER = flags_for((0, 0, 6, 6))
PAIRED = tuple(tuple((g >> (d & 1)) & 1 for g in range(2 << d)) for d in range(4))
NESTED = tuple(tuple((g >> k) & 1 for g in range(2 << d))
               for d, k in enumerate((0, 0, 1, 3)))


def four(q, m, correct, rule, *, check=False):
    """Independent butterfly replay. The sixteen returned positions share no maxima."""
    unit = 1 << variant(q)[1]
    rows = [[m] for _ in range(16)]
    peak = m
    for depth in reversed(range(4)):
        outputs = []
        for row, swap in zip(rows, rule[depth], strict=True):
            if check:
                low = [clipped(q, x, unit) for x in row] if correct[depth] else row
                high = [(q * LIMIT + x * (q // 2)) >> 32 for x in row]
            else:
                low = [fold(q, x, unit) for x in row] if correct[depth] else row
                high = [weighted(q, x) for x in row]
            outputs.append(high + low if swap else low + high)
        rows = [[x + y for x, y in zip(left, right, strict=True)]
                for left, right in zip(outputs[::2], outputs[1::2], strict=True)]
        peak = max(peak, max(map(max, rows)))
        if peak >= LIMIT:
            return LIMIT, peak
    return max(rows[0]), peak


def best_four(q, rule):
    states = {1: single(q, terminal(q), (1,))}
    for _ in range(4):
        following = {}
        for count, m in states.items():
            for mask in BITS:
                value, _ = four(q, m, mask, rule)
                if value < LIMIT:
                    key = count + sum(mask)
                    following[key] = min(value, following.get(key, LIMIT))
        states = following
    return min(count for count, m in states.items() if weighted(q, m) <= q)


def audit(q, forward, inverse, rules, *, check=True):
    """Masks use increasing depth even when the execution visits them backwards."""
    assert len(forward) == len(inverse) == 18 and inverse[0] == "W" and inverse[-1] == "1"
    unit = 1 << variant(q)[1]
    folds = clipped if check else fold
    m = peak = q
    for c in forward:
        m = (folds(q, m, unit) if int(c) else m) + ((q * LIMIT + m * (q // 2)) >> 32)
        peak = max(peak, m)
        if peak >= LIMIT:
            return None
    m = terminal(q)
    m = 2 * max(folds(q, m, unit), (q * LIMIT + m * (q // 2)) >> 32)
    largest = max(m, terminal(q))
    ends = [m]
    for start, rule in zip((13, 9, 5, 1), reversed(rules), strict=True):
        mask = tuple(map(int, inverse[start:start + 4]))
        m, interior = four(q, m, mask, rule, check=check)
        if m >= LIMIT:
            return None
        if check and rule in (NATURAL, PAIRED):
            other = ends[-1]
            if rule == NATURAL:
                for bit in reversed(mask):
                    other = single(q, other, (bit,))
            else:
                other = pair(q, pair(q, other, mask[2:]), mask[:2])
            assert m == other
        largest = max(largest, interior)
        ends.append(m)
    assert weighted(q, m) <= q
    return peak, largest, ends


@cache
def prices(q):
    return (best_forward(q), best_inverse(q, [1] * 17), best_inverse(q, [2] * 8 + [1]),
            best_inverse(q, [1] + [2] * 8), best_inverse(q, [1] * 4 + [2] * 6 + [1]))


def certificates():
    assert len(set(FIELDS)) == 70
    rules = (NATURAL, PAIRED, PAIRED, PAIRED)
    natural_floor = {}
    for shift in (28, 29, 30):
        fields = [q for q in FIELDS if variant(q)[1] == shift]
        witness = max(fields)
        f, i = FORWARD[shift], INVERSE[shift]
        assert (f.count("1"), i.count("1")) == (prices(witness)[0], prices(witness)[-1])
        peaks = []
        for q in fields:
            assert 2 * bounds(q)[-1] <= terminal(q) < LIMIT
            result = audit(q, f, i, rules)
            assert result and result == audit(q, f, i, rules, check=False)
            peaks.append(result[:2])
        print("Shift, fields, forward, inverse, maximum radii", shift, len(fields), f, i,
              *map(max, zip(*peaks, strict=True)))
        print("Witness, costs, inverse trace", witness, prices(witness), audit(witness, f, i, rules)[2])
        removed = 0
        for side, mask in enumerate((f, i)):
            for j, bit in enumerate(mask):
                if bit != "1" or (side and j == 17):
                    continue
                changed = [f, i]
                changed[side] = mask[:j] + "0" + mask[j + 1:]
                assert audit(witness, *changed, rules, check=False) is None
                removed += 1
        print("Single fold deletions exceeding range", removed)
        costs = Counter(best_four(witness, flags_for(words)) for words in branch_words())
        assert sum(costs.values()) == 50
        assert min(costs) == LATE_MASKS[shift].count("1")
        natural_floor[shift] = prices(witness)[1]
        print("No entering bit, costs and counts", costs, "nested", best_four(witness, NESTED))
        for rule, masks in ((LATE, LATE_MASKS), (INNER, INNER_MASKS)):
            inv = masks[shift]
            assert best_four(witness, rule) == inv.count("1")
            assert all(audit(q, f, inv, (rule,) * 4) for q in fields)

    for case in (first(), second()):
        group = [q for q in FIELDS if q in RIGHT + EXTRA or case.radix % q == 0]
        assert len(group) == 17
        totals = tuple(map(sum, zip(*(prices(q) for q in group), strict=True)))
        print("Public bank, individual field minima", case.radix, totals)
        shifts = [variant(q)[1] for q in group]
        fw = sum(FORWARD[s].count("1") for s in shifts)
        natural = fw + sum(natural_floor[s] for s in shifts)
        late = fw + sum(LATE_MASKS[s].count("1") for s in shifts)
        mixed = fw + sum(INVERSE[s].count("1") for s in shifts)
        assert (natural, late, mixed) == (363, 357, 320)
        print("Common natural floor, local, mixed, folds saved vs local",
              natural, late, mixed, (late - mixed) * (1 << 20))
    print("Fixed prime rows", [(q, prices(q)) for q in FIXED])


def orientation(d, g):
    """Depths 0–4 and 17 natural. Each later pair uses the preceding child bit."""
    if not 5 <= d <= 16:
        return 0, 0
    if d & 1:
        return g & 1, 0
    inherited = (g >> 1) & 1
    return inherited, inherited


def orientations():
    for d in range(18):
        for g in range(1 << d):
            s, p = orientation(d, g)
            r = orientation(d - 1, g >> 1)[0] if d in range(6, 17, 2) else 0
            child = s if d in range(5, 16, 2) else 0
            assert 2 * r + s == 3 * p + child
            if 5 <= d <= 16:
                slot = (d - 5) % 4
                assert s == PAIRED[slot][g % (2 << slot)]
    print("Checked orientation nodes", (1 << 18) - 1)


def small(q, row, fault):
    """Ten levels with the first full paired run, then pure scalar cubes."""
    n = len(row)
    assert n == 1024
    root = root_of_order(q, 2 * n)
    unity = root * root % q

    def visit(values, z, omega, depth, group):
        if len(values) == 1:
            return [pow(values[0], 3, q)]
        s, p = orientation(depth, group) if depth < 9 else (0, 0)
        if fault and depth == 6:
            p = 0
        m = len(values) // 2
        w = pow(z, m, q)
        a, b = values[:m], values[m:]
        if p:
            a, b = b, a
        twiddle = pow(w, -1, q) if p else w
        left = [(x + twiddle * y) % q for x, y in zip(a, b, strict=True)]
        right = [(x - twiddle * y) % q for x, y in zip(a, b, strict=True)]
        u = visit(left, z, omega**2 % q, depth + 1, 2 * group)
        v = visit(right, z * omega % q, omega**2 % q, depth + 1, 2 * group + 1)
        plain_side = [(x + y) % q for x, y in zip(u, v, strict=True)]
        inverse = w if s else pow(w, -1, q)
        scaled = [(inverse * (x - y)) % q for x, y in zip(u, v, strict=True)]
        return scaled + plain_side if s else plain_side + scaled

    scale = pow(n, -1, q)
    return [v * scale % q for v in visit(row, root, unity, 0, 0)]


def residues():
    rng = Random(20261223389)
    count = 0
    for q in RIGHT + EXTRA:
        row = [0] * 1024
        for i in rng.sample(range(len(row)), 12):
            row[i] = rng.randrange(1, q)
        expected = reference(row, -1, q)
        assert small(q, row, False) == expected
        assert small(q, row, True) != expected
        count += len(row)
    print("Literal cube coefficients, damaged transforms", count, count // 1024)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable range and arithmetic assertions")
    orientations()
    certificates()
    residues()
