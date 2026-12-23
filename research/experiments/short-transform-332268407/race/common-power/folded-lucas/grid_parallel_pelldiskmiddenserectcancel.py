"""Contract two square-index recurrences directly and bound their binary width."""

import resource
from functools import cache
from math import isqrt, prod
from time import process_time

from flint import ctx, fmpz

from grid_parallel_pelldiskmiddenserectblend import FORMS, limits


def contract(labels):
    """Bitwise intersection of the X and H series, one output channel per form."""
    target = max(labels)
    initial = (-1, target, 0, isqrt(target))
    joint = {}
    for pos, n in enumerate(labels):
        for column, b in enumerate(FORMS):
            right = (b, target - n, 0, isqrt((n - 1) // b))
            joint[initial, right] = 1 << (3 * pos + column)
    origins = len(joint)
    minimum_cap = min(entry[3] for _, entry in joint)
    peak = len(joint)
    traversed = 0
    for level in range(target.bit_length()):
        step = 1 << level

        @cache
        def successors(state, step=step):
            scale, carry, prefix, cap = state
            if not scale:
                return [(carry % 2, (0, carry // 2, 0, 0))]
            options = []
            for bit in (0, 1):
                if step == 1 and scale < 0 and bit == 0:
                    continue
                root = prefix + bit * step
                if root > cap:
                    continue
                total = carry + bit * scale * (2 * prefix + step)
                if root + 2 * step <= cap:
                    after = (scale, total // 2, root, cap)
                elif root:
                    # Only carry bits remain. Forget the coordinate immediately.
                    after = (0, total // 2, 0, 0)
                else:
                    continue
                options.append((total % 2, after))
            return options

        next_states = {}
        for (left, right), weight in joint.items():
            for digit, a in successors(left):
                for other, b in successors(right):
                    if other == digit:
                        key = (a, b)
                        next_states[key] = next_states.get(key, 0) ^ weight
        traversed += len(joint)
        joint = {key: weight for key, weight in next_states.items() if weight}
        if step >= 4 and 4 * step <= minimum_cap:
            assert len(joint) == origins * 4 * (2 * step)
        peak = max(peak, len(joint))
        successors.cache_clear()
    end = (0, 0, 0, 0)
    assert set(joint) <= {(end, end)}
    return joint.get((end, end), 0), peak, traversed


def verify():
    for a, b in ((6, 1), (6, 5), (10, 5), (14, 5)):
        labels = [
            1 + (3 ** (b + 4 * j) << (a + 4 * i)) for j in range(2) for i in range(2)
        ]
        start = process_time()
        result, peak, visits = contract(labels)
        cost = process_time() - start
        expected = 0
        for pos, n in enumerate(labels):
            tau = prod(int(e) + 1 for _, e in fmpz(n).factor())
            expected |= (7 * ((tau // 2) % 2)) << (3 * pos)
        assert result == expected
        print(
            "Grid, peak, states visited, mask, CPU",
            a,
            b,
            peak,
            visits,
            hex(result),
            cost,
        )


def rank(values, mask):
    """Rank over F2 for a cut in a permutation of the index bits."""
    rows = {}
    for value in values:
        row = value & mask
        rows[row] = rows.get(row, 0) ^ (1 << (value & ~mask))
    pivots = {}
    for bits in rows.values():
        while bits:
            first = bits.bit_length() - 1
            if first not in pivots:
                pivots[first] = bits
                break
            bits ^= pivots[first]
    return len(pivots)


def optimal(values, width):
    """Minimum possible maximum rank on a maximal chain of bit subsets."""
    cuts = [rank(values, mask) for mask in range(1 << width)]
    best = [cuts[0]]
    for mask in range(1, len(cuts)):
        before = min(best[mask ^ (1 << i)] for i in range(width) if mask >> i & 1)
        best.append(max(cuts[mask], before))
    natural = max(cuts[(1 << i) - 1] for i in range(width + 1))
    return natural, best[-1]


def reduced_cuts():
    for forms in ((16,), (8,), (48,), FORMS):
        values = set()
        for n in (193, 3073):
            for b in forms:
                values.symmetric_difference_update(
                    3073 - n + b * y * y for y in range(1, isqrt((n - 1) // b) + 1)
                )
        print(
            "Forms, support, ordinary width, best width",
            forms,
            len(values),
            optimal(values, 12),
        )
    checks = 0
    for h in range(6, 12):
        radix = 1 << h
        for b in FORMS:
            cut = radix * (b & -b) // 2
            entries = [
                b * y * y for y in range(1, radix, 2) if b * y * y < 4 * radix**2
            ]
            anchor = [b * y * y for y in range(radix // 8 + 1, radix // 4, 2)]
            low = {x % cut for x in anchor}
            high = {x // cut for x in anchor}
            assert len(low) == len(high) == radix // 16
            assert [x for x in entries if x % cut in low and x // cut in high] == anchor
            checks += 1
    print("Identity submatrices checked", checks)


def bounds():
    limits()
    h = 166096403
    assert 2 * h + 2 == 332192808
    deg = (h - 3) // 2 + 2
    assert deg == 83048202
    # Small primes contribute a factor <=16 beyond m^(1/20) each.
    assert all((e + 1) ** 20 <= (16**20) << e for e in range(30))
    assert 30**20 < 2 * 29**20
    pair = (2 * h + 2 + 19) // 20 + 4 * 82025
    assert pair == 16937741
    for mass, goal in ((h - 4, 44070000), (150905879, 39000000)):
        exponents = (1 + goal + deg, 3 * goal + 2 * pair)
        assert max(exponents) + 1 < mass
        print("log mass, width floor, two edge bounds", mass, goal, exponents)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    resource.setrlimit(resource.RLIMIT_CPU, (6, 7))
    ctx.threads = 1
    bounds()
    reduced_cuts()
    verify()
