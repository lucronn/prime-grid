"""Adaptive side-label controls for the conditional generalized Fermat model."""

from collections import Counter
from decimal import Decimal, ROUND_CEILING, getcontext
from fractions import Fraction
from itertools import product
from math import comb, isqrt


def tiny_trees():
    """Optimize each leaf separately, covering every slate assignment."""
    k = 11
    worlds = k * k
    rows = range(8)
    states = []
    for x, y in product(range(k), repeat=2):
        hits = int(x == 0) + 2 * (y == 0) + 4 * ((x + y) % k == 0)
        sides = (x == 1, y == 1, (x + y) % k == 2, x == y, x == 1)
        states.append((hits, sides))
    for target in (1, 2, 4):
        for probe in range(5):
            assert sum(bool(h & target) and bits[probe] for h, bits in states) <= 1
    assert sum(all(bits[:3]) for _, bits in states) == 1
    all_struck = [sum(h & mask == mask for h, _ in states) for mask in rows]
    assert all_struck == [worlds, k, k, 1, k, 1, 1, 1]
    extrema = [0] * 4
    trees = 0
    for first, left, right in product(range(5), repeat=3):
        counts = [[0] * 8 for _ in range(4)]
        for hits, bits in states:
            branch = bits[first]
            leaf = 2 * branch + bits[right if branch else left]
            counts[leaf][hits] += 1
        differences = []
        for leaf in counts:
            # Joint minus product in units of 1 / worlds**2.
            differences.append([
                worlds * sum(leaf[h] for h in rows if h & slate == slate)
                - sum(leaf) * all_struck[slate] for slate in rows
            ])
        for alive in rows:
            n = alive.bit_count()
            high = sum(max(row[alive & slate] for slate in rows) for row in differences)
            low = sum(min(row[alive & slate] for slate in rows) for row in differences)
            worst = max(high, -low)
            assert worst <= worlds * (2 * n + comb(n, 2))
            extrema[n] = max(extrema[n], worst)
        trees += len(rows) ** 4
    # Forbidden oracle probes target zero. Select it only on a nonstrike.
    actual = sum(not (h & 1) for h, _ in states)
    gain = Fraction(actual, worlds) * (1 - Fraction(actual, worlds))
    assert gain > Fraction(2, k * k)
    print("Trees, alive masks, maximum changes by live count", trees, len(rows),
          [str(Fraction(v, worlds**2)) for v in extrema])
    print("Forbidden duplicate gain", gain)


def finite_groups(levels):
    """Direct modular powers and sign counts, without discrete logarithms."""
    checks = Counter()
    for level in levels:
        degree = 1 << level
        for q in range(1 + 2 * degree, 258, 2 * degree):
            if any(q % d == 0 for d in range(2, isqrt(q) + 1)):
                continue
            checks["columns"] += 1
            half = (q - 1) // 2
            k = half // degree
            signs = [pow(x, half, q) for x in range(q)]
            root_level = {}
            for j in range(level + 1):
                for x in range(1, q):
                    if pow(x, 1 << j, q) == q - 1:
                        assert x not in root_level
                        root_level[x] = j
            targets = [x for x in range(1, q) if root_level.get(16 * x % q) == level]
            assert len(targets) == degree and len({signs[x] for x in targets}) == 1
            for shift in range(9):
                base = 1 << shift
                gap = abs(shift - 4)
                counts = Counter((signs[x], root_level.get(base * x % q))
                                 for x in range(1, q))
                for j in range(level + 1):
                    assert sorted(counts[s, j] for s in (1, q - 1)) == [0, 1 << j]
                    checks["marginals"] += 1
                for x in targets:
                    j = root_level.get(base * x % q)
                    if not gap:
                        assert j == level
                    elif j is not None:
                        assert pow(2, gap * degree, q) == (1 if j == level else q - 1)
                        checks["same" if j == level else "earlier"] += 1
                    checks["shifts"] += 1
            for determinant in (1, 2, 3):
                counts = Counter()
                for y in range(1, q):
                    factor = 8 * pow(y, determinant, q)
                    for x in targets:
                        j = root_level.get(factor * x % q)
                        if j is not None:
                            counts[signs[x], signs[y], j] += 1
                for sx, sy, j in product((1, q - 1), (1, q - 1), range(level + 1)):
                    joint = counts[sx, sy, j]
                    assert joint * k**2 <= determinant * half**2
                    checks["pairs"] += 1
                    checks["above_unit"] += joint * k**2 > half**2
    assert checks["columns"] and checks["above_unit"] and checks["earlier"]
    print("Levels", list(levels), dict(checks))
    return checks


def projection():
    getcontext().prec = 70
    one = Decimal(1)
    k = Decimal(13 * 2**56)
    n = 3_129_803
    square_sum = 8 * (1 + 1 / (2 * 2**24 * k)) / (k * k.ln())
    exceptions = (2**23 * 64 * 65 // 83) / k
    width = Decimal(".11846039550956") + one / (2 * (2**55 - 1))
    slate_error = 256 * square_sum
    minor_excess = (Decimal(".534") * 65534).to_integral_value(rounding=ROUND_CEILING)
    per_odd = 75 * 24 - 1
    assert 4 + 6 + 64 == 74
    print("Reciprocal squares, exception mass, minor excess, total menu",
          f"{square_sum:.12E}", f"{exceptions:.12E}", minor_excess, n * per_odd)
    attempt = 332_192_433 * Decimal(".00648008869930816857")
    year = Decimal(31_557_600)
    assert 14 * attempt < year < 15 * attempt
    for density, quota in (("1", 1_562_424), (".99", 1_578_221)):
        numerator = Decimal("1.781072417990198") * 79 * Decimal(density)
        low = numerator / 333_192_839
        high = numerator * width.exp() / 332_192_807
        live = high / (1 - 1 / k)
        singles = n * live
        pairs = comb(n, 2) * live**2 * (255 / (k - 2)).exp()
        fixed = singles * exceptions + pairs * slate_error
        slope = singles * slate_error
        menu_delta = fixed + singles * square_sum * (n + minor_excess) * per_odd
        print("Density, fixed, slope, menu advantage, probes for +.0025", density,
              f"{fixed:.12E}", f"{slope:.12E}", f"{menu_delta:.12E}",
              ((Decimal(".0025") - fixed) / slope).to_integral_value(rounding=ROUND_CEILING))
        for jobs in (14, 13, quota):
            lower = 1 - (1 - low)**jobs - slate_error
            upper = 1 - (1 - high)**jobs + slate_error
            billion = upper + fixed + slope * 10**9
            print("Jobs, control limits, billion, menu, relative increment (%)", jobs,
                  *(f"{value:.12E}" for value in
                    (lower, upper, billion, upper + menu_delta, 100 * menu_delta / lower)))
            if jobs <= 14:
                assert billion < Decimal(".00001")
                assert menu_delta < Decimal(".005") * lower
                needed = ((Decimal(".5") - upper - fixed) / slope).to_integral_value(
                    rounding=ROUND_CEILING)
                print("Necessary probes, ns per probe after 14 jobs", needed,
                      f"{(year - 14 * attempt) * 10**9 / needed:.9f}")


if __name__ == "__main__":
    tiny_trees()
    observed = finite_groups(range(2, 4))
    held_out = finite_groups(range(4, 7))
    assert (observed + held_out)["same"]
    projection()
