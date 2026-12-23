"""Exact certificates for first exits and last defects of short GFN fractions."""

from decimal import Decimal
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import gcd, isqrt

L = 2**23
B_MIN = 16 * 52_097_788_600
LOG_BASE = Q("39.59")  # strict lower bound
LOG_THREE = Q("1.585")  # strict upper bound
HEIGHT = 52
THRESHOLD = 183_520_000
JOBS = (1_562_424, 1_578_221)
YEAR = 31_557_600
PRICE = Decimal(".00648008869930816857")
PACKED = 2 * 41 * L // 8


def local_controls():
    assert B_MIN**100 > 2**3959 and 3**200 < 2**317
    assert 2 * L * (2**40)**2 == 2**(2 * HEIGHT)
    assert 3 * HEIGHT + LOG_THREE < 4 * LOG_BASE
    assert 2 * HEIGHT < 3 * LOG_BASE
    assert HEIGHT + (HEIGHT + Q(1, 2) + LOG_THREE) / 2 < 2 * LOG_BASE
    # Recheck the obstruction for the fixed word and every marked prefix.
    assert 3**104 > 2**164 and 3**26 > 2**40
    for steps, words in ((7, (64,)), (8, range(32, 224))):
        assert 2**steps > 2 * 51
        for w in words:
            assert all(abs(2**steps * v + w) > 25 for v in range(-25, 26))

    # Scaling both coordinates can add spurious divisibility to the wedge.
    def wedge(a, c, p, q):
        return (a*q - c*p) // (gcd(a, c) * gcd(p, q))

    assert (7 - 7*26) % 175 == 0
    assert wedge(7, 7, 26, 1) == wedge(1, 1, 26, 1) == -25
    assert wedge(7, 7, 26, 1) % 175 != 0 and wedge(7, 7, 2, 2) == 0
    # Replay the three evaluations only. No physical power or screen is rerun.
    center, step = 833_629_184_960, 64_567_360
    assert max(center, step, abs(6*step - center), 4*step + center) < 2**40
    for y, dilation in zip((219470, 219521, 219538), (-1, 2, 3)):
        base = 16 * 237380 * y
        z = base - center
        assert z == dilation * step
        for denominator in (step, 4*step - z):
            assert gcd(pow(base, L, denominator) + 1, denominator) == 1
        assert (z + 6*step) * step**2 == (4*step - z) * z**2
    print("Local controls passed, marked words", 192)


def cut(peak, sizes):
    p = (*sizes, 0, 0)
    return sum((3*p[i] - p[i+1] - p[i+2]) * (peak - p[i+1])
               for i in range(7))


def profiles():
    checked = 0
    for peak in range(1, 11):
        best = 0
        for ordered in combinations_with_replacement(range(peak+1), 7):
            p = ordered[::-1]
            total = cut(peak, p)
            raised = cut(peak, (peak, *p[1:]))
            gap = p[1] - p[2]
            expansion = 3*peak**2 - gap*(peak - gap)
            for j in range(3, 7):
                expansion += p[j]*(peak - p[j]) - 2*p[j]*(p[j-1] - p[j])
            assert total <= raised == expansion <= 4*peak**2
            best = max(best, total)
            checked += 1
        if peak % 2 == 0:
            assert best == 4*peak**2
    assert cut(1, (1, 0, 1, 0, 0, 0, 0)) == 5
    print("Monotone profiles, nonmonotone failure", checked, 5)


def masked_paths():
    # Each layer may merge two nodes, map them separately or drop either.
    # The final forced drop implements the obstruction for the fixed word.
    maps = list(product((None, 0, 1), repeat=2))
    checked = 0
    for head in product(maps, repeat=3):
        steps = (*head, (0, 1), (0, 1), (0, 1), (None, None), (None, None))
        live = [{0, 1}]
        capacity = 0
        for i in range(7):
            children = [steps[i][x] for x in live[i] if steps[i][x] is not None]
            continuing = sum(steps[i+1][x] is not None for x in children)
            live.append(set(children))
            individual = 3*len(live[i]) - len(children) - continuing
            capacity += individual * (2 - len(live[i+1]))
        assert not live[7]
        assert capacity <= cut(2, tuple(map(len, live[:7]))) <= 16
        checked += 1
    print("Partial deterministic graphs", checked)


def suffix(steps):
    loss = Q(1, 2) + LOG_THREE
    return loss + (HEIGHT - loss) / 2**steps


def capacity(source, target):
    return sum((2*source + bit*LOG_THREE + target) // LOG_BASE for bit in (0, 1))


def weights():
    plain = [capacity(HEIGHT, suffix(7-j)) for j in range(8)]
    assert plain == [4, 4, 4, 4, 4, 5, 6, 6]
    factors = (1, 4, 1, 4, 1, 4, Q(5, 4), Q(24, 5), Q(5, 4))
    assert [a*b for a, b in zip(factors, factors[1:])] == plain
    assert sum(factors[::2]) * sum(factors[1::2]) == Q(462, 5)

    # Rows are height classes, columns are the nine consecutive layers.
    bounds = (Q("8.325"), Q("27.043"), HEIGHT)
    floors = (0, *bounds[:-1])
    assert suffix(3) < bounds[0] and suffix(1) < bounds[1]
    k = Q(123, 70)
    rows = ((0,) + (4/k,)*7 + (Q(4, 3),),
            (k/2,)*6 + (5/k, 6/k, 2),
            (k,)*7 + (3, 2))
    limit = max(map(sum, rows))
    assert limit == Q(173, 10)
    checked = 0
    for j in range(8):
        for a, b in product(range(3), repeat=2):
            target = min(bounds[b], suffix(7-j))
            lanes = 0 if target <= floors[b] else capacity(bounds[a], target)
            assert lanes <= rows[a][j] * rows[b][j+1], (j, a, b, lanes)
            checked += 1
    print("Last-defect capacities, typed inequalities", plain, checked)
    print("Weight sums", *(str(sum(row)) for row in rows))
    return limit


def price(limit):
    assert 20 * 2_475_561**8 < 3_600_000**8 <= 20 * 2_475_562**8
    print("Resident pairs", (16 << 30) // PACKED)
    for jobs in JOBS:
        core = jobs - (3_600_000 - 2_475_562)
        peak = 1 + isqrt((jobs-1)//4)
        assert 4*(peak-1)**2 < jobs <= 4*peak**2
        print("Jobs, retained, peak, bytes", jobs, core, peak, peak*PACKED)
        for denominator in (Q(243, 2), Q(462, 5), (limit/2)**2):
            square = THRESHOLD**2 * core / denominator
            count = isqrt((square.numerator-1)//square.denominator) + 1
            assert (count-1)**2 < square <= count**2
            print("Divisor, occurrences, T4-years, one-year ms, write years",
                  denominator, count, round(count * PRICE / YEAR, 9),
                  round(Decimal(1000 * YEAR) / count, 9),
                  round(Decimal(count * PACKED) / 320_000_000_000 / YEAR, 9))


if __name__ == "__main__":
    local_controls()
    profiles()
    masked_paths()
    price(weights())
