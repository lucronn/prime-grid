"""Stream all translated rows of the six-coordinate signed-norm reader."""

from collections import Counter
from decimal import Decimal as D
from itertools import product
from math import gcd, prod
from time import process_time_ns

from flint import fmpz_mat

from prime_norm_window_wheel_emptybox import Input, fixture, weighted_rows
from prime_norm_window_wheel_slopebatch import interval_upper, price
from prime_norm_window_wheel_slopepilot import batches, reader


def translations(intervals, modulus, prefix=()):
    if len(prefix) == 6:
        yield prefix
        return
    lo, hi = intervals[len(prefix)]
    for y in range(lo, hi+1, modulus):
        yield from translations(intervals, modulus, (*prefix, y))


class Budget:
    """Stop the entire batch before starting a product that exceeds its cap."""

    def __init__(self, limit):
        self.remaining = limit
        self.used = 0
        self.failed = False

    def charge(self, intervals, modulus):
        count = prod(1+(hi-lo)//modulus for lo, hi in intervals)
        if self.failed or count > self.remaining:
            self.failed = True
            raise OverflowError("discard the incomplete batch")
        self.remaining -= count
        self.used += count


def checked_matrix(linear, bounds, modulus, index, frame=None):
    matrix = fmpz_mat([row for _, _, _, row, _ in linear])
    assert abs(matrix.det())*index == modulus**5
    if frame is not None:
        frame.certify(linear, modulus**5//index)
        return matrix
    volume = prod(hi-lo+1 for lo, hi in bounds)
    extent = prod(width+sum(map(abs, row)) for width, _, _, row, _ in linear)
    assert extent*index <= 2048*modulus**5*volume
    return matrix


def inverse_reader(data, panels, lazy=False, cuts=(), budget=None, collect=True,
                   query=None, frame=None):
    counts = Counter()
    coeffs, bounds, modulus, _, step = data.query() if query is None else query
    linear = weighted_rows(coeffs, bounds, modulus, step, cardinality=True, cuts=cuts,
                           frame=frame)
    index = prod(divisor for _, _, divisor in cuts)
    matrix = None if lazy else checked_matrix(linear, bounds, modulus, index, frame)
    counts["nonunit"] = sum(gcd(k, modulus) > 1 for _, k, _, _, _ in linear)
    inverse = None
    found, parity = set(), set()
    for panel, (digit, offset, seed) in enumerate(panels):
        constant = coeffs[0]-digit
        target = data.r**2*(offset+5*seed)-constant
        intervals = []
        for width, k, low, _, bias in linear:
            start = low+(k*target+bias-low) % modulus
            if start > low+width:
                break
            intervals.append((start, low+width))
        if len(intervals) != 6:
            counts["empty"] += 1
            continue
        if matrix is None:
            matrix = checked_matrix(linear, bounds, modulus, index, frame)
        if budget is not None:
            budget.charge(intervals, modulus)
        if inverse is None:
            scaled = matrix.inv()*modulus
            inverse = [tuple(map(int, row)) for row in scaled.tolist()]
            check = fmpz_mat(inverse)*matrix
            assert all(check[i, j] == modulus*(i == j) for i, j in product(range(6), repeat=2))
            counts["inverses"] += 1
        for sequence, right in enumerate(translations(intervals, modulus)):
            counts["tuples"] += 1
            numerators = [sum(b*y for b, y in zip(row, right)) for row in inverse]
            assert all(num % modulus == 0 for num in numerators)
            point = tuple(num//modulus for num in numerators)
            value = constant+sum(c*x for c, x in zip(coeffs[1:], point))
            x, y, xx, xy, yy, i = point
            required = data.r**2*(offset+5*((seed+i*data.slope) % data.period))
            assert (value-required) % modulus == 0
            assert all((sum(a*x for a, x in zip(row, point))-rhs) % divisor == 0
                       for row, rhs, divisor in cuts)
            if not all(lo <= v <= hi for v, (lo, hi) in zip(point, bounds)):
                counts["outside"] += 1
                continue
            if value != required:
                counts["aliases"] += 1
                continue
            if collect:
                assert (panel, point) not in found
                found.add((panel, point))
            counts["linear"] += 1
            counts["missed by first"] += sequence > 0
            if (xx, xy, yy) == (x*x, x*y, y*y):
                parity.symmetric_difference_update({(panel, i)})
                counts["sites"] += 1
    return found, parity, counts


def correctness():
    stats = Counter()
    for u, period, z0 in product((16, 32), (7, 11), (0, 3, 7, 11)):
        start = 12*u*u+17+u
        offset = ((1+z0 % 4-17-72*start)*pow(288*u*u, -1, 5)) % 5
        seed, slope = (z0+4) % period, (3*z0+2) % period
        radius = 1 if z0 else 2
        data = Input(u, z0, period, start, seed, slope, offset, radius)
        _, _, expected = fixture(u, z0, period, start, seed, slope, offset, radius)
        found, parity, counts = inverse_reader(data, [(0, offset, seed)])
        assert found == {(0, point) for point in expected}
        odd = Counter(i for x, y, xx, xy, yy, i in expected
                      if (x*x, x*y, y*y) == (xx, xy, yy))
        assert parity == {(0, i) for i, n in odd.items() if n % 2}
        stats.update(counts)
    assert stats["missed by first"] and stats["sites"] and stats["nonunit"]
    assert stats["aliases"] and stats["outside"] and stats["linear"] == 114
    print("tiny", dict(stats))

    # Source (1,0,...), modulus 6. Doubling its row preserves the row
    # congruences with k=2 but allows t=0 and x_1=3.
    bad = fmpz_mat([[int(i == j)*(2 if i == 0 else 6) for j in range(6)] for i in range(6)])
    assert bad.det() == 2*6**5 and 2*3 % 6 == 0 and 3 % 6 != 0
    print("wrong determinant", bad.det(), "expected", 6**5)


def shifts():
    checks = failures = 0
    for a, cross, wheel in ((5, 7, 35), (7, 11, 77), (6, 10, 35)):
        assert gcd(a, cross, wheel) == 1
        for length in (1, 3, 7, 15, 32):
            for divisor in range(1, wheel+1):
                if wheel % divisor:
                    continue
                hist = Counter((a*x+cross*y) % divisor
                               for x, y in product(range(length), repeat=2))
                for target in range(divisor):
                    discrepancy = abs(divisor*hist[target]-length**2)
                    assert discrepancy <= 2*length*divisor
                    failures += discrepancy != 0
                    checks += 1
    assert failures
    print("shift counts", checks, "not exactly uniform", failures)


def timed():
    cases = list(batches())
    for reverse in (False, True):
        methods = ("sphere", "share", "inverse", "lazy")
        for planted in (False, True):
            totals = {name: Counter() for name in methods}
            for i, (data, plain, companion, hit) in enumerate(cases):
                panels = companion if planted else plain
                split = i % len(methods)
                order = methods[split:]+methods[:split]
                if reverse != planted:
                    order = order[::-1]
                baseline = None
                for name in order:
                    start = process_time_ns()
                    if name in ("inverse", "lazy"):
                        found, parity, counts = inverse_reader(data, panels, lazy=name == "lazy")
                    else:
                        found, parity, counts = reader(data, panels, name)
                    counts["ns"] = process_time_ns()-start
                    totals[name].update(counts)
                    if baseline is None:
                        baseline = found, parity
                    assert (found, parity) == baseline
                    if planted:
                        assert hit in found and (8, data.ranks//2) in parity
            print("reverse", reverse, "plant", planted,
                  {name: group["ns"] for name, group in totals.items()}, dict(totals["inverse"]))
        cases.reverse()


def physical():
    alpha = 1/(D(".999")-D(".501")**2)
    assert 216**2*alpha**15 < 2048**2
    area = D(".08")*(D(165)/166)**2*D(3).sqrt()/(2*(3/D(2).sqrt()))
    assert area > D(1)/32
    assert 25_000_000-2**24-1 > 8_000_000
    assert 3*11_073_089-25_000_000-5 > 8_000_000
    print("defect", 216*alpha**7*alpha.sqrt(), "min area ratio", area)
    for risk in (22, 16, 12, 10, 9, 8, 7, 6):
        def chance(h):
            return interval_upper(1, 17, True, h, h)+D(2)**-22-D(2)**-risk

        pending = [(1, 524287)]
        while pending:
            lo, hi = pending.pop()
            upper = interval_upper(1, 17, True, lo, hi)+D(2)**-22-D(2)**-risk
            if upper < D(".5")-D("1e-18"):
                continue
            if lo == hi:
                lo = hi-1
                break
            mid = (lo+hi)//2
            pending.extend(((mid+1, hi), (lo, mid)))
        else:
            print("risk", risk, "no crossing")
            continue
        assert chance(lo) < D(".5") < chance(hi)
        room, tape, storage, proof = price(1, 17, hi, True)
        # Product count uses cardinalities and the actual total number of ranks.
        exposure = 2048*D(".000017188316")*17*hi/(1-D(2)**-40)
        print("risk", risk, "H", hi, "positions", 17*hi, "net",
              f"{chance(lo):.13f}", f"{chance(hi):.13f}", "room", f"{room:.6f}",
              "tape", tape, "arrays", storage)
        for b in (11073089, 11073090, 11073091):
            mean = exposure*D(2)**(10*b-110730928)
            cap = mean*(1+D(2)**-40)*2**risk
            print(b, "mean", f"{mean:.9g}", "cap", f"{cap:.9g}", "crude", f"{11*cap:.9g}")


if __name__ == "__main__":
    correctness()
    shifts()
    timed()
    physical()
