"""Variable row widths in a binary pooling schedule with one final fallback row."""

from decimal import Decimal, localcontext
from fractions import Fraction as F

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool import (
    AREA, D_BITS, GAMMA, INERT, K, LOSS, ODD_TAIL, ORDINARY, SCALE, ceiling, power_bound, up, wheels,
)

CAP = 256


def per_slot(wheel):
    density = wheel.split*INERT//SCALE
    low, high = F(density, SCALE), F(density+wheel.count+2, SCALE)
    first = 9*(1-F(1, 2**128))*(1-F(1, 2**256))/(4*AREA*high*(2*K+1)*F(693147181, 10**9))
    constant = ODD_TAIL*F(65537, 65536)*SCALE/(GAMMA*(wheel.level-40)*wheel.split)
    pair = 2*constant**2
    bad = 9*ORDINARY/(4*AREA*low*(2*K-453)*F(693147180, 10**9))
    return int(first*SCALE), ceiling(pair), ceiling(bad)


def options(bits, first, pair):
    capacity = 1 << bits
    maximum = min(1 << 18, (first+2*pair)//(2*pair))
    best = SCALE
    yield 0, 0, best
    for count in range(1, min(CAP-1, capacity)+1):
        n = min(capacity//count, maximum)
        gain = n*first-n*(n-1)*pair-1
        assert 0 < gain < SCALE//2
        even = up(SCALE+power_bound(SCALE-2*gain, count, SCALE, True), 2)
        if even < best:
            yield count, n, even
            best = even


def schedule(wheel):
    first, pair, bad = per_slot(wheel)
    # At zero further queries, one untested singleton is the entire fallback.
    previous = [SCALE]+[SCALE-first+1]*CAP
    back = []
    for bits in range(24):
        stages = list(options(bits, first, pair))
        fallback = next(option for option in options(bits+1, first, pair) if option[0] == 1)
        result, trace = [SCALE], [None]
        for budget in range(1, CAP+1):
            cost, count, width = min(
                (even*previous[budget-m], m, n) for m, n, even in stages if m < budget
            )
            if fallback[2]*SCALE <= cost:
                result.append(fallback[2])
                trace.append((-1, fallback[1]))
            else:
                result.append(up(cost, SCALE))
                trace.append((count, width))
        previous = result
        back.append(trace)
        calls = bits+1
        if calls < 23:
            continue
        charge = LOSS+(1 << calls)*bad+CAP*up(SCALE, 1 << 80)
        winners = [i for i in range(1, CAP+1) if SCALE-result[i]-charge >= SCALE//2]
        if not winners:
            continue
        total = min(winners)
        path = []
        remaining = total
        for j in range(bits, -1, -1):
            count, width = back[j][remaining]
            if count < 0:
                path.append((j+1, -1, width))
                break
            assert count*width <= 1 << j
            path.append((j, count, width))
            remaining -= count
        else:
            path.append((0, -1, 1))
        assert sum(abs(m) for j, m, n in path) == total
        floor = F(SCALE-result[total]-charge, SCALE)
        preceding = F(SCALE-result[total-1]-charge, SCALE)
        yield total, wheel.bound_bits, calls, floor, preceding, path


def visits(path):
    # For each possible stopping group, count previously tested rows and
    # upper bound row appearances in the left halves tested on descent.
    seen = high = slots = peak_slots = 0
    for j, m, n in path:
        if not m:
            continue
        if m > 0:
            seen += m
            slots += m*n
        size = abs(m)*n
        cost, slot_cost = seen, slots
        for _ in range(j):
            if size <= 1:
                break
            cost += min(abs(m), 1+up(size//2-1, n))
            slot_cost += size//2
            size = up(size, 2)
        assert size <= 1
        high = max(high, cost)
        peak_slots = max(peak_slots, slot_cost)
    return high, peak_slots


def replay(wheel, plan):
    total, w, calls, floor, _, path = plan
    with localcontext() as context:
        context.prec = 70
        first, pair, bad = (Decimal(v)/SCALE for v in per_slot(wheel))
        failure = Decimal(1)
        actual_bad = Decimal(0)
        slots = 0
        for j, m, n in path:
            if not m:
                continue
            chance = first*n-pair*n*(n-1)-1/Decimal(SCALE)
            empty = Decimal(1)
            for _ in range(abs(m)):
                empty = empty*(1-chance)+(1-empty)*chance
            failure *= empty
            actual_bad += abs(m)*(n*bad+Decimal(2)**-80)
            slots += abs(m)*n
        assert slots <= 1 << calls
        conservative = Decimal(".998")-failure-(1 << calls)*bad-CAP*Decimal(2)**-80
        assert 0 <= conservative-Decimal(floor.numerator)/floor.denominator < Decimal("1e-22")
    print("Plan", w, calls, "rows", total, "slots", slots, "bounds", visits(path),
          "bits", total*(2*K-D_BITS+128), "digits", total*wheel.count,
          "exact-debit floor", float(Decimal(".998")-failure-actual_bad), "groups", path)


if __name__ == "__main__":
    plans = {23: [], 24: []}
    wheel_table = {wheel.bound_bits: wheel for wheel in wheels()}
    for wheel in wheel_table.values():
        for plan in schedule(wheel):
            count, w, calls, floor, preceding, _ = plan
            print("DP", w, calls, count, float(preceding), float(floor))
            plans[calls].append(plan)
    for calls, variants in plans.items():
        for plan in (min(variants), variants[0]):
            replay(wheel_table[plan[1]], plan)
