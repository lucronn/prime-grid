"""Compare frozen quartic schedules when the CPU and GPU prices move together."""

from decimal import Decimal as D
from fractions import Fraction as F
from itertools import product

from prime_norm_window_reciprocal_handoffcost import quartic_queues
from prime_norm_window_wheel_quarticbatch import ENDS, EXPECTED
from prime_norm_window_wheel_quarticramp import CHARGES, calendar, fifo, q


BASE_MS = F(CHARGES[0])*1000
FAST, SLOW = F(4, 5), F(1)


def narrow():
    """Reconstitute the historical TF56 schedule from its recorded TF17 prefixes."""
    batches = []
    plan = []
    previous = 0
    for end, count in zip(ENDS, EXPECTED, strict=True):
        quota = count*153*92//56000
        used = min(quota, 2_351_260)
        batches.append((end, used, quota))
        plan.append((56, end, used-previous, quota))
        previous = used
    return batches, plan


def reserve():
    """Freeze the twelve releases without rerunning the 7,550-choice search."""
    ends = (2, 6, 17, 18, 30, 43, 57, 71, 85, 98, 109, 117)
    depths = (52, 56, 57, 57)+(58,)*8
    amounts = (51480, 95305, 250940, 22328, 259642, 270015, 280006, 269616,
               258887, 225883, 180168, 102934)
    assert sum(amounts) == 2_267_204
    previous = used = 0
    plan = []
    for depth, end, slots in zip(depths, ends, amounts, strict=True):
        used = slots if depth != previous else used+slots
        quota = 1_869_328 if end == ends[-1] else used
        plan.append((depth, end, slots, quota))
        previous = depth
    return plan


def planes(plan, charges, expected):
    """Each release gives elapsed seconds as constant + CPU_ns*b + GPU_ms*c."""
    primary, fixed, handoff = map(F, charges)
    total = fixed+handoff*sum(row[2] for row in plan)
    cpu = end = 0
    remaining = expected
    rows = []
    for depth, stop, amount, _ in plan:
        setup, per_bin = fifo.publication(depth, 1)
        total += F(setup)
        cpu += F(per_bin)*(stop-end)
        # Preserve the older panel's lower threshold transfer charge.
        rows.append((total+remaining*(primary-BASE_MS/1000), cpu, F(remaining, 1000)))
        remaining -= amount*(4*q.last(stop-1)-1)
        end = stop
    assert remaining == 0
    return rows


def at_cpu(rows, ns):
    return [(a+ns*b, c) for a, b, c in rows]


def at_gpu(rows, ms):
    return [(a+ms*c, b) for a, b, c in rows]


def elapsed(lines, price):
    return max(a+b*price for a, b in lines)


def crossings(first, second, minimum=0):
    """Keep every pairwise tie on both upper envelopes, including kinks."""
    points = set()
    for (a, b), (c, d) in product(first, second):
        if b == d:
            assert a != c
            continue
        x = (c-a)/(b-d)
        if x >= minimum and a+b*x == elapsed(first, x) == elapsed(second, x):
            points.add(x)
    return sorted(points)


def maximum_ratio(numerator, denominator):
    """Between denominator kinks, each numerator line gives a monotone ratio."""
    points = {F(0)}
    for (a, b), (c, d) in product(denominator, repeat=2):
        if b <= d:
            continue
        x = (c-a)/(b-d)
        if x >= 0 and a+b*x == elapsed(denominator, x):
            points.add(x)
    peak, price = max((elapsed(numerator, x)/elapsed(denominator, x), x) for x in points)
    limit = max(b for a, b in numerator)/max(b for a, b in denominator)
    assert peak >= limit
    return peak, price


def replay():
    batches, old = narrow()
    prices = (*fifo.prices(24), fifo.HANDOFF)
    panels = [("TF56", old, 788_756_599_063_892, prices)]
    panels.extend((name, plan, count, CHARGES) for name, plan, count in quartic_queues())
    panels.append(("reserve", reserve(), 755_371_655_512_396, CHARGES))
    schedules = []
    for name, plan, count, costs in panels:
        rows = planes(plan, costs, count)
        schedules.append(rows)
        for ns in (FAST, SLOW):
            rate = D(ns.numerator)/ns.denominator
            if name == "TF56":
                original = fifo.timing(batches, 56, rate, 24)[0]
            else:
                original = calendar(plan, rate)[0]
            lines = at_cpu(rows, ns)
            assert abs(elapsed(lines, BASE_MS)/q.YEAR-F(original)) < F(1, 10**20)
            years = []
            for ms in (4, BASE_MS, 6, 7):
                cpu = gpu = end = 0
                primary, fixed, transfer = map(F, costs)
                for depth, stop, amount, _ in plan:
                    setup, per_bin = fifo.publication(depth, rate)
                    cpu += F(setup)+(stop-end)*F(per_bin)
                    work = amount*(4*(q.START+stop*q.BIN-1)-1)
                    gpu = max(cpu, gpu)+work*(primary+(ms-BASE_MS)/1000)
                    fixed += amount*transfer
                    end = stop
                assert gpu+fixed == elapsed(lines, ms)
                years.append(round(float((gpu+fixed)/q.YEAR), 3))
            print(name, "CPU ns", float(ns), "years at 4, nominal, 6, 7 ms", years)
    return schedules


def compare():
    old, uniform, mixed, robust = replay()
    for label, left, right in (("uniform vs mixed", uniform, mixed),
                               ("uniform vs reserve", uniform, robust),
                               ("reserve vs mixed", robust, mixed)):
        print(label)
        for ns in (FAST, SLOW):
            ties = crossings(at_cpu(left, ns), at_cpu(right, ns))
            print("CPU ns", float(ns), "GPU ties ms", [round(float(t), 9) for t in ties])
        ties = crossings(at_gpu(left, BASE_MS), at_gpu(right, BASE_MS))
        print("nominal GPU, CPU ties ns", [round(float(t), 10) for t in ties])

    # Every release may independently use any phase cost in the specified interval.
    worst = at_cpu(robust, SLOW)
    for name, reference in (("TF56", old), ("TF57", uniform)):
        best = at_cpu(reference, FAST)
        minimum = BASE_MS-1000*F(fifo.prices(24)[0]) if name == "TF56" else 0
        tie, = crossings(worst, best, minimum)
        assert minimum < tie < BASE_MS
        assert elapsed(worst, minimum) > elapsed(best, minimum)
        assert elapsed(worst, BASE_MS) < elapsed(best, BASE_MS)
        saving = 1-elapsed(worst, BASE_MS)/elapsed(best, BASE_MS)
        print(name, "saved at nominal", f"{float(saving):.6%}", "tie ms", float(tie))
    for other in (robust, mixed):
        slow_uniform = at_cpu(uniform, SLOW)
        alternative = at_cpu(other, FAST)
        tie, = crossings(slow_uniform, alternative)
        assert elapsed(slow_uniform, 0) < elapsed(alternative, 0)
        print("slow uniform beats fast", len(other), "releases below ms", float(tie))
    peak, price = maximum_ratio(worst, at_cpu(mixed, FAST))
    assert peak < F(501, 500)
    print("max reserve/mixed ratio and ms", float(peak), float(price))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for calendar checks")
    compare()
