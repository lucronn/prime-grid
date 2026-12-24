"""Whole-grid screening now or later, in continuous and finite stopping models."""

from itertools import accumulate, combinations_with_replacement, product
from math import exp, expm1, log
from time import perf_counter, process_time


def first_hit_bill(schedule, screen, rate):
    """Sum complete bills for each first hit and for the all-miss path.

    Unit of account is an eighth. Probability numerators have a common
    denominator of 8**n, including the no-discovery outcome.
    """
    n = len(schedule)
    primary = mean = 0
    for j, cut in enumerate(schedule):
        primary += rate[cut]
        bill = 8*screen[cut] + primary
        mean += 7**j * 8**(n-j-1) * bill
    mean += 7**n * bill
    return bill, mean


def check_discrete(schedule, screen, rate):
    """Compare enumerated bills with the two nonnegative gap formulas."""
    n = len(schedule)
    combined = [s+c for s, c in zip(screen, rate, strict=True)]
    best = min(schedule, key=combined.__getitem__)
    last = screen[schedule[-1]]
    cap, mean = first_hit_bill(schedule, screen, rate)
    fixed_cap, fixed_mean = first_hit_bill((best,)*n, screen, rate)
    cap_gap = (8-n)*(last-screen[best])
    mean_gap = 8*7**n*(last-screen[best])
    for j, cut in enumerate(schedule):
        extra = combined[cut]-combined[best]
        cap_gap += extra + last-screen[cut]
        mean_gap += 7**j * 8**(n-j) * extra
    assert cap-fixed_cap == cap_gap >= 0
    assert mean-fixed_mean == mean_gap >= 0
    return cap_gap > 0 and mean_gap > 0


def finite_controls():
    trials = strict = 0
    for increases in product((0, 1, 3), repeat=3):
        screen = tuple(accumulate(increases, initial=1))
        for rate in ((5, 4, 2, 1), (4, 4, 4, 3), (1, 2, 3, 2)):
            for n in range(1, 9):
                for schedule in combinations_with_replacement(range(4), n):
                    strict += check_discrete(schedule, screen, rate)
                    trials += 1
    assert trials == 40_014
    print("Discrete schedules, strict improvements to both", trials, strict)

    # Past the unit horizon, one fixed cut can lose on each objective.
    bills = [first_hit_bill(schedule, (2, 5), (4, 2)) for schedule in
             ((0,)*16, (0,)*2 + (1,)*14, (1,)*16)]
    shallow, delayed, deep = bills
    assert deep[0] < delayed[0] < shallow[0]
    assert shallow[1] < delayed[1] < deep[1]
    print("Discrete long horizon, shallow/delayed/deep cap and mean",
          [(cap/8, mean/8**17) for cap, mean in bills])


def continuous_bill(stages):
    """Charge incremental screens on entry and primaries while running."""
    cap = mean = previous = start = 0.0
    for end, screen, rate in stages:
        assert end > start and screen >= previous
        cap += screen-previous + (end-start)*rate
        mean += exp(-start)*(screen-previous) + (exp(-start)-exp(-end))*rate
        previous = screen
        start = end
    return cap, mean


def check_continuous(stages):
    horizon, last, _ = stages[-1]
    _, fee, price = min(stages, key=lambda row: row[1]+row[2])
    cap, mean = continuous_bill(stages)
    fixed_cap, fixed_mean = continuous_bill([(horizon, fee, price)])
    cap_gap = (1-horizon)*(last-fee)
    mean_gap = exp(-horizon)*(last-fee)
    start = 0.0
    for end, screen, rate in stages:
        extra = (screen+rate)-(fee+price)
        cap_gap += (end-start)*(extra + last-screen)
        mean_gap += (exp(-start)-exp(-end))*extra
        start = end
    assert cap_gap >= 0 and abs(cap-fixed_cap-cap_gap) < 1e-10
    assert mean_gap >= 0 and abs(mean-fixed_mean-mean_gap) < 1e-10
    return cap, mean


def continuous_controls():
    horizon = log(2)
    anchor = 84.375

    def stage(end, depth):
        return end, 2**(depth-anchor), anchor**2/depth

    # The derivative of the mean is increasing and changes sign here.
    def derivative(depth):
        return log(2)*2**(depth-anchor) + expm1(-horizon)*(anchor/depth)**2

    lo, hi = 82.0, 85.0
    assert derivative(lo) < 0 < derivative(hi)
    for _ in range(48):
        middle = (lo+hi)/2
        if derivative(middle) > 0:
            hi = middle
        else:
            lo = middle
    optimum = (lo+hi)/2
    assert abs(derivative(optimum)) < 1e-10 and optimum < anchor
    print("Fixed depth, cap, mean")
    for depth in (optimum, 84, anchor, 85):
        print(depth, *check_continuous([stage(horizon, depth)]))
    print("Delayed 84 to 85, switch fraction, cap, mean")
    for share in (.25, .5, .75):
        stages = [stage(horizon*share, 84), stage(horizon, 85)]
        print(share, *check_continuous(stages))

    bills = [continuous_bill([(2, 2, 4)]), continuous_bill([(.25, 2, 4), (2, 5, 2)]),
             continuous_bill([(2, 5, 2)])]
    shallow, delayed, deep = bills
    assert deep[0] < delayed[0] < shallow[0]
    assert shallow[1] < delayed[1] < deep[1]
    print("Continuous long horizon, shallow/delayed/deep cap and mean", bills)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable numerical checks")
    cpu, wall = process_time(), perf_counter()
    finite_controls()
    continuous_controls()
    print("Total CPU and wall seconds", process_time()-cpu, perf_counter()-wall)
