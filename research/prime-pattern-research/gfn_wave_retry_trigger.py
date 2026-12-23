"""Grant thresholds for serial jobs, keeping the original wider schedule."""

from decimal import Decimal as D, localcontext

import gfn_wave_bisect_price as price


PLAN = price.PLANS[2]
PER_JOB = 318*7
EXCLUDED = price.TAILS+price.EXCEPTIONS
LOW = 100_000+price.CONTAMINATED


def prices():
    """Incremental split charges in seconds, using the adverse two-copy tariff."""
    mixed = D("91.165")-price.original(4595, 1403, 663)
    plain = D("85.357")-price.original(3753, 1388, 684)
    setup = D(584_570_043)/price.SECOND
    product = D(price.PRODUCT)/price.SECOND
    head = D(".040")+D(32768)/100_000_000
    record = 2*((333_192_839+7)//8)+4096
    grant = 160+price.PREMIUM*(setup+17*product)+head+D(10*record)/100_000_000
    credit = (price.SPAN-524_801)*price.FAST
    terminal = price.PREMIUM*12_000*3*product
    ordinary = setup+3177*product+318*head
    assert credit > grant > 0 and mixed > plain > 0
    # From three to nine moved blocks per job. Each removes eight mixed checks.
    minimum = 237*mixed+79*plain+ordinary
    maximum = 286*mixed+30*plain+ordinary
    total_mixed = 310*PLAN.jobs-8*PLAN.blocks
    initial = total_mixed*mixed+(316*PLAN.jobs-total_mixed)*plain+PLAN.jobs*ordinary
    return initial, minimum, maximum, terminal, grant, credit


def audit():
    initial, minimum, maximum, terminal, grant, credit = prices()
    cap = PLAN.retries
    assert PLAN.jobs == 1_562_424 and cap == 3_112_512
    assert price.GAPS[0] == 0 and len(price.GAPS) == 13
    ends = [PLAN.jobs-gap for gap in reversed(price.GAPS)]
    assert ends == sorted(ends) and ends[0] == 762_424
    assert PLAN.jobs*minimum <= initial <= PLAN.jobs*maximum
    assert 0 < credit-grant < 4625

    def net(active, checks):
        return max(0, active-EXCLUDED)*credit-grant*active-checks-terminal

    def years(value):
        return round(value/price.YEAR, 9)

    assert years(net(cap, initial)) == D("98.600711597")
    assert years(net(0, initial)) == D("-202.801751273")
    print("Min/max per job, terminal, grant, short credit (s)", minimum, maximum, terminal, grant, credit)
    print("Always split, years at zero and full", years(net(0, initial)), years(net(cap, initial)))
    # Front-load the entire allowance on distinct ordinary fast spans.
    floor, extra = divmod(cap, ends[0])
    assert floor+bool(extra) <= 237
    print("Grants per job and additional single grants in block one", floor, extra)
    print("Trigger, unsplit cap, split floor, full years at billed mix and worst mix, stopped years")
    for trigger in (1, LOW+1, EXCLUDED+1):
        # Every job gets at most seven grants in each of 318 spans.
        skipped = trigger-1+PER_JOB
        active = cap-skipped
        assert active > EXCLUDED
        floors = [net(active, k*maximum) for k in ends]
        assert min(floors) == floors[-1] > 0
        assert net(active, initial) >= min(floors)
        # Upper envelope for the split add-on at each knot. Padding the bill
        # to cap adds at least 4,625 seconds for every missing grant.
        for used in (0, skipped+EXCLUDED, cap):
            addon = grant*EXCLUDED-(credit-grant)*max(0, used-skipped-EXCLUDED)
            assert addon-4625*(cap-used) <= -net(active, 0)-terminal
        # One rejected first attempt on each of the first trigger jobs,
        # then no further rejections. All tickets are ordinary and fast.
        assert trigger < ends[0]
        stopped = net(0, (PLAN.jobs-trigger)*minimum)
        assert stopped < 0
        print(trigger, skipped, active, years(net(active, initial)), years(min(floors)),
              years(stopped))
    for cost in (initial, PLAN.jobs*maximum):
        first = int((cost+terminal+EXCLUDED*credit)/(credit-grant))+1
        assert net(first-1, cost) <= 0 < net(first, cost)
        trigger = cap-first-PER_JOB+1
        print("Sufficient split grants, last trigger certified by this bound", first, trigger)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable dispatch and price checks")
    with localcontext() as ctx:
        ctx.prec = 50
        audit()
