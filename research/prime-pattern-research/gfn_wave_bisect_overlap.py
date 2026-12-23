"""Overlap one host stage with the first attempt of a midpoint dispatch."""

from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import product

from flint import arb, ctx

import gfn_wave_bisect_price as fees
import gfn_wave_dispatch as dispatch


SWITCH = 60
HOUR = 3600
HEAD = 12_000
SINGLETON = 100
RESERVE = 7*41
COLD = len(fees.GAPS)+RESERVE+SINGLETON
FULL = fees.SPAN*fees.FAST
CREDIT = (fees.SPAN-524_801)*fees.FAST
# Times for the tiny schedule checks. Each pair gives work and billed upper bound.
SHORT = FULL-CREDIT
REPEAT = fees.PREMIUM*FULL
HALF_REPEAT = (fees.PREMIUM*SHORT, REPEAT-CREDIT)


def scripts(attempts):
    """One split span and one tail. Lowercase actions are rejections."""
    actions = {
        "original": (("O", None), ("e", "original"), ("a", "left"), ("b", "right")),
        "left": (("L", None), ("P", None), ("l", "left"), ("p", "right")),
        "right": (("R", None), ("r", "right")),
    }

    def paths(mode, prefix):
        for event, following in actions[mode]:
            full = prefix+event
            if following is None:
                for i in range(attempts):
                    yield full, "t"*i+"T"
                yield full, "t"*attempts
            elif len(full) == attempts:
                yield full, ""
            else:
                yield from paths(following, full)

    yield from paths("original", "")


def stage_times(start, event):
    if start.attempt == 1:
        # An early first rejection gets one of the new exceptions.
        assert start.span == 0 and event in "Oeab"
        return (SHORT if event == "e" else FULL), FULL
    if event in "eLlRr":
        return HALF_REPEAT
    if event in "tT":
        return SHORT/2, REPEAT
    assert event in "OabPp"
    return REPEAT, REPEAT


def simulate(jobs, attempts, limit, counts):
    """Execute rank dispatch, accounting even for standby work canceled at a denial."""
    controller = dispatch.block(0, len(jobs), intervals=2, attempts=attempts)
    pending = None
    stages = set()
    tickets = set()
    cold = singles = 0
    clock = budget = D(0)
    current, standby = next(controller)
    while True:
        counts["starts"] += 1
        if pending is None:
            cold += 1
            assert current not in stages
            stages.add(current)
            clock += HOUR
        else:
            assert pending == current
        if current.attempt > 1:
            assert current in tickets
        if standby is not None:
            assert current.rank != standby.rank and standby not in stages
            assert standby.attempt == 1 or standby in tickets
            stages.add(standby)
        pending = standby
        events = jobs[current.rank]
        first = events[current.span][current.attempt-1]
        work, bill = stage_times(current, first)
        clock += max(work, HOUR if standby else 0)
        budget += bill
        assert clock <= budget+cold*HOUR
        counts["promotion"] += first in "Pp"
        counts["early head"] += current.attempt == 1 and first == "e"
        counts["tail retry"] += current.span == 1
        # Every later span in this dispatch is serial and identical on both sides.
        rejected = None
        for span in range(current.span, 2):
            number = current.attempt if span == current.span else 1
            if events[span][number-1].isupper():
                continue
            if number == attempts:
                counts["quarantine"] += 1
                break
            if len(tickets) >= limit:
                counts["denial"] += 1
                counts["cancel"] += standby is not None
                controller.close()
                assert len(stages) <= len(jobs)+len(tickets)
                assert cold == 1+singles
                return
            ticket = dispatch.Start(current.rank, span, number+1)
            assert ticket not in tickets
            tickets.add(ticket)
            singles += standby is None
            rejected = span
            break
        try:
            current, standby = controller.send(rejected)
        except StopIteration:
            break
    assert cold == 1+singles <= 1+2*(attempts-1)
    assert len(stages) == len(jobs)+len(tickets)
    counts["tight"] += cold == 1+2*(attempts-1)


def schedules():
    assert SHORT < HOUR < HALF_REPEAT[1]
    assert max(SHORT, HOUR) > SHORT
    assert FULL > HOUR
    assert dispatch.COLD == 28_951 and COLD == 400
    assert dispatch.PREMIUM == fees.PREMIUM and dispatch.MIXED == fees.FAST
    assert dispatch.SETUP == 4625 and dispatch.SPAN == fees.SPAN
    assert dispatch.SETUP+SWITCH-HOUR > 0 and REPEAT > CREDIT
    counts = Counter()
    for size, attempts in ((1, 3), (2, 2)):
        for jobs in product(scripts(attempts), repeat=size):
            for limit in (0, 1, 20):
                simulate(jobs, attempts, limit, counts)
                counts["cases"] += 1
    assert all(counts[x] for x in ("early head", "tail retry", "cancel", "promotion", "quarantine", "tight"))
    print("Toy histories", dict(counts))
    print("Full, first short, discounted retry seconds", FULL, SHORT, HALF_REPEAT[1])


def risks():
    # Bound the two predictable subsequences even at the larger clean-alarm allowance.
    p = arb(".00622298")+arb("1.8699203787435258e-10")
    assert max(a.jobs for a in fees.PLANS) < 1_600_000
    assert max(20_000+30_000, 100_000)+16*41+HEAD < fees.EXCEPTIONS
    first = fees.bernstein(1_600_000, HEAD+1, p)
    trials = len(fees.GAPS)*dispatch.INTERVALS+RESERVE+SINGLETON
    last = fees.bernstein(trials, SINGLETON+1, p)
    assert first+last < arb("2.4132272e-13")
    print("First and singleton tails, singleton slots", first.str(12), last.str(12), trials)


def prices():
    reported = ("112578.506777751", "113700.730344538", "112521.576692088", "113638.870347869")
    for plan, target in zip(fees.PLANS, reported, strict=True):
        mixed = 310*plan.jobs-8*plan.blocks
        plain = 316*plan.jobs-mixed
        increase = mixed*D("12.887490253")+plain*D("12.370718641")+160*plan.retries
        discount = (plan.retries-fees.EXCEPTIONS-fees.TAILS)*CREDIT
        base = D(plan.years)+(increase-discount)/fees.YEAR
        assert round(base, 9) == D(target)
        starts = plan.jobs+plan.retries
        print(plan.case, "baseline, starts, break-even h, cold-hour waiver ceiling",
              round(base, 9), starts, round(D(SWITCH*starts)/(starts-dispatch.COLD), 9),
              round(D(HOUR*plan.retries)/fees.YEAR, 9))
        for h, cold in ((0, dispatch.COLD), (1800, dispatch.COLD), (3300, dispatch.COLD),
                        (HOUR, dispatch.COLD), (HOUR, COLD)):
            # Compare the total setup bills directly and against the inherited dispatcher.
            old = starts*dispatch.SETUP
            new = starts*(dispatch.SETUP-h+SWITCH)+cold*h
            years = D(old-new)/fees.YEAR
            total = base-years
            if cold == dispatch.COLD:
                assert years == dispatch.gain(starts, h, SWITCH)
            if h == HOUR:
                assert years > 500
            print("Stage, cold, years saved, total, %, factor, host years", h, cold,
                  *(round(x, 9) for x in (years, total, 100*years/base, base/total, D(h*starts)/fees.YEAR)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all controls")
    with ctx.workprec(224), localcontext() as context:
        context.prec = 60
        schedules()
        risks()
        prices()
