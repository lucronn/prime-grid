"""Joint CPU scan and T4 arithmetic comparison under observed single-call maxima."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from itertools import product

import prime_norm_window_wheel_quarticwordbounds as bounds


peaks = bounds.peaks
price = peaks.price
steps = price.steps
turn = price.turn
ARMS = ("turn", "bridge")
SCANS = {"byte": peaks.ARMS["byte"], "word": bounds.UPPER}
SHORT = "0bbb9b62402f4faeaa2fa84d545a5aae"
LONG = "31bee413b97b4446bfe9731594cf1bf9"


def inputs():
    observations = [turn.observations(SHORT, False, bridge=True),
                    turn.observations(LONG, True, bridge=True)]
    charges = dict(turn.prices([sample for sample, _ in observations]))
    pool, floors = price.candidates()
    schedules = {}
    for gpu, scan in product(ARMS, SCANS):
        cost = charges[gpu]
        offer = min(pool, key=lambda o: peaks.elapsed(o, cost, SCANS[scan]))
        steps.verify(offer, floors)
        counts = steps.inputs(offer)[0]
        schedules[gpu, scan] = offer, 0, {(i, i): count for i, count in enumerate(counts)}
        print("Frozen", gpu, scan, offer.key, [row[2] for row in offer.plan()[0]])
        print("Slots, squares and scores", offer.count, offer.work, *(round(x, 12) for x in offer.scores))
        with redirect_stdout(None):
            lower = price.queue.cost.verify(steps.SHALLOW, offer.plan()[0], rate=D(".99"))[0]
        print("At .99 of the assumed rate", round(lower, 12))
    return schedules, charges


def panel(schedules):
    earlier = set()
    for keys, seeds in [
        (peaks.FIRST_KEYS, price.word.FRESH),
        (set.union(*(set(key) for key in bounds.KEYS.values())), peaks.SEEDS),
        ({216, 220, 236, 237, 239, 240, 241, 244}, (20261225771, 20261226771)),
    ]:
        _, selected = steps.draw_samples(keys, seeds)
        earlier.update(set.union(*selected.values()))
    measurements = price.measurements(schedules, (20261222322, 20261222323), earlier)
    raised = {name: list(values) for name, values in SCANS.items()}
    for (i, j, _), samples in measurements.items():
        assert i == j
        for arm, name in enumerate(SCANS):
            highest = max(value for times in samples for value in times[arm])
            raised[name][i] = max(raised[name][i], highest)
    print("Maximum scan times including prior panels, ns", raised)
    for (gpu, scan), (offer, _, _) in schedules.items():
        arm = int(scan == "word")
        visits = [(value, SCANS[scan][i]) for i, key in enumerate(offer.key)
                  for row in measurements[i, i, key] for value in row[arm]]
        assert len(visits) == 256
        print("Visits and overruns before and after setup", gpu, scan, len(visits),
              sum(t > b for t, b in visits), sum(t > b+10000 for t, b in visits))
    return raised


def compare(schedules, charges, times):
    values = {}
    for (gpu, scan), (offer, _, _) in schedules.items():
        print("Pricing", gpu, scan)
        values[gpu, scan] = peaks.check(offer, charges[gpu], times[scan])
    baseline = values["turn", "byte"]
    for key, value in values.items():
        print("Saving, years, percent, factor", key, round(baseline-value, 6),
              round(100*(1-value/baseline), 6), round(baseline/value, 8))
    combined = values["bridge", "word"]
    additive = values["bridge", "byte"]+values["turn", "word"]-baseline
    print("Extra years saved over additive prediction, saved vs shared",
          round(additive-combined, 6), round(D("263653.837435")-combined, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with localcontext() as context:
        context.prec = 60
        plans, costs = inputs()
        compare(plans, costs, SCANS)
        compare(plans, costs, panel(plans))
