"""Price the frozen Mersenne candidate list by transform length and stock plan limits."""

from hashlib import sha256
import json
from math import expm1, log, log2
import sys

import numpy as np

from mersenne_plan_coverage import EXPONENT, HERE, MODEL, SCHEDULE, plan

sys.path.insert(0, str(HERE))
from grid_inspector_effort import GAMMA, STEPS, YEAR, candidates, checked_ms, pm1_model

NINE = plan(9)[0]
ELEVEN = plan(11)[0]
TWELVE = plan(12)[0]
N = 10 << 20
# Interpolate the same table only to define a hypothetical 10M test range.
TENTATIVE = int(np.float32(N)*(
    np.float32(39.15) + np.float32(log2(10/8))*(np.float32(38.97)-np.float32(39.15))))
TARGET = log(2)


def inventory():
    p, depth, screened = candidates()
    assert len(p) == 2_329_787
    assert sha256(p.astype("<u4").tobytes()).hexdigest() == (
        "0f68d893a65f7b933541a3813b79eddeae8cccf50ed7b0d2b8dac13496b104cc")
    table = MODEL / "pm1prob.c"
    record = json.loads((MODEL / "effort-ranking.json").read_bytes())
    assert sha256(table.read_bytes()).hexdigest() == record["pm1_source_sha256"]
    survival = pm1_model(table)
    effective = p.astype(float)
    for prime, entry in screened.items():
        i = p.searchsorted(prime)
        assert p[i] == prime and depth[i] == entry[0]
        effective[i] *= survival(prime, *entry)
    hazard = -np.log1p(-(depth-1)/(GAMMA*effective))
    steps = p.copy()
    pos = p.searchsorted(EXPONENT)
    assert p[pos] == EXPONENT and STEPS == 19_575
    steps[pos] -= STEPS
    # Known, strictly better rows dominate any omitted unscreened row in the export domain.
    high = (p < 441_436_771) & (depth >= 76)
    assert hazard[high].sum() > TARGET
    assert 75/441_436_771 > max(76/450_000_000, 81/480_000_000)
    return p, hazard, steps


def optimize(hazard, cost):
    """A feasible whole prefix and a fractional lower bound on minimum cost."""
    rate = hazard/cost
    order = np.argsort(-rate)
    cumulative = np.cumsum(hazard[order])
    k = int(cumulative.searchsorted(TARGET))
    last = order[k]
    selected = np.zeros(len(hazard), dtype=bool)
    selected[order[:k+1]] = True
    excess = float(hazard[selected].sum()) - TARGET
    assert 0 <= excess < hazard[last]
    upper = float(cost[selected].sum())
    lower = upper - excess/rate[last]
    return selected, lower, upper, last


def ratio(m, law):
    if law == "linear":
        return m/9
    assert law == "nlogn"
    return m*log2(m << 20)/(9*log2(9 << 20))


def compare(p, hazard, steps, base, seconds, law):
    a, b, c = [ratio(m, law) for m in (10, 11, 12)]
    print(law, "10M, 11M, 12M step ms", *(round(x*seconds*1000, 6) for x in (a,b,c)))
    # Price all later entries at the 12M rate as a generous lower bound and check
    # that none beyond the 12M capacity enter the result.
    price = np.full(len(p), seconds*c)
    price[p <= ELEVEN] = seconds*b
    price[p <= NINE] = seconds
    old = price*steps
    chosen, lo, hi, last = optimize(hazard, old)
    assert p[chosen].max() <= TWELVE
    previous = old[base].sum()
    print("stock order at new prices, reranked range, tests, final, max, changes, max reorder %",
          previous/YEAR, lo/YEAR, hi/YEAR, chosen.sum(), p[last], p[chosen].max(),
          (chosen ^ base).sum(), 100*(1-lo/previous))
    window = (p > NINE) & (p <= TENTATIVE)
    assert chosen[window].all()
    rate = hazard[last]/old[last]
    assert np.min(hazard[window]/old[window]) > rate
    possible = float(old[window].sum())
    print("10M window share, break-even premium, premium for 2% overall",
          possible/hi, b/a-1, b/a*(1-.02*hi/possible)-1)
    for cap in (36*N, 37*N, 38*N, 39*N, TENTATIVE):
        eligible = window & (p <= cap)
        units = int(steps[eligible].sum())
        print("cap, tests, steps, ideal main %", cap, eligible.sum(), units,
              100*seconds*(b-a)*units/hi)
    reduced = old.copy()
    reduced[window] *= a/b
    alt, low, high, end = optimize(hazard, reduced)
    assert last == end and np.array_equal(chosen, alt)
    for overhead in (0, .025, .05, .075, .10):
        gain = possible*max(0, 1-a*(1+overhead)/b)
        print("premium, projected years, % saved, speedup", overhead,
              (hi-gain)/YEAR, 100*gain/hi, hi/(hi-gain))
    assert abs((hi-high) - (lo-low)) < .1
    assert abs(hi-high - possible*(1-a/b)) < .1
    del alt, base, window, chosen
    if law == "nlogn":
        proof_comparison(p, hazard, old, reduced, price)


def proof_comparison(p, hazard, old, reduced, price):
    # Use identical native proof work for both paths. A new main-loop plan
    # receives no discount on the native assembler or the independent verifier.
    span = (p+1023)//1024
    odd = 10-np.bitwise_count((p-1) % 1024)
    proof = 1024 + (span + odd + 96*(1013+20))*price
    cpu = (span + 4*odd + 7680)*.7898870832577813 + 11*64.52853729199705
    del span, odd
    for mode in ("overlap", "serial"):
        cost = proof if mode == "overlap" else proof+cpu
        totals = []
        for main in (old, reduced):
            selected, low, high, last = optimize(hazard, main+cost)
            assert p[selected].max() <= TWELVE
            if mode == "overlap":
                assert max(cpu[selected]) < min(main[selected])
                high += cpu[last]
            totals.append(high)
            print(mode, "tests, lower, feasible years", selected.sum(), low/YEAR, high/YEAR)
        print(mode, "saving %", 100*(1-totals[1]/totals[0]))


def main():
    assert (NINE, TENTATIVE, ELEVEN, TWELVE) == (369177120, 409909920, 450615392, 491296128)
    timing = checked_ms()
    assert timing["source_sha256"] == "97033a36bb1af74953091edc70ce885fb75c6146219d9d478c79938650c742c7"
    seconds = timing["checked_ms"]/1000
    p, hazard, steps = inventory()
    base, lower, upper, last = optimize(hazard, steps)
    assert base.sum() == 2_032_622 and upper == SCHEDULE and p[last] == 435_032_473
    print("flat T4 years", lower*seconds/YEAR, upper*seconds/YEAR)
    start = 0
    for cap in (NINE, TENTATIVE, ELEVEN, TWELVE, p[-1]):
        stop = p.searchsorted(cap, side="right")
        selected = base[start:stop]
        print("through cap, available, selected, selected steps, selected standalone odds",
              cap, stop-start, selected.sum(), steps[start:stop][selected].sum(),
              -expm1(-hazard[start:stop][selected].sum()))
        start = stop
    for law in ("linear", "nlogn"):
        compare(p, hazard, steps, base, seconds, law)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("schedule requires assertions")
    main()
